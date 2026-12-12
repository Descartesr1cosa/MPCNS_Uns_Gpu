#include "mars_kernels.cuh"
#include "gmres.cuh"
#include <algorithm>
#include <memory>
constexpr int NSPECIES=NS;
struct Solver {
 Data d;Arena arena;Gmres gm;int device=0;
 V *bi,*bt,*up,*j,*gb,*dp,*grad,*ef,*ib,*ij,*ig;
 double *u,*w,*ne,*ne_eff,*pe,*alpha,*dtc,*flux,*pn,*ex,*E,*corr,*phi_tmp,*f_tmp;
 int *bad,*failed_cell;double time=0,last_dt=0,last_res=0;int64_t steps=0,floored=0;int iterations=0;bool failed=false;std::string name;
 template<class T>T* alloc(size_t n){return arena.alloc<T>(n);}
 void init(const Host&h,int dev){
  device=dev;ck(cudaSetDevice(device));cudaDeviceProp prop;ck(cudaGetDeviceProperties(&prop,device));name=prop.name;
  d.c=h.cfg;time=d.c.time;
  #define UP(T,N) d.N=arena.upload(h.N);
  ARRAYS(UP)
  #undef UP
  size_t n=d.c.nc,nf=d.c.nf,edges=d.c.ne;
  u=arena.upload(h.u0);w=alloc<double>(5*NS*n);
  bi=alloc<V>(n);bt=alloc<V>(n);up=alloc<V>(n);j=alloc<V>(n);gb=alloc<V>(3*n);dp=alloc<V>(n);
  grad=alloc<V>(5*n);ef=alloc<V>(nf);ib=alloc<V>(n);ij=alloc<V>(n);ig=alloc<V>(3*n);
  ne=alloc<double>(n);ne_eff=alloc<double>(n);pe=alloc<double>(n);alpha=alloc<double>(n);dtc=alloc<double>(n);
  flux=alloc<double>(5*nf);pn=alloc<double>(d.c.nn);
  ex=alloc<double>(edges);E=alloc<double>(edges);corr=alloc<double>(edges);phi_tmp=alloc<double>(nf);f_tmp=alloc<double>(edges);
  bad=alloc<int>(1);failed_cell=alloc<int>(1);
  gm.init(arena,d.c.ne,d.c.restart,d.c.maxit,d.c.rtol,d.dir,1);
 }
 ~Solver(){cudaSetDevice(device);}
 void cur(const V*bb,V*gg,V*jj){grad_b<<<blocks(d.c.nc),128>>>(d,bb,gg);current<<<blocks(d.c.nc),128>>>(d,bb,gg,jj);}
 void A(const double*xx,double*out,double dt){
  curl_edge<<<blocks(d.c.nf),128>>>(d,xx,phi_tmp);
  reconstruct<<<blocks(d.c.nc),128>>>(d,phi_tmp,ib);cur(ib,ig,ij);
  apply_f<<<blocks(d.c.ne),128>>>(d,ij,bt,alpha,out);combine_a<<<blocks(d.c.ne),128>>>(d,xx,out,dt);
 }
 void solve(double dt){
  int edges=d.c.ne;
  reconstruct<<<blocks(d.c.nc),128>>>(d,d.phi,ib);cur(ib,ig,ij);apply_f<<<blocks(edges),128>>>(d,ij,bt,alpha,f_tmp);
  init_solve<<<blocks(edges),128>>>(edges,d.dir,1,ex,f_tmp,corr,nullptr,nullptr,gm.x,gm.b,gm.inv,dt);
  iterations=0;
  gm.solve([&](const double*xx,double*out){A(xx,out,dt);},[&](const double*v,double*z){gm.jacobi(v,z);});
  iterations=gm.iterations;last_res=gm.last_res;
  gm.copy(gm.x,E);correction<<<blocks(edges),128>>>(edges,d.dir,1,E,ex,corr);
 }
 double step(double cap){
  if(failed)throw std::runtime_error("Solver invalid after failed step; restore a checkpoint");
  if(!std::isfinite(cap)||cap<=0)throw std::runtime_error("Time-step cap must be positive and finite");
  ck(cudaSetDevice(device));d.c.time=time;
  int n=d.c.nc,nf=d.c.nf,edges=d.c.ne;
  for(int s=0;s<NS;s++)prim_state<<<blocks(n),128>>>(d,u+size_t(5)*n*s,w+size_t(5)*n*s);
  reconstruct<<<blocks(n),128>>>(d,d.phi,bi);moments<<<blocks(n),128>>>(d,u,w,bi,bt,up,ne,ne_eff,pe,alpha);
  timestep<<<blocks(n),128>>>(d,u,w,bt,up,dtc);
  int min_index=0;bk(cublasIdamin(gm.handle,n,dtc,1,&min_index));
  if(min_index<1)throw std::runtime_error("CFL reduction failed");
  double dt;ck(cudaMemcpy(&dt,dtc+min_index-1,8,cudaMemcpyDeviceToHost));dt=std::min(dt,cap);
  if(!std::isfinite(dt)||dt<=0)throw std::runtime_error("Invalid CFL step");
  ck(cudaMemset(bad,0,sizeof(int)));ck(cudaMemset(failed_cell,0,sizeof(int)));
  cur(bi,gb,j);pressure_grad<<<blocks(n),128>>>(d,pe,dp);
  face_emf<<<blocks(nf),128>>>(d,bi,bt,up,ef);ideal_emf<<<blocks(edges),128>>>(d,ef,up,ex);
  if(d.c.amb)node_pressure<<<blocks(d.c.nn),128>>>(d,pe,pn);
  finish_emf<<<blocks(edges),128>>>(d,ne,pn,ex);
  // Solve before touching the state so that nonconvergence fails explicitly.
  if(d.c.hall)solve(dt);else{gm.copy(ex,E);iterations=0;last_res=0;}
  for(int s=0;s<NS;s++){
   const double*ws=w+size_t(5)*n*s;
   if(d.c.second)gradients<<<blocks(n),128>>>(d,ws,s,grad);
   fluxes<<<blocks(nf),128>>>(d,ws,grad,s,flux);
   advance_ion<<<blocks(n),128>>>(d,s,u+size_t(5)*n*s,ws,bt,j,dp,ne_eff,flux,dt,bad);
  }
  faraday<<<blocks(nf),128>>>(d,E,dt,bad);
  implicit_sources<<<blocks(n),128>>>(d,u,bt,dt);
  chemistry<<<(n+63)/64,64>>>(d,u,dt,failed_cell);
  floors<<<blocks(n),128>>>(d,u);
  final_check<<<blocks(n),128>>>(d,u,bad);
  int invalid=0,cell=0;ck(cudaGetLastError());
  ck(cudaMemcpy(&invalid,bad,sizeof(int),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&cell,failed_cell,sizeof(int),cudaMemcpyDeviceToHost));
  if(cell)throw std::runtime_error("Point-implicit chemistry failed at cell "+std::to_string(cell-1)+" dt="+std::to_string(dt));
  if(invalid)throw std::runtime_error("Non-finite simulation state");
  time+=dt;steps++;last_dt=dt;return dt;
 }
};
#include "model_api.cuh"
