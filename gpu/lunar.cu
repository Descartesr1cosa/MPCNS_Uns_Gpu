#include "lunar_kernels.cuh"
#include "gmres.cuh"
#include "ilu.cuh"
#include <algorithm>
#include <memory>
constexpr int NSPECIES=1;
struct Solver {
 Data d;Arena arena;Gmres gm;Ilu ilu;int device=0;
 V *bi,*bt,*up,*j,*gb,*dp,*grad,*ef,*ib,*ij,*ig;
 double *u,*w,*alpha,*dtc,*flux,*pn,*ex,*E,*corr,*phi_tmp,*f_tmp,*face;
 int *bad,*count;double time=0,last_dt=0,last_res=0;int64_t steps=0,floored=0;int iterations=0;bool failed=false;std::string name;
 template<class T>T* alloc(size_t n){return arena.alloc<T>(n);}
 void init(const Host&h,int dev){
  device=dev;ck(cudaSetDevice(device));cudaDeviceProp prop;ck(cudaGetDeviceProperties(&prop,device));name=prop.name;
  d.c=h.cfg;time=d.c.time;
  #define UP(T,N) d.N=arena.upload(h.N);
  ARRAYS(UP)
  #undef UP
  int n=d.c.nc,nf=d.c.nf,ne=d.c.ne;
  u=arena.upload(h.u0);
  bi=alloc<V>(n);bt=alloc<V>(n);up=alloc<V>(n);j=alloc<V>(n);gb=alloc<V>(3*n);dp=alloc<V>(n);
  grad=alloc<V>(5*n);ef=alloc<V>(nf);ib=alloc<V>(n);ij=alloc<V>(n);ig=alloc<V>(3*n);
  w=alloc<double>(5*n);alpha=alloc<double>(n);dtc=alloc<double>(n);flux=alloc<double>(5*nf);pn=alloc<double>(d.c.nn);
  ex=alloc<double>(ne);E=alloc<double>(ne);corr=alloc<double>(ne);phi_tmp=alloc<double>(nf);f_tmp=alloc<double>(ne);face=alloc<double>(nf);
  bad=alloc<int>(1);count=alloc<int>(1);
  gm.init(arena,ne,d.c.restart,d.c.maxit,d.c.rtol,d.dir,1);
  if(d.c.ilu&&(d.c.resistive||d.c.hall))ilu.build(arena,ne,h.ep,h.ef,h.es,h.qp,h.qe,h.qs,h.m,h.star2,d.dir);
 }
 ~Solver(){cudaSetDevice(device);}
 void cur(const V*bb,V*gg,V*jj){grad_b<<<blocks(d.c.nc),128>>>(d,bb,gg);current<<<blocks(d.c.nc),128>>>(d,bb,gg,jj);}
 void F(const double*phi,double*out){
  if(d.c.hall||d.c.resistive){reconstruct<<<blocks(d.c.nc),128>>>(d,phi,ib);cur(ib,ig,ij);}
  if(d.c.resistive)face_resistive<<<blocks(d.c.nf),128>>>(d,phi,ib,face);
  apply_f<<<blocks(d.c.ne),128>>>(d,face,ij,bt,alpha,out);
 }
 void A(const double*xx,double*out,double dt){
  curl_edge<<<blocks(d.c.nf),128>>>(d,xx,phi_tmp);F(phi_tmp,out);combine_a<<<blocks(d.c.ne),128>>>(d,xx,out,dt);
 }
 void solve(double dt){
  int ne=d.c.ne;
  F(d.phi,f_tmp);init_solve<<<blocks(ne),128>>>(ne,d.dir,1,ex,f_tmp,corr,d.m,d.d2,gm.x,gm.b,gm.inv,dt);
  if(d.c.ilu)ilu.factor(dt,d.c.shift);
  iterations=0;
  gm.solve([&](const double*xx,double*out){A(xx,out,dt);},
           [&](const double*v,double*z){if(d.c.ilu)ilu.apply(v,z);else gm.jacobi(v,z);});
  iterations=gm.iterations;last_res=gm.last_res;
  gm.copy(gm.x,E);correction<<<blocks(ne),128>>>(ne,d.dir,1,E,ex,corr);
 }
 double step(double cap){
  if(failed)throw std::runtime_error("Solver invalid after failed step; restore a checkpoint");
  if(!std::isfinite(cap)||cap<=0)throw std::runtime_error("Time-step cap must be positive and finite");
  ck(cudaSetDevice(device));d.c.time=time;   // forward Euler: boundary data at t^n
  int n=d.c.nc,nf=d.c.nf,ne=d.c.ne;
  reconstruct<<<blocks(n),128>>>(d,d.phi,bi);prepare<<<blocks(n),128>>>(d,u,bi,bt,up,w,alpha);
  timestep<<<blocks(n),128>>>(d,w,bt,dtc);
  int min_index=0;bk(cublasIdamin(gm.handle,n,dtc,1,&min_index));
  if(min_index<1)throw std::runtime_error("CFL reduction failed");
  double dt;ck(cudaMemcpy(&dt,dtc+min_index-1,8,cudaMemcpyDeviceToHost));dt=std::min(dt,cap);
  if(!std::isfinite(dt)||dt<=0)throw std::runtime_error("Invalid CFL step");
  ck(cudaMemset(bad,0,sizeof(int)));ck(cudaMemset(count,0,sizeof(int)));
  cur(bi,gb,j);
  if(d.c.amb)pressure_grad<<<blocks(n),128>>>(d,w,dp);
  if(d.c.second)gradients<<<blocks(n),128>>>(d,w,0,grad);
  fluxes<<<blocks(nf),128>>>(d,w,grad,0,flux);
  face_emf<<<blocks(nf),128>>>(d,bi,bt,up,ef);ideal_emf<<<blocks(ne),128>>>(d,ef,up,ex);
  if(d.c.amb)node_pressure<<<blocks(d.c.nn),128>>>(d,w,pn);
  finish_emf<<<blocks(ne),128>>>(d,w,pn,ex);
  // Solve before touching the state so that nonconvergence fails explicitly.
  if(d.c.hall||d.c.resistive)solve(dt);else{gm.copy(ex,E);iterations=0;last_res=0;}
  advance_fluid<<<blocks(n),128>>>(d,u,w,bt,j,dp,flux,dt,bad);
  faraday<<<blocks(nf),128>>>(d,E,dt,bad);
  floors<<<blocks(n),128>>>(d,u,count);
  final_check<<<blocks(n),128>>>(d,u,bad);
  int invalid=0,low=0;ck(cudaGetLastError());
  ck(cudaMemcpy(&invalid,bad,sizeof(int),cudaMemcpyDeviceToHost));ck(cudaMemcpy(&low,count,sizeof(int),cudaMemcpyDeviceToHost));
  if(invalid)throw std::runtime_error("Non-finite simulation state");
  floored+=low;time+=dt;steps++;last_dt=dt;return dt;
 }
};
#include "model_api.cuh"
