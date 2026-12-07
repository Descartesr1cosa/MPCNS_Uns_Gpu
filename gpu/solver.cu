#include "kernels.cuh"
#include <cublas_v2.h>
#include <algorithm>
#include <string>
#include <memory>
#include <filesystem>
static thread_local std::string error_message;
static void ck(cudaError_t e){if(e!=cudaSuccess)throw std::runtime_error(cudaGetErrorString(e));}
static void bk(cublasStatus_t e){if(e!=CUBLAS_STATUS_SUCCESS)throw std::runtime_error("cuBLAS error "+std::to_string(e));}
static int blocks(int n){return (n+127)/128;}
struct Solver {
 Data d;std::vector<void*> allocations;cublasHandle_t handle=nullptr;int device=0;
 V *bi,*bt,*up,*j,*gb,*dp,*gh,*gn,*ef,*ib,*ij,*ig;
 double *wh,*wn,*alpha,*dtc,*fh,*fn,*pn,*ex,*E,*corr,*phi_tmp,*f_tmp,*x,*b,*r,*Ax,*inv,*w,*z,*basis,*comb;
 int *bad;double time=0,last_dt=0,last_res=0;int64_t steps=0;int iterations=0;bool failed=false;std::string name;
 template<class T>T* alloc(size_t n){T*p=nullptr;if(n){ck(cudaMalloc((void**)&p,n*sizeof(T)));allocations.push_back(p);ck(cudaMemset(p,0,n*sizeof(T)));}return p;}
 void init(const Host&h,int dev){
  device=dev;ck(cudaSetDevice(device));cudaDeviceProp prop;ck(cudaGetDeviceProperties(&prop,device));name=prop.name;
  d.c=h.cfg;time=d.c.time;bk(cublasCreate(&handle));
  #define UP(T,N) d.N=alloc<T>(h.N.size());if(!h.N.empty())ck(cudaMemcpy(d.N,h.N.data(),h.N.size()*sizeof(T),cudaMemcpyHostToDevice));
  ARRAYS(UP)
  #undef UP
  int n=d.c.nc,nf=d.c.nf,ne=d.c.ne;
  bi=alloc<V>(n);bt=alloc<V>(n);up=alloc<V>(n);j=alloc<V>(n);gb=alloc<V>(3*n);dp=alloc<V>(n);
  gh=alloc<V>(5*n);gn=alloc<V>(5*n);ef=alloc<V>(nf);ib=alloc<V>(n);ij=alloc<V>(n);ig=alloc<V>(3*n);
  wh=alloc<double>(5*n);wn=alloc<double>(5*n);alpha=alloc<double>(n);dtc=alloc<double>(n);
  fh=alloc<double>(5*nf);fn=alloc<double>(5*nf);pn=alloc<double>(d.c.nn);
  ex=alloc<double>(ne);E=alloc<double>(ne);corr=alloc<double>(ne);phi_tmp=alloc<double>(nf);f_tmp=alloc<double>(ne);
  x=alloc<double>(ne);b=alloc<double>(ne);r=alloc<double>(ne);Ax=alloc<double>(ne);inv=alloc<double>(ne);
  w=alloc<double>(ne);z=alloc<double>(ne);basis=alloc<double>(size_t(d.c.restart+1)*ne);comb=alloc<double>(ne);bad=alloc<int>(1);
 }
 ~Solver(){cudaSetDevice(device);if(handle)cublasDestroy(handle);for(void*p:allocations)cudaFree(p);}
 void prep(){
  reconstruct<<<blocks(d.c.nc),128>>>(d,d.phi,bi);
  prepare<<<blocks(d.c.nc),128>>>(d,bi,bt,up,wh,wn,alpha);
 }
 void cur(const V*bb,V*gg,V*jj){
  grad_b<<<blocks(d.c.nc),128>>>(d,bb,gg);current<<<blocks(d.c.nc),128>>>(d,bb,gg,jj);
 }
 void F(const double*phi,double*out){
  if(d.c.hall){reconstruct<<<blocks(d.c.nc),128>>>(d,phi,ib);cur(ib,ig,ij);}
  apply_f<<<blocks(d.c.ne),128>>>(d,phi,ij,bt,alpha,out);
 }
 void A(const double*xx,double*out,double dt){
  curl_edge<<<blocks(d.c.nf),128>>>(d,xx,phi_tmp);F(phi_tmp,out);
  combine_a<<<blocks(d.c.ne),128>>>(d,xx,out,dt);
 }
 double dotprod(const double*a,const double*b0){double s;bk(cublasDdot(handle,d.c.ne,a,1,b0,1,&s));return s;}
 double length(const double*a){return sqrt(std::max(0.,dotprod(a,a)));}
 void copy(const double*a,double*b0){bk(cublasDcopy(handle,d.c.ne,a,1,b0,1));}
 void axpy(double alpha0,const double*a,double*b0){bk(cublasDaxpy(handle,d.c.ne,&alpha0,a,1,b0,1));}
 void scale(double alpha0,double*a){bk(cublasDscal(handle,d.c.ne,&alpha0,a,1));}
 void solve(double dt){
  int ne=d.c.ne,m=d.c.restart;
  F(d.phi,f_tmp);init_solve<<<blocks(ne),128>>>(d,ex,f_tmp,corr,x,b,inv,dt);
  A(x,Ax,dt);residual<<<blocks(ne),128>>>(d,b,Ax,r);
  double bn=sqrt(std::max(dotprod(b,b),1e-300)),beta=length(r);iterations=0;
  if(!std::isfinite(beta)||!std::isfinite(bn))throw std::runtime_error("Non-finite GMRES initial residual");
  std::vector<double>H((m+1)*m),cs(m),sn(m),g(m+1),y(m);
  auto hh=[&](int i,int k)->double&{return H[i*m+k];};
  while(beta>d.c.rtol*bn&&iterations<d.c.maxit){
   copy(r,basis);scale(1/beta,basis);std::fill(H.begin(),H.end(),0.);std::fill(g.begin(),g.end(),0.);g[0]=beta;
   int used=0;
   for(int k=0;k<m&&iterations<d.c.maxit;k++){
    double*v=basis+size_t(k)*ne;
    precond<<<blocks(ne),128>>>(d,v,inv,z);A(z,w,dt);mask_dir<<<blocks(ne),128>>>(d,w);
    for(int i=0;i<=k;i++){double*vi=basis+size_t(i)*ne;hh(i,k)=dotprod(w,vi);axpy(-hh(i,k),vi,w);}
    hh(k+1,k)=length(w);
    if(hh(k+1,k)>1e-300){copy(w,basis+size_t(k+1)*ne);scale(1/hh(k+1,k),basis+size_t(k+1)*ne);}
    else ck(cudaMemset(basis+size_t(k+1)*ne,0,ne*sizeof(double)));
    for(int i=0;i<k;i++){double t=cs[i]*hh(i,k)+sn[i]*hh(i+1,k);hh(i+1,k)=-sn[i]*hh(i,k)+cs[i]*hh(i+1,k);hh(i,k)=t;}
    double den=std::hypot(hh(k,k),hh(k+1,k));cs[k]=den>0?hh(k,k)/den:1.;sn[k]=den>0?hh(k+1,k)/den:0.;
    hh(k,k)=den;hh(k+1,k)=0.;g[k+1]=-sn[k]*g[k];g[k]=cs[k]*g[k];used=k+1;++iterations;
    if(fabs(g[k+1])<=d.c.rtol*bn)break;
   }
   for(int i=used-1;i>=0;i--){
    double s=g[i];for(int k=i+1;k<used;k++)s-=hh(i,k)*y[k];
    if(fabs(hh(i,i))<1e-300)throw std::runtime_error("GMRES breakdown");
    y[i]=s/hh(i,i);
   }
   ck(cudaMemset(comb,0,ne*sizeof(double)));
   for(int i=0;i<used;i++)axpy(y[i],basis+size_t(i)*ne,comb);
   precond<<<blocks(ne),128>>>(d,comb,inv,z);axpy(1.,z,x);
   A(x,Ax,dt);residual<<<blocks(ne),128>>>(d,b,Ax,r);beta=length(r);
   if(!std::isfinite(beta))throw std::runtime_error("Non-finite GMRES residual");
  }
  last_res=beta/bn;
  if(!(last_res<=d.c.rtol*(1+1e-10)))throw std::runtime_error("GMRES failed to converge: residual="+std::to_string(last_res));
  copy(x,E);correction<<<blocks(ne),128>>>(d,E,ex,corr);
 }
 double step(double cap){
  if(failed)throw std::runtime_error("Solver invalid after failed step; restore a checkpoint");
  if(!std::isfinite(cap)||cap<=0)throw std::runtime_error("Time-step cap must be positive and finite");
  ck(cudaSetDevice(device));prep();timestep<<<blocks(d.c.nc),128>>>(d,wh,wn,bt,dtc);
  int min_index=0;bk(cublasIdamin(handle,d.c.nc,dtc,1,&min_index));
  if(min_index<1)throw std::runtime_error("CFL reduction failed");
  double dt;ck(cudaMemcpy(&dt,dtc+min_index-1,8,cudaMemcpyDeviceToHost));dt=std::min(dt,cap);
  if(!std::isfinite(dt)||dt<=0)throw std::runtime_error("Invalid CFL step");
  ck(cudaMemset(bad,0,sizeof(int)));
  bool split=d.c.induce>0&&d.c.lorentz;
  if(split){gyration<<<blocks(d.c.nc),128>>>(d,bt,.5*dt);prep();}
  cur(bi,gb,j);
  if(d.c.amb)pressure_grad<<<blocks(d.c.nc),128>>>(d,wh,wn,dp);
  if(d.c.second){gradients<<<blocks(d.c.nc),128>>>(d,wh,0,gh);gradients<<<blocks(d.c.nc),128>>>(d,wn,1,gn);}
  fluxes<<<blocks(d.c.nf),128>>>(d,wh,gh,0,fh);fluxes<<<blocks(d.c.nf),128>>>(d,wn,gn,1,fn);
  face_emf<<<blocks(d.c.nf),128>>>(d,bi,bt,up,ef);ideal_emf<<<blocks(d.c.ne),128>>>(d,ef,up,ex);
  if(d.c.amb)node_pressure<<<blocks(d.c.nn),128>>>(d,wh,wn,pn);
  finish_emf<<<blocks(d.c.ne),128>>>(d,wh,wn,pn,ex);
  // Complete the solve before modifying the fluid state, so nonconvergence fails explicitly.
  if(d.c.hall||d.c.resistive)solve(dt);else{copy(ex,E);iterations=0;last_res=0;}
  advance_fluid<<<blocks(d.c.nc),128>>>(d,wh,wn,bt,j,dp,fh,fn,dt,bad);
  faraday<<<blocks(d.c.nf),128>>>(d,E,dt,bad);
  if(split)gyration<<<blocks(d.c.nc),128>>>(d,bt,.5*dt);
  final_check<<<blocks(d.c.nc),128>>>(d,bad);
  int invalid=0;ck(cudaGetLastError());ck(cudaMemcpy(&invalid,bad,sizeof(int),cudaMemcpyDeviceToHost));
  if(invalid)throw std::runtime_error("Non-finite simulation state");
  time+=dt;steps++;last_dt=dt;return dt;
 }
};
extern "C" {
const char* mg_error(){return error_message.c_str();}
size_t mg_config_size(){return sizeof(Cfg);}
void* mg_create(const char*file,int device){
 try{auto h=load_bundle(file);auto s=std::make_unique<Solver>();s->init(h,device);return s.release();}
 catch(const std::exception&e){error_message=e.what();return nullptr;}
}
void mg_destroy(void*p){delete static_cast<Solver*>(p);}
const char* mg_device(void*p){return static_cast<Solver*>(p)->name.c_str();}
double mg_step(void*p,double cap){
 auto*s=static_cast<Solver*>(p);try{return s->step(cap);}catch(const std::exception&e){error_message=e.what();s->failed=true;return -1.;}
}
int mg_info(void*p,double*out,int64_t*ints){
 auto*s=static_cast<Solver*>(p);out[0]=s->time;out[1]=s->last_dt;out[2]=s->last_res;out[3]=s->d.c.gamma;
 ints[0]=s->d.c.nc;ints[1]=s->d.c.nf;ints[2]=s->d.c.ne;ints[3]=s->steps;ints[4]=s->iterations;return 0;
}
int mg_state(void*p,double*uh,double*un,double*phi,double*corr,int restore,double time,int64_t steps){
 try{auto*s=static_cast<Solver*>(p);ck(cudaSetDevice(s->device));
 auto transfer=[&](double*host,double*dev,size_t n){ck(cudaMemcpy(restore?dev:host,restore?host:dev,n*8,restore?cudaMemcpyHostToDevice:cudaMemcpyDeviceToHost));};
 transfer(uh,s->d.uh,5*s->d.c.nc);transfer(un,s->d.un,5*s->d.c.nc);transfer(phi,s->d.phi,s->d.c.nf);transfer(corr,s->corr,s->d.c.ne);
 if(restore){s->time=time;s->steps=steps;s->failed=false;}return 0;
 }catch(const std::exception&e){error_message=e.what();return -1;}
}
}
