#include "model.h"
#include "kernels.cuh"
#include "gmres.cuh"
#include <algorithm>
#include <string>
#include <memory>
#include <filesystem>
struct Solver {
 Data d;Arena arena;Gmres gm;int device=0;
 V *bi,*bt,*up,*j,*gb,*dp,*gh,*gn,*ef,*ib,*ij,*ig;
 double *wh,*wn,*alpha,*dtc,*fh,*fn,*pn,*ex,*E,*corr,*phi_tmp,*f_tmp;
 int *bad;double time=0,last_dt=0,last_res=0;int64_t steps=0;int iterations=0;bool failed=false;std::string name;
 template<class T>T* alloc(size_t n){return arena.alloc<T>(n);}
 void init(const Host&h,int dev){
  device=dev;ck(cudaSetDevice(device));cudaDeviceProp prop;ck(cudaGetDeviceProperties(&prop,device));name=prop.name;
  d.c=h.cfg;time=d.c.time;
  #define UP(T,N) d.N=arena.upload(h.N);
  ARRAYS(UP)
  #undef UP
  int n=d.c.nc,nf=d.c.nf,ne=d.c.ne;
  bi=alloc<V>(n);bt=alloc<V>(n);up=alloc<V>(n);j=alloc<V>(n);gb=alloc<V>(3*n);dp=alloc<V>(n);
  gh=alloc<V>(5*n);gn=alloc<V>(5*n);ef=alloc<V>(nf);ib=alloc<V>(n);ij=alloc<V>(n);ig=alloc<V>(3*n);
  wh=alloc<double>(5*n);wn=alloc<double>(5*n);alpha=alloc<double>(n);dtc=alloc<double>(n);
  fh=alloc<double>(5*nf);fn=alloc<double>(5*nf);pn=alloc<double>(d.c.nn);
  ex=alloc<double>(ne);E=alloc<double>(ne);corr=alloc<double>(ne);phi_tmp=alloc<double>(nf);f_tmp=alloc<double>(ne);
  bad=alloc<int>(1);gm.init(arena,ne,d.c.restart,d.c.maxit,d.c.rtol,d.mode,2);
 }
 ~Solver(){cudaSetDevice(device);}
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
 void solve(double dt){
  int ne=d.c.ne;
  F(d.phi,f_tmp);init_solve<<<blocks(ne),128>>>(ne,d.mode,2,ex,f_tmp,corr,d.m,d.d2,gm.x,gm.b,gm.inv,dt);
  iterations=0;
  gm.solve([&](const double*xx,double*out){A(xx,out,dt);},[&](const double*v,double*z){gm.jacobi(v,z);});
  iterations=gm.iterations;last_res=gm.last_res;
  gm.copy(gm.x,E);correction<<<blocks(ne),128>>>(ne,d.mode,2,E,ex,corr);
 }
 double step(double cap){
  if(failed)throw std::runtime_error("Solver invalid after failed step; restore a checkpoint");
  if(!std::isfinite(cap)||cap<=0)throw std::runtime_error("Time-step cap must be positive and finite");
  ck(cudaSetDevice(device));prep();timestep<<<blocks(d.c.nc),128>>>(d,wh,wn,bt,dtc);
  int min_index=0;bk(cublasIdamin(gm.handle,d.c.nc,dtc,1,&min_index));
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
  if(d.c.hall||d.c.resistive)solve(dt);else{gm.copy(ex,E);iterations=0;last_res=0;}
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
