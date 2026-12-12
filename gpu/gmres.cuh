#pragma once
// Restarted, right-preconditioned GMRES for  (I + dt F d1) E = E_expl + F(Phi^n)  on the edges; shared by all models.
// `dir[e]==DIR` marks Dirichlet edges (kept at E_expl).
#include "device.cuh"
#include <algorithm>
#include <cmath>
#include <vector>
#define EDGES(N) int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=N)return
__global__ void init_solve(int ne,const int*dir,int DIR,const double*ex,const double*fn,const double*corr,const double*m,const double*d2,
                           double*x,double*b,double*inv,double dt){
 EDGES(ne);x[i]=ex[i]+(dir[i]==DIR?0.:corr[i]);b[i]=ex[i]+fn[i];inv[i]=m?1/(1+dt*m[i]*d2[i]):1.;
}
__global__ void residual(int ne,const int*dir,int DIR,const double*b,const double*a,double*r){EDGES(ne);r[i]=dir[i]==DIR?0.:b[i]-a[i];}
__global__ void precond(int ne,const int*dir,int DIR,const double*v,const double*inv,double*z){EDGES(ne);z[i]=dir[i]==DIR?0.:v[i]*inv[i];}
__global__ void mask_dir(int ne,const int*dir,int DIR,double*x){EDGES(ne);if(dir[i]==DIR)x[i]=0.;}
__global__ void correction(int ne,const int*dir,int DIR,const double*x,const double*ex,double*corr){EDGES(ne);corr[i]=dir[i]==DIR?0.:x[i]-ex[i];}
struct Gmres {
 int ne=0,m=20,maxit=100,DIR=1,iterations=0;double rtol=1e-4,last_res=0;const int*dir=nullptr;cublasHandle_t handle=nullptr;
 double *x,*b,*r,*Ax,*inv,*w,*z,*basis,*comb;
 void init(Arena&a,int ne_,int restart,int maxit_,double rtol_,const int*dir_,int DIR_){
  ne=ne_;m=restart;maxit=maxit_;rtol=rtol_;dir=dir_;DIR=DIR_;bk(cublasCreate(&handle));
  x=a.alloc<double>(ne);b=a.alloc<double>(ne);r=a.alloc<double>(ne);Ax=a.alloc<double>(ne);inv=a.alloc<double>(ne);
  w=a.alloc<double>(ne);z=a.alloc<double>(ne);basis=a.alloc<double>(size_t(m+1)*ne);comb=a.alloc<double>(ne);
 }
 ~Gmres(){if(handle)cublasDestroy(handle);}
 double dotprod(const double*a,const double*b0){double s;bk(cublasDdot(handle,ne,a,1,b0,1,&s));return s;}
 double length(const double*a){return sqrt(std::max(0.,dotprod(a,a)));}
 void copy(const double*a,double*b0){bk(cublasDcopy(handle,ne,a,1,b0,1));}
 void axpy(double alpha0,const double*a,double*b0){bk(cublasDaxpy(handle,ne,&alpha0,a,1,b0,1));}
 void scale(double alpha0,double*a){bk(cublasDscal(handle,ne,&alpha0,a,1));}
 void jacobi(const double*v,double*out){precond<<<blocks(ne),128>>>(ne,dir,DIR,v,inv,out);}
 // A(x,out): out = x + dt F(d1 x).   M(v,out): right preconditioner.  On entry x holds the guess and b the right-hand side.
 template<class Op,class Pre>void solve(Op A,Pre M){
  A(x,Ax);residual<<<blocks(ne),128>>>(ne,dir,DIR,b,Ax,r);
  double bn=sqrt(std::max(dotprod(b,b),1e-300)),beta=length(r);iterations=0;
  if(!std::isfinite(beta)||!std::isfinite(bn))throw std::runtime_error("Non-finite GMRES initial residual");
  std::vector<double>H((m+1)*m),cs(m),sn(m),g(m+1),y(m);
  auto hh=[&](int i,int k)->double&{return H[i*m+k];};
  while(beta>rtol*bn&&iterations<maxit){
   copy(r,basis);scale(1/beta,basis);std::fill(H.begin(),H.end(),0.);std::fill(g.begin(),g.end(),0.);g[0]=beta;
   int used=0;
   for(int k=0;k<m&&iterations<maxit;k++){
    double*v=basis+size_t(k)*ne;
    M(v,z);A(z,w);mask_dir<<<blocks(ne),128>>>(ne,dir,DIR,w);
    for(int i=0;i<=k;i++){double*vi=basis+size_t(i)*ne;hh(i,k)=dotprod(w,vi);axpy(-hh(i,k),vi,w);}
    hh(k+1,k)=length(w);
    if(hh(k+1,k)>1e-300){copy(w,basis+size_t(k+1)*ne);scale(1/hh(k+1,k),basis+size_t(k+1)*ne);}
    else ck(cudaMemset(basis+size_t(k+1)*ne,0,ne*sizeof(double)));
    for(int i=0;i<k;i++){double t=cs[i]*hh(i,k)+sn[i]*hh(i+1,k);hh(i+1,k)=-sn[i]*hh(i,k)+cs[i]*hh(i+1,k);hh(i,k)=t;}
    double den=std::hypot(hh(k,k),hh(k+1,k));cs[k]=den>0?hh(k,k)/den:1.;sn[k]=den>0?hh(k+1,k)/den:0.;
    hh(k,k)=den;hh(k+1,k)=0.;g[k+1]=-sn[k]*g[k];g[k]=cs[k]*g[k];used=k+1;++iterations;
    if(fabs(g[k+1])<=rtol*bn)break;
   }
   for(int i=used-1;i>=0;i--){
    double s=g[i];for(int k=i+1;k<used;k++)s-=hh(i,k)*y[k];
    if(fabs(hh(i,i))<1e-300)throw std::runtime_error("GMRES breakdown");
    y[i]=s/hh(i,i);
   }
   ck(cudaMemset(comb,0,ne*sizeof(double)));
   for(int i=0;i<used;i++)axpy(y[i],basis+size_t(i)*ne,comb);
   M(comb,z);axpy(1.,z,x);
   A(x,Ax);residual<<<blocks(ne),128>>>(ne,dir,DIR,b,Ax,r);beta=length(r);
   if(!std::isfinite(beta))throw std::runtime_error("Non-finite GMRES residual");
  }
  last_res=beta/bn;
  if(!(last_res<=rtol*(1+1e-10)))throw std::runtime_error("GMRES failed to converge: residual="+std::to_string(last_res));
 }
};
