#pragma once
#include "lunar_model.h"
#include "mesh_kernels.cuh"
// ---- time-dependent upstream solar wind: a plane wave carried by the flow (physics/UpstreamWave) ----
__device__ WaveState wave_state(Data d,V x){
 const Cfg&c=d.c;double tau=c.time-c.t0-(dot(x,c.uhat)-c.s_ref)/c.speed,w=0;
 switch(c.wave){
  case 1: return tau>=0?c.s2:c.s1;
  case 2: w=fmin(fmax(tau/c.dur,0.),1.);break;
  case 3: w=.5*(1.-cos(3.14159265358979323846*fmin(fmax(tau/c.dur,0.),1.)));break;
  case 4: w=tau>0?sin(2.*3.14159265358979323846*tau/c.period):0.;break;
  case 5:{
   int n=c.ntable;
   auto row=[&](int i){WaveState s;const double*r=d.ts+5*i;s.rho=r[0];s.p=r[1];s.B=V(r[2],r[3],r[4]);return s;};
   if(tau<d.tt[0])return tau<0?c.s1:row(0);
   if(tau>=d.tt[n-1])return row(n-1);
   int lo=0,hi=n-1;while(hi-lo>1){int mid=(lo+hi)/2;if(d.tt[mid]<=tau)lo=mid;else hi=mid;}
   double a=(tau-d.tt[lo])/(d.tt[lo+1]-d.tt[lo]);WaveState A=row(lo),B=row(lo+1),s;
   s.rho=(1-a)*A.rho+a*B.rho;s.p=(1-a)*A.p+a*B.p;s.B=(1-a)*A.B+a*B.B;return s;
  }
  default: return c.s1;
 }
 WaveState s;s.rho=fmax(c.s1.rho+w*(c.s2.rho-c.s1.rho),1e-12);s.p=fmax(c.s1.p+w*(c.s2.p-c.s1.p),1e-14);
 s.B=c.s1.B+w*(c.s2.B-c.s1.B);return s;
}
// n: outward normal of the fluid cell (into the Moon on the surface)
__device__ void ghost(Data d,int f,int,const double*w,V n,double*out){
 int kind=d.kind[f];for(int m=0;m<5;m++)out[m]=w[m];
 if(kind==2){
  for(int m=0;m<5;m++)out[m]=d.c.fs[m];
  if(d.c.wave){WaveState s=wave_state(d,d.fcen[f]);out[0]=s.rho;out[4]=s.p;}
 }else if(kind==1){
  if(d.c.absorbing&&dot(vel(w),n)>=0)return;   // moving into the surface: absorbed
  V u=vel(w)-2*dot(vel(w),n)*n;out[1]=u.x;out[2]=u.y;out[3]=u.z;
 }
}
#include "flux_kernels.cuh"
__device__ double ne_eff_of(const Cfg&c,double rho){double n=fmax(rho,0.)/c.mh*c.mref;return sqrt(n*n+c.nef*c.nef);}
__global__ void prepare(Data d,const double*u,const V*bi,V*bt,V*up,double*w,double*alpha){
 IDX(d.c.nc);primitive(u+5*i,w+5*i,d.c);if(d.mat[i])w[5*i+1]=w[5*i+2]=w[5*i+3]=0.;
 bt[i]=bi[i]+d.bg[i];up[i]=vel(w+5*i);
 alpha[i]=d.mat[i]||!d.c.hall?0.:d.taper[i]*d.c.hcoef/ne_eff_of(d.c,w[5*i]);
}
__global__ void pressure_grad(Data d,const double*w,V*g){
 IDX(d.c.nc);V sum;
 if(!d.mat[i])for(int k=d.cp[i];k<d.cp[i+1];k++){
  int f=d.cf[k],a=d.fp[f];double p=w[5*i+4];
  if(d.fp[f+1]-a==2){int o=d.fc[a]==i?d.fc[a+1]:d.fc[a];if(!d.mat[o])p=.5*(p+w[5*o+4]);}
  sum+=(p*d.cs[k])*d.fa[f];
 }g[i]=(1/d.vol[i])*sum;
}
__global__ void timestep(Data d,const double*w,const V*b,double*out){
 IDX(d.c.nc);if(d.mat[i]){out[i]=DBL_MAX;return;}
 const Cfg&c=d.c;const double*wc=w+5*i;double rho=fmax(wc[0],c.rf),cs2=c.gamma*wc[4]/rho,va2=c.ma*dot(b[i],b[i])/rho,den=0;
 for(int k=d.cp[i];k<d.cp[i+1];k++){
  int f=d.cf[k];double a=d.area[f];V n=(1/a)*d.fa[f];
  double bn=dot(b[i],n),van2=c.ma*bn*bn/rho,t=cs2+va2,cf=sqrt(.5*(t+sqrt(fmax(0.,t*t-4.*cs2*van2))));
  den+=(fabs(dot(vel(wc),n))+cf)*a;
 }out[i]=den>0?c.cfl*d.vol[i]/den:DBL_MAX;
}
__global__ void advance_fluid(Data d,double*u,const double*w,const V*b,const V*j,const V*dp,const double*flux,double dt,int*bad){
 IDX(d.c.nc);if(d.mat[i])return;const Cfg&c=d.c;const double*wc=w+5*i;double r[5]{};
 for(int k=d.cp[i];k<d.cp[i+1];k++)for(int m=0;m<5;m++)r[m]-=d.cs[k]*flux[5*d.cf[k]+m]/d.vol[i];
 double rho=wc[0],n=fmax(rho,0.)/c.mh*c.mref,share=n/sqrt(n*n+c.nef*c.nef);V f;
 if(c.lorentz)f+=(share*c.ma)*cross(j[i],b[i]);if(c.amb)f-=share*dp[i];
 r[1]+=f.x;r[2]+=f.y;r[3]+=f.z;r[4]+=dot(f,vel(wc))+(rho>1e-30?.5*dt*dot(f,f)/rho:0.);
 for(int m=0;m<5;m++){u[5*i+m]+=dt*r[m];if(!isfinite(u[5*i+m]))atomicExch(bad,1);}
}
// LunarZ3 ApplyDensityFloor_: keep velocity and thermal pressure of a cell that drops below the floor density
__global__ void floors(Data d,double*u,int*count){
 IDX(d.c.nc);if(d.mat[i])return;const double gm1=d.c.gamma-1.,rf=d.c.rf,pf=d.c.pf;double*q=u+5*i;
 bool finite=isfinite(q[0])&&isfinite(q[1])&&isfinite(q[2])&&isfinite(q[3])&&isfinite(q[4]);
 if(finite&&q[0]>=rf){double ke=.5*(q[1]*q[1]+q[2]*q[2]+q[3]*q[3])/q[0];if(gm1*(q[4]-ke)<pf)q[4]=ke+pf/gm1;return;}
 atomicAdd(count,1);
 if(finite&&q[0]>0){
  V v(q[1]/q[0],q[2]/q[0],q[3]/q[0]);double eint=fmax(q[4]-.5*q[0]*dot(v,v),pf/gm1);
  q[0]=rf;q[1]=rf*v.x;q[2]=rf*v.y;q[3]=rf*v.z;q[4]=eint+.5*rf*dot(v,v);
 }else{double w0[5]={rf,0,0,0,pf};conservative(w0,q,d.c);}
}
__global__ void node_pressure(Data d,const double*w,double*pn){
 IDX(d.c.nn);double sum=0,wt=0;
 for(int k=d.np[i];k<d.np[i+1];k++){int c=d.nc[k];sum+=d.vol[c]*w[5*c+4];wt+=d.vol[c];}
 pn[i]=wt>0?sum/wt:0.;
}
__global__ void finish_emf(Data d,const double*w,const double*pn,double*E){
 IDX(d.c.ne);
 if(d.c.amb){
  double rho=0,wt=0;
  for(int k=d.ecp[i];k<d.ecp[i+1];k++){int c=d.ecc[k];if(d.mat[c])continue;rho+=d.ecw[k]*w[5*c];wt+=d.ecw[k];}
  int a=d.ea[i],b=d.eb[i];
  if(wt>0&&d.np[a+1]>d.np[a]&&d.np[b+1]>d.np[b])E[i]-=d.c.pressure*(pn[b]-pn[a])/ne_eff_of(d.c,rho/wt);
 }
 if(d.mode[i]==1)E[i]=0.;
 else if(d.mode[i]==2)E[i]=d.c.wave?dot(-1.*cross(d.c.uinf,wave_state(d,d.em[i]).B),d.ev[i]):d.einf[i];
}
// F(phi) = M d1^T [S2 phi + dual-line correction] + M (dual-face correction) + Hall
__global__ void face_resistive(Data d,const double*phi,const V*b,double*out){
 IDX(d.c.nf);double v=d.star2[i]*phi[i];
 for(int k=d.fp[i];k<d.fp[i+1];k++)v+=dot(d.rcorr[d.fk[k]],b[d.fc[k]]);
 out[i]=v;
}
__global__ void apply_f(Data d,const double*face,const V*j,const V*b0,const double*alpha,double*out){
 IDX(d.c.ne);double r=0,h=0;
 if(d.c.resistive&&d.m[i]!=0){
  for(int k=d.ep[i];k<d.ep[i+1];k++)r+=d.es[k]*face[d.ef[k]];
  for(int k=d.ecp[i];k<d.ecp[i+1];k++)r+=d.ecw[k]*dot(j[d.ecc[k]],d.ecorr[i]);
 }
 if(d.c.hall)for(int k=d.ecp[i];k<d.ecp[i+1];k++){int c=d.ecc[k];if(alpha[c]!=0)h+=dot(alpha[c]*cross(j[c],b0[c]),d.ecw[k]*d.ev[i]);}
 out[i]=d.m[i]*r+h;
}
__global__ void final_check(Data d,const double*u,int*bad){
 IDX(d.c.nc);for(int m=0;m<5;m++)if(!isfinite(u[5*i+m]))atomicExch(bad,1);
}
