#pragma once
#include "model.h"
#include "mesh_kernels.cuh"
struct NI{double nh,nn,ne,eff,ch,cn,wh,wn;};
__device__ NI numbers(Cfg c,double h,double n){
 NI q;q.nh=fmax(h,0.)/c.mh*c.mref;q.nn=fmax(n,0.)/c.mn*c.mref;q.ne=q.nh+q.nn;
 q.eff=sqrt(q.ne*q.ne+c.nef*c.nef);q.ch=q.ne>1e-300?q.nh/q.ne:1.;q.cn=q.ne>1e-300?q.nn/q.ne:0.;
 q.wh=q.nh/q.eff;q.wn=q.nn/q.eff;return q;
}
__device__ void ghost(Data d,int f,int s,const double*w,V n,double*out){
 int kind=d.kind[f];
 for(int m=0;m<5;m++)out[m]=w[m];
 if(kind==1){
  if(s==1){out[0]=out[4]=1e-12;out[1]=out[2]=out[3]=0.;}
  else{V u=vel(w)-2*dot(vel(w),n)*n;out[1]=u.x;out[2]=u.y;out[3]=u.z;}
 }else if(kind==2)for(int m=0;m<5;m++)out[m]=d.c.fs[s][m];
}
#include "flux_kernels.cuh"
__global__ void prepare(Data d,const V*bi,V*bt,V*up,double*wh,double*wn,double*alpha){
 IDX(d.c.nc);primitive(d.uh+5*i,wh+5*i,d.c);primitive(d.un+5*i,wn+5*i,d.c);
 bt[i]=bi[i]+d.bg[i];NI q=numbers(d.c,wh[5*i],wn[5*i]);
 up[i]=d.mat[i]?V():q.ch*vel(wh+5*i)+q.cn*vel(wn+5*i);
 alpha[i]=d.mat[i]||!d.c.hall?0.:d.taper[i]*d.c.hcoef/q.eff;
}
__global__ void pressure_grad(Data d,const double*wh,const double*wn,V*g){
 IDX(d.c.nc);V sum;
 if(!d.mat[i])for(int k=d.cp[i];k<d.cp[i+1];k++){
  int f=d.cf[k],a=d.fp[f];double p=wh[5*i+4]+wn[5*i+4];
  if(d.fp[f+1]-a==2){int o=d.fc[a]==i?d.fc[a+1]:d.fc[a];if(!d.mat[o])p=.5*(p+wh[5*o+4]+wn[5*o+4]);}
  sum+=(p*d.cs[k])*d.fa[f];
 }g[i]=(1/d.vol[i])*sum;
}
__global__ void timestep(Data d,const double*wh,const double*wn,const V*b,double*out){
 IDX(d.c.nc);if(d.mat[i]){out[i]=DBL_MAX;return;}
 Cfg c=d.c;double dt=DBL_MAX,b2=dot(b[i],b[i]),rho=fmax(wh[5*i]+wn[5*i],c.rdt);
 if(c.gyro>0&&c.induce>0){double om=c.induce*sqrt(b2)*fmax(c.mref/c.mh,c.mref/c.mn);if(om>0)dt=fmin(dt,c.gyro/om);}
 for(int s=0;s<2;s++){
  const double*w=(s==0?wh:wn)+5*i;double cs2=c.gamma*w[4]/fmax(w[0],1e-30),den=0;
  for(int k=d.cp[i];k<d.cp[i+1];k++){
   int f=d.cf[k];double a=d.area[f];V n=(1/a)*d.fa[f];
   double va=c.ma*b2/rho,van=c.ma*dot(b[i],n)*dot(b[i],n)/rho,t=cs2+va;
   double cf=sqrt(.5*(t+sqrt(fmax(0.,t*t-4*cs2*van))));
   den+=(fabs(dot(vel(w),n))+cf)*a;
  }if(den>0)dt=fmin(dt,c.cfl*d.vol[i]/den);
 }out[i]=dt;
}
__global__ void gyration(Data d,const V*b,double dt){
 IDX(d.c.nc);Cfg c=d.c;if(d.mat[i]||!c.lorentz||c.induce<=0)return;
 double*uh=d.uh+5*i,*un=d.un+5*i,wh[5],wn[5];
 primitive(uh,wh,c);primitive(un,wn,c);NI n=numbers(c,uh[0],un[0]);
 double ah=c.induce*c.mref/c.mh,an=c.induce*c.mref/c.mn,bm=norm(b[i]),den=ah*n.cn+an*n.ch;
 if(bm<=0||den<=0)return;V bh=(1/bm)*b[i],u=vel(wh),v=vel(wn),w=u-v,wp=w-dot(w,bh)*bh;
 double th=den*bm*dt;V dw=(cos(th)-1)*wp+sin(th)*cross(wp,bh);
 V u2=u+(ah*n.cn/den)*dw,v2=v-(an*n.ch/den)*dw;
 uh[1]=uh[0]*u2.x;uh[2]=uh[0]*u2.y;uh[3]=uh[0]*u2.z;uh[4]+=.5*uh[0]*(dot(u2,u2)-dot(u,u));
 un[1]=un[0]*v2.x;un[2]=un[0]*v2.y;un[3]=un[0]*v2.z;un[4]+=.5*un[0]*(dot(v2,v2)-dot(v,v));
}
__global__ void advance_fluid(Data d,const double*wh,const double*wn,const V*b,const V*j,const V*dp,
                             const double*fh,const double*fn,double dt,int*bad){
 IDX(d.c.nc);if(d.mat[i])return;Cfg c=d.c;NI ni=numbers(c,wh[5*i],wn[5*i]);
 for(int s=0;s<2;s++){
  const double*w=(s==0?wh:wn)+5*i,*flux=s==0?fh:fn;double*u=(s==0?d.uh:d.un)+5*i,r[5]{};
  for(int k=d.cp[i];k<d.cp[i+1];k++)for(int m=0;m<5;m++)r[m]-=d.cs[k]*flux[5*d.cf[k]+m]/d.vol[i];
  double ns=s==0?ni.nh:ni.nn,ws=s==0?ni.wh:ni.wn,rho=fmax(w[0],0.);V vel0=vel(w),S;
  if(c.lorentz)S+=(c.ma*ws)*cross(j[i],b[i]);if(c.amb)S-=ws*dp[i];
  r[1]+=S.x;r[2]+=S.y;r[3]+=S.z;r[4]+=dot(vel0,S)+(rho>1e-30?.5*dt*dot(S,S)/rho:0.);
  if(c.chemistry){
   double vst=d.vst[i],u2=dot(vel0,vel0),T=w[4]/(rho>0?rho:1e-300)/(s==0?c.sch:c.scn)*c.tref,ms=c.mh+c.mn;
   double b1=vst*(c.tn-T)*(s==0?c.mh/ms:.5),b2=(s==0?c.mn/ms:.5)*vst;
   r[1]-=c.a4*rho*w[1]*vst;r[2]-=c.a4*rho*w[2]*vst;r[3]-=c.a4*rho*w[3]*vst;
   r[4]-=c.a4*rho*u2*vst;r[4]+=c.a5*ns*b1;r[4]+=c.a4*rho*u2*b2;
   if(s==1){r[0]+=c.a1*d.photo[i];r[4]+=c.a6*d.photo[i]*c.tn;}
  }
  for(int m=0;m<5;m++){u[m]+=dt*r[m];if(!isfinite(u[m]))atomicExch(bad,1);}
  double ke=u[0]>0?.5*(u[1]*u[1]+u[2]*u[2]+u[3]*u[3])/u[0]:0.;
  if(!(u[0]>=c.rf)){double w0[5]={c.rf,0,0,0,c.pf};conservative(w0,u,c);}
  else if((c.gamma-1)*(u[4]-ke)<c.pf){double w0[5];primitive(u,w0,c);conservative(w0,u,c);}
 }
}

__global__ void node_pressure(Data d,const double*wh,const double*wn,double*pn){
 IDX(d.c.nn);double sum=0,w=0;
 for(int k=d.np[i];k<d.np[i+1];k++){int c=d.nc[k];sum+=d.vol[c]*(wh[5*c+4]+wn[5*c+4]);w+=d.vol[c];}
 pn[i]=w>0?sum/w:0.;
}
__global__ void finish_emf(Data d,const double*wh,const double*wn,const double*pn,double*E){
 IDX(d.c.ne);
 if(d.c.amb){
  double h=0,n=0,w=0;
  for(int k=d.ecp[i];k<d.ecp[i+1];k++){
   int c=d.ecc[k];if(d.mat[c])continue;h+=d.ecw[k]*wh[5*c];n+=d.ecw[k]*wn[5*c];w+=d.ecw[k];
  }
  int a=d.ea[i],b=d.eb[i];
  if(w>0&&d.np[a+1]>d.np[a]&&d.np[b+1]>d.np[b])E[i]-=d.c.pressure*(pn[b]-pn[a])/numbers(d.c,h/w,n/w).eff;
 }
 if(d.mode[i]==1)E[i]=0.;else if(d.mode[i]==2)E[i]=d.einf[i];
}
__global__ void apply_f(Data d,const double*phi,const V*j,const V*b0,const double*alpha,double*out){
 IDX(d.c.ne);double r=0,h=0;
 if(d.c.resistive)for(int k=d.ep[i];k<d.ep[i+1];k++){int f=d.ef[k];r+=d.es[k]*d.star2[f]*phi[f];}
 if(d.c.hall)for(int k=d.ecp[i];k<d.ecp[i+1];k++){
  int c=d.ecc[k];if(alpha[c]!=0)h+=dot(alpha[c]*cross(j[c],b0[c]),d.ecw[k]*d.ev[i]);
 }out[i]=d.m[i]*r+h;
}
__global__ void final_check(Data d,int*bad){
 IDX(d.c.nc);for(int m=0;m<5;m++)if(!isfinite(d.uh[5*i+m])||!isfinite(d.un[5*i+m]))atomicExch(bad,1);
}
