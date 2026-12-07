#pragma once
#include "model.h"
#include <cuda_runtime.h>
#include <cfloat>
struct NI{double nh,nn,ne,eff,ch,cn,wh,wn;};
__device__ NI numbers(Cfg c,double h,double n){
 NI q;q.nh=fmax(h,0.)/c.mh*c.mref;q.nn=fmax(n,0.)/c.mn*c.mref;q.ne=q.nh+q.nn;
 q.eff=sqrt(q.ne*q.ne+c.nef*c.nef);q.ch=q.ne>1e-300?q.nh/q.ne:1.;q.cn=q.ne>1e-300?q.nn/q.ne:0.;
 q.wh=q.nh/q.eff;q.wn=q.nn/q.eff;return q;
}
__device__ V vel(const double*w){return {w[1],w[2],w[3]};}
__device__ void primitive(const double*u,double*w,Cfg c){
 w[0]=fmax(u[0],c.rf);for(int i=1;i<4;i++)w[i]=u[i]/w[0];
 w[4]=fmax((c.gamma-1)*(u[4]-.5*w[0]*dot(vel(w),vel(w))),c.pf);
}
__device__ void conservative(const double*w,double*u,Cfg c){
 u[0]=w[0];for(int i=1;i<4;i++)u[i]=w[0]*w[i];u[4]=w[4]/(c.gamma-1)+.5*w[0]*dot(vel(w),vel(w));
}
#define IDX(N) int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=N)return
__global__ void reconstruct(Data d,const double*phi,V*b){
 IDX(d.c.nc);V s;for(int k=d.cp[i];k<d.cp[i+1];k++)s+=phi[d.cf[k]]*d.recon[k];b[i]=s;
}
__global__ void prepare(Data d,const V*bi,V*bt,V*up,double*wh,double*wn,double*alpha){
 IDX(d.c.nc);primitive(d.uh+5*i,wh+5*i,d.c);primitive(d.un+5*i,wn+5*i,d.c);
 bt[i]=bi[i]+d.bg[i];NI q=numbers(d.c,wh[5*i],wn[5*i]);
 up[i]=d.mat[i]?V():q.ch*vel(wh+5*i)+q.cn*vel(wn+5*i);
 alpha[i]=d.mat[i]||!d.c.hall?0.:d.taper[i]*d.c.hcoef/q.eff;
}
__global__ void grad_b(Data d,const V*b,V*grad){
 IDX(d.c.nc);V gx,gy,gz;
 for(int k=d.gp[i];k<d.gp[i+1];k++){
  V db=b[d.gn[k]]-b[i];gx+=db.x*d.gcoef[k];gy+=db.y*d.gcoef[k];gz+=db.z*d.gcoef[k];
 }grad[3*i]=gx;grad[3*i+1]=gy;grad[3*i+2]=gz;
}
__device__ V extrap(Data d,const V*b,const V*g,int c,int f){
 V dx=d.fcen[f]-d.cc[c];return b[c]+V(dot(g[3*c],dx),dot(g[3*c+1],dx),dot(g[3*c+2],dx));
}
__global__ void current(Data d,const V*b,const V*g,V*j){
 IDX(d.c.nc);V sum;
 for(int k=d.cp[i];k<d.cp[i+1];k++){
  int f=d.cf[k],a=d.fp[f];V bf=b[i];
  if(d.fp[f+1]-a==2){int o=d.fc[a]==i?d.fc[a+1]:d.fc[a];bf=.5*(extrap(d,b,g,i,f)+extrap(d,b,g,o,f));}
  sum+=cross(d.cs[k]*d.fa[f],bf);
 }j[i]=(1/d.vol[i])*sum;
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
__device__ void ghost(Data d,int kind,int s,const double*w,V n,double*out){
 for(int m=0;m<5;m++)out[m]=w[m];
 if(kind==1){
  if(s==1){out[0]=out[4]=1e-12;out[1]=out[2]=out[3]=0.;}
  else{V u=vel(w)-2*dot(vel(w),n)*n;out[1]=u.x;out[2]=u.y;out[3]=u.z;}
 }else if(kind==2)for(int m=0;m<5;m++)out[m]=d.c.fs[s][m];
}
__global__ void gradients(Data d,const double*w,int s,V*g){
 IDX(d.c.nc);for(int m=0;m<5;m++)g[5*i+m]=V();if(!d.sv[i]||!d.c.second)return;
 double lo[5],hi[5];V r[5];const double*wc=w+5*i;
 for(int m=0;m<5;m++)lo[m]=hi[m]=wc[m];
 for(int k=d.sp[i];k<d.sp[i+1];k++){
  int nb=d.sn[k];double gh[5];const double*wn;
  if(nb>=0)wn=w+5*nb;
  else{int f=-nb-1,sgn=1;for(int q=d.cp[i];q<d.cp[i+1];q++)if(d.cf[q]==f){sgn=d.cs[q];break;}
   ghost(d,d.kind[f],s,wc,(sgn/d.area[f])*d.fa[f],gh);wn=gh;}
  for(int m=0;m<5;m++){r[m]+=(d.sw[k]*(wn[m]-wc[m]))*d.sd[k];lo[m]=fmin(lo[m],wn[m]);hi[m]=fmax(hi[m],wn[m]);}
 }
 const double*I=d.si+9*i;
 for(int m=0;m<5;m++){
  V a={I[0]*r[m].x+I[1]*r[m].y+I[2]*r[m].z,I[3]*r[m].x+I[4]*r[m].y+I[5]*r[m].z,I[6]*r[m].x+I[7]*r[m].y+I[8]*r[m].z};
  double psi=1.;
  for(int k=d.cp[i];k<d.cp[i+1];k++){
   double dl=dot(a,d.fcen[d.cf[k]]-d.cc[i]);
   if(dl>1e-300)psi=fmin(psi,(hi[m]-wc[m])/dl);else if(dl< -1e-300)psi=fmin(psi,(lo[m]-wc[m])/dl);
   if(d.c.rel>0&&(m==0||m==4)&&fabs(dl)>1e-300)psi=fmin(psi,d.c.rel*wc[m]/fabs(dl));
  }g[5*i+m]=fmax(0.,fmin(1.,psi))*a;
 }
}
__device__ void face_state(Data d,const double*w,const V*g,int c,int f,double*out){
 V dx=d.fcen[f]-d.cc[c];for(int m=0;m<5;m++)out[m]=w[5*c+m]+dot(g[5*c+m],dx);
 if(out[0]<=0||out[4]<=0)for(int m=0;m<5;m++)out[m]=w[5*c+m];
}
__global__ void fluxes(Data d,const double*w,const V*g,int s,double*flux){
 IDX(d.c.nf);double*fo=flux+5*i;for(int m=0;m<5;m++)fo[m]=0.;
 int kind=d.kind[i];if(kind==4)return;int a=d.fp[i],ncell=d.fp[i+1]-a;
 V n=(1/d.area[i])*d.fa[i];double l[5],r[5],ul[5],ur[5];
 if(ncell==2&&kind==0){
  int L=d.fc[a],R=d.fc[a+1];if(d.fs[a]<0){int t=L;L=R;R=t;}
  face_state(d,w,g,L,i,l);face_state(d,w,g,R,i,r);
 }else{
  int c=d.fc[a],sgn=d.fs[a];if(ncell==2&&d.mat[c]){c=d.fc[a+1];sgn=d.fs[a+1];}
  double in[5],gh[5];face_state(d,w,g,c,i,in);ghost(d,kind,s,in,sgn*n,gh);
  for(int m=0;m<5;m++){l[m]=sgn>0?in[m]:gh[m];r[m]=sgn>0?gh[m]:in[m];}
 }
 conservative(l,ul,d.c);conservative(r,ur,d.c);
 double vl=dot(vel(l),n),vr=dot(vel(r),n),sp=fmax(fabs(vl)+sqrt(d.c.gamma*l[4]/l[0]),fabs(vr)+sqrt(d.c.gamma*r[4]/r[0]));
 double fl[5]={l[0]*vl,l[0]*vl*l[1]+l[4]*n.x,l[0]*vl*l[2]+l[4]*n.y,l[0]*vl*l[3]+l[4]*n.z,vl*(ul[4]+l[4])};
 double fr[5]={r[0]*vr,r[0]*vr*r[1]+r[4]*n.x,r[0]*vr*r[2]+r[4]*n.y,r[0]*vr*r[3]+r[4]*n.z,vr*(ur[4]+r[4])};
 for(int m=0;m<5;m++)fo[m]=d.area[i]*(.5*(fl[m]+fr[m])-.5*sp*(ur[m]-ul[m]));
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

__global__ void face_emf(Data d,const V*bi,const V*bt,const V*up,V*ef){
 IDX(d.c.nf);int a=d.fp[i],L=d.fc[a],R=L;
 if(d.fp[i+1]-a==2){R=d.fc[a+1];if(d.fs[a]<0){int q=L;L=R;R=q;}}
 V n=(1/d.area[i])*d.fa[i];double bn=(d.phi[i]+d.pbg[i])/d.area[i];
 V fl=dot(up[L],n)*bt[L]-bn*up[L],fr=dot(up[R],n)*bt[R]-bn*up[R];
 double speed=fmax(fabs(dot(up[L],n)),fabs(dot(up[R],n)));
 V F=.5*(fl+fr)-(.5*speed)*(bi[R]-bi[L]);ef[i]=-1.*cross(n,F);
}
struct EdgeQ {double a,sig,qa,qb;};
__device__ EdgeQ edgeq(Data d,int e,int f,V th,V e1,V e2,const V*up){
 V v=d.fcen[f]-d.em[e];v-=dot(v,th)*th;double nv=norm(v);V m=nv>0?(1/nv)*v:V();
 V n=(1/d.area[f])*d.fa[f];double a=0;
 for(int k=d.ecp[e];k<d.ecp[e+1];k++)a=fmax(a,fabs(dot(up[d.ecc[k]],m)));
 double sig=dot(th,cross(m,n));V q=(a*sig)*n;return {a,sig,dot(q,e1),dot(q,e2)};
}
__global__ void ideal_emf(Data d,const V*ef,const V*up,double*E){
 IDX(d.c.ne);E[i]=0.;bool fluid=false;
 for(int k=d.ecp[i];k<d.ecp[i+1];k++)fluid=fluid||!d.mat[d.ecc[k]];
 if(!fluid||d.len[i]<=0)return;
 V th=(1/d.len[i])*d.ev[i],a=fabs(th.x)<.9?V(1,0,0):V(0,1,0);
 V e1=cross(th,a);e1=(1/norm(e1))*e1;V e2=cross(th,e1);
 double Ec=0,M11=0,M12=0,M22=0,g1=0,g2=0;
 for(int k=d.ep[i];k<d.ep[i+1];k++){
  int f=d.ef[k];double w=d.efw[k];Ec+=w*dot(ef[f],d.ev[i]);
  auto q=edgeq(d,i,f,th,e1,e2,up);M11+=w*q.qa*q.qa;M12+=w*q.qa*q.qb;M22+=w*q.qb*q.qb;g1+=w*q.qa;g2+=w*q.qb;
 }
 double tr=M11+M22,eps=1e-14*tr,det=(M11+eps)*(M22+eps)-M12*M12,l1=0,l2=0;
 if(tr>0&&det>0){l1=((M22+eps)*g1-M12*g2)/det;l2=((M11+eps)*g2-M12*g1)/det;}
 double Eu=0;
 for(int k=d.ep[i];k<d.ep[i+1];k++){
  int f=d.ef[k];auto q=edgeq(d,i,f,th,e1,e2,up);
  double om=d.efw[k]*(1-(q.qa*l1+q.qb*l2));Eu+=om*q.a*q.sig*(d.phi[f]/d.area[f]);
 }E[i]=Ec+2*d.c.cuct*d.len[i]*Eu;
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
__global__ void curl_edge(Data d,const double*x,double*y){
 IDX(d.c.nf);double s=0;for(int k=d.qp[i];k<d.qp[i+1];k++)s+=d.qs[k]*x[d.qe[k]];y[i]=s;
}
__global__ void combine_a(Data d,const double*x,double*y,double dt){
 IDX(d.c.ne);y[i]=x[i]+dt*y[i];
}
__global__ void init_solve(Data d,const double*ex,const double*fn,const double*corr,double*x,double*b,double*inv,double dt){
 IDX(d.c.ne);x[i]=ex[i]+(d.mode[i]==2?0.:corr[i]);b[i]=ex[i]+fn[i];inv[i]=1/(1+dt*d.m[i]*d.d2[i]);
}
__global__ void residual(Data d,const double*b,const double*a,double*r){
 IDX(d.c.ne);r[i]=d.mode[i]==2?0.:b[i]-a[i];
}
__global__ void precond(Data d,const double*v,const double*inv,double*z){
 IDX(d.c.ne);z[i]=d.mode[i]==2?0.:v[i]*inv[i];
}
__global__ void mask_dir(Data d,double*x){IDX(d.c.ne);if(d.mode[i]==2)x[i]=0.;}
__global__ void correction(Data d,const double*x,const double*ex,double*corr){
 IDX(d.c.ne);corr[i]=d.mode[i]==2?0.:x[i]-ex[i];
}
__global__ void faraday(Data d,const double*E,double dt,int*bad){
 IDX(d.c.nf);double s=0;for(int k=d.qp[i];k<d.qp[i+1];k++)s+=d.qs[k]*E[d.qe[k]];
 d.phi[i]-=dt*s;if(!isfinite(d.phi[i]))atomicExch(bad,1);
}
__global__ void final_check(Data d,int*bad){
 IDX(d.c.nc);for(int m=0;m<5;m++)if(!isfinite(d.uh[5*i+m])||!isfinite(d.un[5*i+m]))atomicExch(bad,1);
}
