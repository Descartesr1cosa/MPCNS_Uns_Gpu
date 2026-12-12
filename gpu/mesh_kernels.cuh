#pragma once
// Model-independent cell/face/edge kernels shared by the Mercury, Lunar and Mars libraries.
// The including translation unit provides `Cfg` and `Data` with the common mesh member names (see mesh_data.h).
#include <cuda_runtime.h>
#include <cfloat>
#define IDX(N) int i=blockIdx.x*blockDim.x+threadIdx.x;if(i>=N)return
__device__ V vel(const double*w){return {w[1],w[2],w[3]};}
__device__ void primitive(const double*u,double*w,const Cfg&c){
 w[0]=fmax(u[0],c.rf);for(int i=1;i<4;i++)w[i]=u[i]/w[0];
 w[4]=fmax((c.gamma-1)*(u[4]-.5*w[0]*dot(vel(w),vel(w))),c.pf);
}
__device__ void conservative(const double*w,double*u,const Cfg&c){
 u[0]=w[0];for(int i=1;i<4;i++)u[i]=w[0]*w[i];u[4]=w[4]/(c.gamma-1)+.5*w[0]*dot(vel(w),vel(w));
}
__global__ void reconstruct(Data d,const double*phi,V*b){
 IDX(d.c.nc);V s;for(int k=d.cp[i];k<d.cp[i+1];k++)s+=phi[d.cf[k]]*d.recon[k];b[i]=s;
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
__global__ void curl_edge(Data d,const double*x,double*y){
 IDX(d.c.nf);double s=0;for(int k=d.qp[i];k<d.qp[i+1];k++)s+=d.qs[k]*x[d.qe[k]];y[i]=s;
}
__global__ void combine_a(Data d,const double*x,double*y,double dt){
 IDX(d.c.ne);y[i]=x[i]+dt*y[i];
}
__global__ void faraday(Data d,const double*E,double dt,int*bad){
 IDX(d.c.nf);double s=0;for(int k=d.qp[i];k<d.qp[i+1];k++)s+=d.qs[k]*E[d.qe[k]];
 d.phi[i]-=dt*s;if(!isfinite(d.phi[i]))atomicExch(bad,1);
}
