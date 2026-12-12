#pragma once
// Limited linear reconstruction and Rusanov fluxes (one fluid per call).  Define before including:
//   __device__ void ghost(Data d,int face,int species,const double*w,V n,double*out);
__global__ void gradients(Data d,const double*w,int s,V*g){
 IDX(d.c.nc);for(int m=0;m<5;m++)g[5*i+m]=V();if(!d.sv[i]||!d.c.second)return;
 double lo[5],hi[5];V r[5];const double*wc=w+5*i;
 for(int m=0;m<5;m++)lo[m]=hi[m]=wc[m];
 for(int k=d.sp[i];k<d.sp[i+1];k++){
  int nb=d.sn[k];double gh[5];const double*wn;
  if(nb>=0)wn=w+5*nb;
  else{int f=-nb-1,sgn=1;for(int q=d.cp[i];q<d.cp[i+1];q++)if(d.cf[q]==f){sgn=d.cs[q];break;}
   ghost(d,f,s,wc,(sgn/d.area[f])*d.fa[f],gh);wn=gh;}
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
  double in[5],gh[5];face_state(d,w,g,c,i,in);ghost(d,i,s,in,sgn*n,gh);
  for(int m=0;m<5;m++){l[m]=sgn>0?in[m]:gh[m];r[m]=sgn>0?gh[m]:in[m];}
 }
 conservative(l,ul,d.c);conservative(r,ur,d.c);
 double vl=dot(vel(l),n),vr=dot(vel(r),n),sp=fmax(fabs(vl)+sqrt(d.c.gamma*l[4]/l[0]),fabs(vr)+sqrt(d.c.gamma*r[4]/r[0]));
 double fl[5]={l[0]*vl,l[0]*vl*l[1]+l[4]*n.x,l[0]*vl*l[2]+l[4]*n.y,l[0]*vl*l[3]+l[4]*n.z,vl*(ul[4]+l[4])};
 double fr[5]={r[0]*vr,r[0]*vr*r[1]+r[4]*n.x,r[0]*vr*r[2]+r[4]*n.y,r[0]*vr*r[3]+r[4]*n.z,vr*(ur[4]+r[4])};
 for(int m=0;m<5;m++)fo[m]=d.area[i]*(.5*(fl[m]+fr[m])-.5*sp*(ur[m]-ul[m]));
}
