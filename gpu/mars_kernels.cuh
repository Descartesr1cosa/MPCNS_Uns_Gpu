#pragma once
#include "mars_model.h"
#include "mesh_kernels.cuh"
#include "mars_chemistry.cuh"
#include <thrust/complex.h>
constexpr int NS=10,NN=12,NR=10,NPH=14;   // ions, neutrals (reactive), photo rates
__device__ void ghost(Data d,int f,int s,const double*w,V,double*out){
 int kind=d.kind[f];const double*q=w;
 if(kind==1)q=d.wall+(size_t(d.wallid[f])*NS+s)*5;   // photochemical-equilibrium lower boundary
 else if(kind==2)q=d.c.fs[s];
 for(int m=0;m<5;m++)out[m]=q[m];
}
#include "flux_kernels.cuh"
__global__ void prim_state(Data d,const double*u,double*w){IDX(d.c.nc);primitive(u+5*i,w+5*i,d.c);}
// u, w: species-major [NS][nc][5]
__global__ void moments(Data d,const double*u,const double*w,const V*bi,V*bt,V*up,double*ne,double*ne_eff,double*pe,double*alpha){
 IDX(d.c.nc);const Cfg&c=d.c;double n_e=0,p=0;V v;
 for(int s=0;s<NS;s++){
  size_t o=(size_t(s)*c.nc+i)*5;double n=fmax(u[o],0.)*c.rho_ref/(c.mass[s]*c.n_ref);
  n_e+=n;p+=w[o+4];v+=n*vel(w+o);
 }
 ne[i]=n_e;ne_eff[i]=sqrt(n_e*n_e+c.nef*c.nef);pe[i]=p;
 up[i]=d.mat[i]?V():(n_e>1e-300?1./n_e:0.)*v;bt[i]=bi[i]+d.bg[i];
 alpha[i]=d.mat[i]||!c.hall?0.:c.hcoef/ne_eff[i];
}
__global__ void pressure_grad(Data d,const double*pe,V*g){
 IDX(d.c.nc);V sum;
 if(!d.mat[i])for(int k=d.cp[i];k<d.cp[i+1];k++){
  int f=d.cf[k],a=d.fp[f];double p=pe[i];
  if(d.fp[f+1]-a==2){int o=d.fc[a]==i?d.fc[a+1]:d.fc[a];if(!d.mat[o])p=.5*(p+pe[o]);}
  sum+=(p*d.cs[k])*d.fa[f];
 }g[i]=(1/d.vol[i])*sum;
}
__global__ void timestep(Data d,const double*u,const double*w,const V*b,const V*up,double*out){
 IDX(d.c.nc);if(d.mat[i]){out[i]=DBL_MAX;return;}
 const Cfg&c=d.c;double dt=DBL_MAX,rho=0,p=0;
 for(int s=0;s<NS;s++){
  const double*q=w+(size_t(s)*c.nc+i)*5;double cs=sqrt(c.gamma*q[4]/q[0]),den=0;
  for(int k=d.cp[i];k<d.cp[i+1];k++){int f=d.cf[k];den+=fabs(dot(vel(q),d.fa[f]))+cs*d.area[f];}
  if(den>0)dt=fmin(dt,c.cfl*d.vol[i]/den);
 }
 for(int s=0;s<NS;s++){size_t o=(size_t(s)*c.nc+i)*5;rho+=fmax(u[o],0.);p+=fmax(w[o+4],0.);}
 rho=fmax(rho,c.rf);p=fmax(p,c.pf);
 double cs2=c.gamma*p/rho,va2=c.mag*dot(b[i],b[i])/rho,den=0;
 for(int k=d.cp[i];k<d.cp[i+1];k++){
  int f=d.cf[k];double a=d.area[f],bn=dot(b[i],d.fa[f])/a,van2=c.mag*bn*bn/rho,t=cs2+va2;
  double cf=sqrt(.5*(t+sqrt(fmax(0.,t*t-4.*cs2*van2))));
  den+=fabs(dot(up[i],d.fa[f]))+cf*a;
 }
 if(den>0)dt=fmin(dt,c.cfl*d.vol[i]/den);
 out[i]=dt;
}
// flux divergence + explicit J x B and ambipolar forces of one ion
__global__ void advance_ion(Data d,int s,double*u,const double*w,const V*b,const V*j,const V*dp,const double*ne_eff,
                            const double*flux,double dt,int*bad){
 IDX(d.c.nc);if(d.mat[i])return;const Cfg&c=d.c;double r[5]{},*q=u+5*i;
 for(int k=d.cp[i];k<d.cp[i+1];k++)for(int m=0;m<5;m++)r[m]-=d.cs[k]*flux[5*d.cf[k]+m]/d.vol[i];
 double share=fmax(q[0],0.)*c.rho_ref/(c.mass[s]*c.n_ref)/ne_eff[i];
 V f=(share*c.mag)*cross(j[i],b[i]);if(c.amb)f-=share*dp[i];
 r[1]+=f.x;r[2]+=f.y;r[3]+=f.z;r[4]+=dot(f,vel(w+5*i));
 for(int m=0;m<5;m++){q[m]+=dt*r[m];if(!isfinite(q[m]))atomicExch(bad,1);}
}
__global__ void node_pressure(Data d,const double*pe,double*pn){
 IDX(d.c.nn);double sum=0,wt=0;
 for(int k=d.np[i];k<d.np[i+1];k++){int c=d.nc[k];sum+=d.vol[c]*pe[c];wt+=d.vol[c];}
 pn[i]=wt>0?sum/wt:0.;
}
__global__ void finish_emf(Data d,const double*ne,const double*pn,double*E){
 IDX(d.c.ne);
 if(d.c.amb){
  double n=0,wt=0;
  for(int k=d.ecp[i];k<d.ecp[i+1];k++){int c=d.ecc[k];if(d.mat[c])continue;n+=d.ecw[k]*ne[c];wt+=d.ecw[k];}
  int a=d.ea[i],b=d.eb[i];
  if(wt>0&&d.np[a+1]>d.np[a]&&d.np[b+1]>d.np[b]){n/=wt;E[i]-=d.c.pressure*(pn[b]-pn[a])/sqrt(n*n+d.c.nef*d.c.nef);}
 }
 if(d.mode[i]==1)E[i]=0.;else if(d.mode[i]==2)E[i]=d.einf[i];
}
__global__ void apply_f(Data d,const V*j,const V*b0,const double*alpha,double*out){
 IDX(d.c.ne);double h=0;
 if(d.c.hall)for(int k=d.ecp[i];k<d.ecp[i+1];k++){int c=d.ecc[k];if(alpha[c]!=0)h+=dot(alpha[c]*cross(j[c],b0[c]),d.ecw[k]*d.ev[i]);}
 out[i]=h;
}
// Stiff sources, point implicit (MarsSolver::implicit_sources_): gyration about B (Crank-Nicolson, coupled ten ions),
// ion-neutral drag, thermal relaxation + frictional heating.
__global__ void implicit_sources(Data d,double*u,const V*bt,double dt){
 IDX(d.c.nc);if(d.mat[i])return;const Cfg&c=d.c;using cd=thrust::complex<double>;
 double nrel[NS],ntot=0;double*U[NS];
 for(int s=0;s<NS;s++){U[s]=u+(size_t(s)*c.nc+i)*5;nrel[s]=fmax(U[s][0],0.)*c.rho_ref/(c.mass[s]*c.n_ref);ntot+=nrel[s];}
 V B=bt[i];double Bm=norm(B);
 if(ntot>1e-300&&Bm>1e-30){
  V k=(1.0/Bm)*B,t=fabs(k.x)<0.9?V(1,0,0):V(0,1,0),e1=cross(k,t);e1=(1.0/norm(e1))*e1;V e2=cross(k,e1);
  cd z[NS],al[NS],Z0(0.,0.);
  for(int s=0;s<NS;s++){
   double rho=fmax(U[s][0],c.rf);V v(U[s][1]/rho,U[s][2]/rho,U[s][3]/rho);
   z[s]=cd(dot(v,e1),dot(v,e2));al[s]=cd(0.0,c.q*c.B*c.L/(c.mass[s]*c.U)*Bm*dt*0.5);Z0+=(nrel[s]/ntot)*z[s];
  }
  cd Pn(0.,0.),Qn(0.,0.);
  for(int s=0;s<NS;s++){double chi=nrel[s]/ntot;cd a=al[s];Pn+=chi*(z[s]*(1.0-a)+a*Z0)/(1.0+a);Qn+=chi*a/(1.0+a);}
  cd Zn=Pn/(1.0-Qn);
  for(int s=0;s<NS;s++){
   cd a=al[s],zn=(z[s]*(1.0-a)+a*(Z0+Zn))/(1.0+a);
   double rho=fmax(U[s][0],c.rf);V v(U[s][1]/rho,U[s][2]/rho,U[s][3]/rho);double vpar=dot(v,k);
   V vn=vpar*k+zn.real()*e1+zn.imag()*e2;
   U[s][4]+=0.5*rho*(dot(vn,vn)-dot(v,v));U[s][1]=rho*vn.x;U[s][2]=rho*vn.y;U[s][3]=rho*vn.z;
  }
 }
 double coll[NR],collision=0;
 for(int n=0;n<NR;n++){coll[n]=fmax(d.neutral[size_t(i)*NN+n],0.0)*2.0e-10;collision+=coll[n];}
 double nu=c.time_ref*collision;
 // neutral masses of the reactive list (MarsZ5 uses the ion mass table for them)
 for(int s=0;s<NS;s++){
  double*q=U[s],m=c.mass[s],rho=fmax(q[0],c.rf);V v(q[1]/rho,q[2]/rho,q[3]/rho);
  double ke_old=0.5*rho*dot(v,v),den=1.0+nu*dt;q[1]/=den;q[2]/=den;q[3]/=den;
  double ke=ke_old/(den*den),p=fmax((c.gamma-1.0)*(q[4]-ke),c.pf),b1c=0,b2=0;
  for(int n=0;n<NR;n++){double mm=m+c.mass[n];b1c+=m*coll[n]/mm;b2+=c.mass[n]*coll[n]/mm;}
  double n_m3=rho*c.rho_ref/m,ns_cm3=n_m3*1e-6,kk=c.a5*ns_cm3*b1c,cT=c.p_ref/(fmax(n_m3,1.0)*c.kB);
  double Sf=c.time_ref*rho*dot(v,v)*b2,pn;
  if(p*cT>=50.0)pn=(p+dt*(c.gamma-1.0)*(kk*185.0+Sf))/(1.0+dt*(c.gamma-1.0)*kk*cT);
  else pn=p+dt*(c.gamma-1.0)*(kk*(185.0-50.0)+Sf);
  q[4]=pn/(c.gamma-1.0)+ke;
 }
}
// Cell-local coupled backward-Euler photochemistry (MarsSolver::chemistry_)
__global__ void chemistry(Data d,double*u,double dt,int*failed){
 IDX(d.c.nc);if(d.mat[i])return;const Cfg&c=d.c;
 const double g=c.gamma,dt_s=dt*c.time_ref,Efloor=c.pf/(g-1.0);
 MARS::ChemistryInput input;std::array<double,MARS::NumSpecies> floor_cm3{},estar{},speed2{};double ne_m3=0,pe_Pa=0;
 for(int n=0;n<NN;n++)input.neutral_cm3[n]=fmax(d.neutral[size_t(i)*NN+n],0.0);
 for(int n=0;n<NPH;n++)input.photo_cm3_s[n]=fmax(d.photo[size_t(i)*NPH+n],0.0);
 for(int s=0;s<NS;s++){
  const double*q=u+(size_t(s)*c.nc+i)*5;double rho=fmax(q[0],c.rf),sp2=(q[1]*q[1]+q[2]*q[2]+q[3]*q[3])/(rho*rho);
  double kin=0.5*rho*sp2,Et=fmax(q[4],kin+Efloor),p=fmax((g-1.0)*(Et-kin),c.pf),n_m3=rho*c.rho_ref/c.mass[s];
  input.ion_cm3[s]=n_m3*1e-6;floor_cm3[s]=c.rf*c.rho_ref/c.mass[s]*1e-6;
  input.ion_temperature_K[s]=p*c.p_ref/(fmax(n_m3,1.0)*c.kB);estar[s]=Et;speed2[s]=sp2;ne_m3+=n_m3;pe_Pa+=p*c.p_ref;
 }
 input.electron_temperature_K=pe_Pa/(fmax(ne_m3,1.0)*c.kB);
 MARS::PointImplicitChemistryResult chem=MARS::SolvePointImplicitChemistry(input,dt_s,floor_cm3,16,1.0e-8);
 for(int sub=2;!chem.converged&&sub<=16;sub*=2){
  MARS::ChemistryInput si=input;bool ok=true;int iters=0;MARS::PointImplicitChemistryResult last;MARS::ChemistryRates avg;
  for(int k=0;k<sub;++k){
   si.ion_cm3=k==0?input.ion_cm3:last.ion_cm3;
   last=MARS::SolvePointImplicitChemistry(si,dt_s/sub,floor_cm3,16,1.0e-8);
   iters+=last.iterations;if(!last.converged){ok=false;break;}
   for(int s=0;s<NS;s++){avg.production_cm3_s[s]+=last.rates.production_cm3_s[s]/sub;avg.loss_cm3_s[s]+=last.rates.loss_cm3_s[s]/sub;}
   avg.electron_production_cm3_s+=last.rates.electron_production_cm3_s/sub;
   avg.electron_loss_cm3_s+=last.rates.electron_loss_cm3_s/sub;
  }
  if(ok){chem=last;chem.iterations=iters;chem.rates=avg;}
 }
 if(!chem.converged){atomicExch(failed,i+1);return;}
 double ne_new=0;for(int s=0;s<NS;s++)ne_new+=chem.ion_cm3[s];
 for(int s=0;s<NS;s++){
  double*q=u+(size_t(s)*c.nc+i)*5;double n_new=chem.ion_cm3[s];
  double loss_coef=chem.rates.loss_cm3_s[s]/fmax(n_new,1.0e-300),mom_den=1.0+dt_s*loss_coef;
  for(int m=1;m<4;m++)q[m]/=mom_den;
  double loss_mass=chem.rates.loss_cm3_s[s]*1.0e6*c.mass[s]/c.rho_ref*c.time_ref,efrac=n_new/fmax(ne_new,1.0e-300);
  double pos=c.energy_scale*(chem.rates.production_cm3_s[s]*185.0+efrac*chem.rates.electron_production_cm3_s*185.0);
  double neg=c.energy_scale*(chem.rates.loss_cm3_s[s]*fmax(input.ion_temperature_K[s],50.0)+
                             efrac*chem.rates.electron_loss_cm3_s*fmax(input.electron_temperature_K,50.0))+0.5*loss_mass*speed2[s];
  double e_den=1.0+dt*neg/fmax(estar[s],Efloor);
  q[0]=n_new*1.0e6*c.mass[s]/c.rho_ref;q[4]=(estar[s]+dt*pos)/e_den;
  if(!isfinite(q[0])||!isfinite(q[1])||!isfinite(q[2])||!isfinite(q[3])||!isfinite(q[4])||!(mom_den>0)||!(e_den>0))atomicExch(failed,i+1);
 }
}
__global__ void floors(Data d,double*u){
 IDX(d.c.nc);if(d.mat[i])return;const Cfg&c=d.c;
 for(int s=0;s<NS;s++){
  double*q=u+(size_t(s)*c.nc+i)*5,rho=q[0];
  if(!isfinite(rho)||rho<c.rf){double k=c.rf/fmax(rho,1e-30);for(int m=1;m<4;m++)q[m]*=k;q[0]=rho=c.rf;}
  double ke=0.5*(q[1]*q[1]+q[2]*q[2]+q[3]*q[3])/rho;q[4]=fmax(q[4],ke+c.pf/(c.gamma-1.0));
 }
}
__global__ void final_check(Data d,const double*u,int*bad){
 IDX(d.c.nc);for(int s=0;s<NS;s++)for(int m=0;m<5;m++)if(!isfinite(u[(size_t(s)*d.c.nc+i)*5+m]))atomicExch(bad,1);
}
