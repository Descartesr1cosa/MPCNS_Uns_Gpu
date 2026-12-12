#pragma once
// Lunar (single H+ fluid, Hall + resistive interior) binary interchange between the C++ adapter and CUDA.
#include "mesh_data.h"
struct WaveState {double rho=1,p=1;V B;};
struct Cfg {
 int nc=0,nf=0,ne=0,nn=0,second=0,lorentz=0,amb=0,hall=0,resistive=0,absorbing=1,restart=20,maxit=100,ilu=0,wave=0,ntable=0,reserved=0;
 double gamma=0,mref=0,mh=0,nef=0,ma=0,pressure=0,hcoef=0,cfl=0,rf=0,pf=0,rel=0,cuct=0,rtol=0,shift=0,time=0;
 double fs[5]{};               // solar wind (rho,u,v,w,p)
 V uinf;                       // solar-wind velocity
 double t0=0,dur=0,period=1,s_ref=0,speed=1;
 V uhat;
 WaveState s1,s2;
};
#define ARRAYS(X) MESH_ARRAYS(X) \
 X(double,u0) X(double,taper) X(double,m) X(double,d2) X(V,rcorr) X(V,ecorr) X(int,fk) X(double,tt) X(double,ts)
DEFINE_BUNDLE(0x3152414E554C474DULL)
