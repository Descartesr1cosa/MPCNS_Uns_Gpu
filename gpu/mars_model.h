#pragma once
// Mars (ten ions, photochemistry, crustal dipoles, Hall) binary interchange between the C++ adapter and CUDA.
#include "mesh_data.h"
struct Cfg {
 int nc=0,nf=0,ne=0,nn=0,second=0,amb=0,hall=0,restart=20,maxit=100,reserved=0;
 double gamma=0,hcoef=0,pressure=0,mag=0,nef=0,rf=0,pf=0,cfl=0,rel=0,cuct=0,rtol=0,time=0;
 double rho_ref=0,n_ref=0,kB=0,p_ref=0,time_ref=0,sw_rf=0;
 double q=0,B=0,L=0,U=0;        // gyrofrequency scaling
 double a5=0,energy_scale=0;    // thermal relaxation, chemical energy sources
 double mass[10]{};             // ion masses [kg]
 double fs[10][5]{};            // far-field state of every ion
};
#define ARRAYS(X) MESH_ARRAYS(X) \
 X(double,u0) X(double,neutral) X(double,photo) X(int,wallid) X(double,wall)
DEFINE_BUNDLE(0x315352414D55474DULL)
