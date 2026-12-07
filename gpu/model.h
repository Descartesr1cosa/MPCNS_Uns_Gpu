#pragma once
// Binary interchange between the numerical reference and CUDA kernels.
#include <cmath>
#include <cstdint>
#include <vector>
#include <fstream>
#include <stdexcept>
#ifdef __CUDACC__
#define HD __host__ __device__
#else
#define HD
#endif
struct V {
 double x=0,y=0,z=0;
 HD V()=default;
 HD V(double a,double b,double c):x(a),y(b),z(c){}
 HD V& operator+=(V b){x+=b.x;y+=b.y;z+=b.z;return *this;}
 HD V& operator-=(V b){x-=b.x;y-=b.y;z-=b.z;return *this;}
 HD V& operator*=(double s){x*=s;y*=s;z*=s;return *this;}
};
HD inline V operator+(V a,V b){return a+=b;}
HD inline V operator-(V a,V b){return a-=b;}
HD inline V operator*(double s,V a){return a*=s;}
HD inline V operator*(V a,double s){return a*=s;}
HD inline double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
HD inline V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
HD inline double norm(V a){return sqrt(dot(a,a));}
struct Cfg {
 int nc=0,nf=0,ne=0,nn=0,second=0,chemistry=0,lorentz=0,amb=0,hall=0,resistive=0,restart=20,maxit=100;
 double gamma=0,mref=0,mh=0,mn=0,ma=0,induce=0,sch=0,scn=0,nef=0,tref=0,a1=0,a4=0,a5=0,a6=0,pressure=0,hcoef=0;
 double cfl=0,rf=0,pf=0,rdt=0,gyro=0,rel=0,cuct=0,rtol=0,tn=0,time=0;
 double fs[2][5]{};
};
#define ARRAYS(X) \
 X(int,cp) X(int,cf) X(int,cs) X(int,fp) X(int,fc) X(int,fs) \
 X(int,ep) X(int,ef) X(int,es) X(int,qp) X(int,qe) X(int,qs) \
 X(int,ecp) X(int,ecc) X(int,ea) X(int,eb) X(int,np) X(int,nc) \
 X(int,gp) X(int,gn) X(int,sp) X(int,sn) X(int,sv) \
 X(int,mat) X(int,kind) X(int,mode) \
 X(V,cc) X(V,fcen) X(V,fa) X(V,ev) X(V,em) X(V,recon) X(V,gcoef) X(V,sd) \
 X(V,bg) X(double,vol) X(double,area) X(double,len) X(double,star2) \
 X(double,ecw) X(double,efw) X(double,sw) X(double,si) \
 X(double,m) X(double,d2) X(double,taper) X(double,photo) X(double,vst) \
 X(double,pbg) X(double,einf) X(double,uh) X(double,un) X(double,phi)
struct Host {
 Cfg cfg;
 #define DECL(T,N) std::vector<T> N;
 ARRAYS(DECL)
 #undef DECL
};
struct Data {
 Cfg c;
 #define DECL(T,N) T* N=nullptr;
 ARRAYS(DECL)
 #undef DECL
};
inline void save_bundle(const char* path,const Host& h){
 std::ofstream f(path,std::ios::binary);
 const uint64_t magic=0x344750554352454dULL,version=1;
 f.write((const char*)&magic,8);f.write((const char*)&version,8);
 f.write((const char*)&h.cfg,sizeof(Cfg));
 #define WRITE(T,N) {uint64_t n=h.N.size();f.write((const char*)&n,8);f.write((const char*)h.N.data(),n*sizeof(T));}
 ARRAYS(WRITE)
 #undef WRITE
 if(!f) throw std::runtime_error("Cannot write bundle");
}
inline Host load_bundle(const char* path){
 Host h;std::ifstream f(path,std::ios::binary);uint64_t magic=0,v=0;
 f.read((char*)&magic,8);f.read((char*)&v,8);
 if(magic!=0x344750554352454dULL||v!=1) throw std::runtime_error("Invalid bundle/version");
 f.read((char*)&h.cfg,sizeof(Cfg));
 #define READ(T,N) {uint64_t n=0;f.read((char*)&n,8);if(!f||n>2147483647ULL)throw std::runtime_error("Invalid array length");h.N.resize(n);f.read((char*)h.N.data(),n*sizeof(T));}
 ARRAYS(READ)
 #undef READ
 if(!f)throw std::runtime_error("Truncated bundle");
 return h;
}
