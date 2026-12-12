#pragma once
// Mesh operators common to the Lunar and Mars bundles (same member names as the Mercury model.h, which keeps its
// own list so that existing Mercury bundles/checkpoints stay valid).  Python reads these X(type,name) entries.
#include "vec.h"
#include <vector>
#include <fstream>
#include <stdexcept>
#define MESH_ARRAYS(X) \
 X(int,cp) X(int,cf) X(int,cs) X(int,fp) X(int,fc) X(int,fs) \
 X(int,ep) X(int,ef) X(int,es) X(int,qp) X(int,qe) X(int,qs) \
 X(int,ecp) X(int,ecc) X(int,ea) X(int,eb) X(int,np) X(int,nc) \
 X(int,gp) X(int,gn) X(int,sp) X(int,sn) X(int,sv) \
 X(int,mat) X(int,kind) X(int,mode) X(int,dir) \
 X(V,cc) X(V,fcen) X(V,fa) X(V,ev) X(V,em) X(V,recon) X(V,gcoef) X(V,sd) \
 X(V,bg) X(double,vol) X(double,area) X(double,len) X(double,star2) \
 X(double,ecw) X(double,efw) X(double,sw) X(double,si) X(double,pbg) X(double,einf) \
 X(double,phi)
// Defines Host, Data, save_bundle and load_bundle for a model that has defined Cfg and ARRAYS(X).
#define DECLARE_(T,N) std::vector<T> N;
#define POINTER_(T,N) T* N=nullptr;
#define WRITE_(T,N) {uint64_t n=h.N.size();f.write((const char*)&n,8);f.write((const char*)h.N.data(),n*sizeof(T));}
#define READ_(T,N) {uint64_t n=0;f.read((char*)&n,8);if(!f||n>2147483647ULL)throw std::runtime_error("Invalid array length");h.N.resize(n);f.read((char*)h.N.data(),n*sizeof(T));}
#define DEFINE_BUNDLE(MAGIC) \
struct Host { Cfg cfg; ARRAYS(DECLARE_) }; \
struct Data { Cfg c; ARRAYS(POINTER_) }; \
inline void save_bundle(const char* path,const Host& h){ \
 std::ofstream f(path,std::ios::binary);const uint64_t magic=MAGIC,version=1; \
 f.write((const char*)&magic,8);f.write((const char*)&version,8);f.write((const char*)&h.cfg,sizeof(Cfg)); \
 ARRAYS(WRITE_) \
 if(!f)throw std::runtime_error("Cannot write bundle"); \
} \
inline Host load_bundle(const char* path){ \
 Host h;std::ifstream f(path,std::ios::binary);uint64_t magic=0,v=0; \
 f.read((char*)&magic,8);f.read((char*)&v,8); \
 if(magic!=MAGIC||v!=1)throw std::runtime_error("Invalid bundle/version for this model"); \
 f.read((char*)&h.cfg,sizeof(Cfg)); \
 ARRAYS(READ_) \
 if(!f)throw std::runtime_error("Truncated bundle"); \
 return h; \
}
