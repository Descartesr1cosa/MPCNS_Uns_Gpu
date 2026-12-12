#pragma once
// Mesh operators of a single-rank mesh, identical to the ones gpu/export.cpp builds for Mercury.
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include "boundary/BoundaryInfo.h"
#include "uns/complex/Validate.h"
#include "uns/geometry/Geometry.h"
#include "uns/io/MeshIO.h"
namespace adapter {
using namespace uns;
inline V v(Vec3 a){return {a.x,a.y,a.z};}
template<class A> std::vector<int> ints(const A&a){
 std::vector<int> out;out.reserve(a.size());
 for(auto x:a){if((long long)x>2147483647LL)throw std::runtime_error("32-bit topology overflow");out.push_back(int(x));}return out;
}
inline std::vector<V> vs(const std::vector<Vec3>&a){std::vector<V> r;r.reserve(a.size());for(auto x:a)r.push_back(v(x));return r;}
inline bool inverse(double M[3][3],double I[9],double tol){
 double d=M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
 double s=std::max({M[0][0],M[1][1],M[2][2],1e-300});
 if(std::abs(d)<=tol*s*s*s){std::fill(I,I+9,0.);return false;}
 I[0]=(M[1][1]*M[2][2]-M[1][2]*M[2][1])/d;
 I[1]=(M[0][2]*M[2][1]-M[0][1]*M[2][2])/d;
 I[2]=(M[0][1]*M[1][2]-M[0][2]*M[1][1])/d;
 I[3]=(M[1][2]*M[2][0]-M[1][0]*M[2][2])/d;
 I[4]=(M[0][0]*M[2][2]-M[0][2]*M[2][0])/d;
 I[5]=(M[0][2]*M[1][0]-M[0][0]*M[1][2])/d;
 I[6]=(M[1][0]*M[2][1]-M[1][1]*M[2][0])/d;
 I[7]=(M[0][1]*M[2][0]-M[0][0]*M[2][1])/d;
 I[8]=(M[0][0]*M[1][1]-M[0][1]*M[1][0])/d;return true;
}
inline void outer(double M[3][3],V a,double w){double t[3]={a.x,a.y,a.z};for(int i=0;i<3;i++)for(int j=0;j<3;j++)M[i][j]+=w*t[i]*t[j];}
inline V mv(const double*I,V a){return {I[0]*a.x+I[1]*a.y+I[2]*a.z,I[3]*a.x+I[4]*a.y+I[5]*a.z,I[6]*a.x+I[7]*a.y+I[8]*a.z};}

inline LocalMesh read_single_rank_mesh(const std::string&geometry_dir){
 auto lm=io::read_local_mesh(geometry_dir+"/part_00000.unsb");
 int nr=0;MPI_Comm_size(MPI_COMM_WORLD,&nr);
 if(nr!=1||lm.nranks!=1)throw std::runtime_error("GPU adapter requires a single-rank mesh (proc_num=1)");
 auto topology=validate_topology(lm.mesh.cx);if(!topology.ok)throw std::runtime_error(topology.summary());
 return lm;
}
// Everything except model fields: connectivity, geometry, boundary classes and reconstruction stencils.
// `bg`, `pbg`, `einf`, `phi`, `dir` are sized here and filled by the model.
template<class H> void export_mesh(H&h,const LocalMesh&lm,const Geometry&g,const mhd::BoundaryInfo&bc){
 const auto&cx=lm.mesh.cx;auto&c=h.cfg;
 c.nc=cx.n_cells();c.nf=cx.n_faces();c.ne=cx.n_edges();c.nn=cx.n_nodes();
 h.kind=ints(bc.face_kind);h.mode=ints(bc.edge_mode);h.mat=ints(cx.cell_material);
 h.cp=ints(cx.c2f.ptr);h.cf=ints(cx.c2f.idx);h.cs=ints(cx.c2f.sgn);
 h.fp=ints(cx.f2c.ptr);h.fc=ints(cx.f2c.idx);h.fs=ints(cx.f2c.sgn);
 h.ep=ints(cx.e2f.ptr);h.ef=ints(cx.e2f.idx);h.es=ints(cx.e2f.sgn);
 h.qp=ints(cx.f2e.ptr);h.qe=ints(cx.f2e.idx);h.qs=ints(cx.f2e.sgn);
 h.ecp=ints(g.ec_ptr);h.ecc=ints(g.ec_cell);h.ecw=g.ec_weight;h.efw=g.ef_weight;
 h.cc=vs(g.cell_center);h.fcen=vs(g.face_center);h.fa=vs(g.face_area);h.vol=g.cell_volume;h.area=g.face_area_mag;
 h.ev=vs(g.edge_vec);h.em=vs(g.edge_mid);h.len=g.edge_len;h.star2=g.star2;
 h.ea.resize(c.ne);h.eb.resize(c.ne);
 for(int e=0;e<c.ne;e++)cx.edge_nodes(e,h.ea[e],h.eb[e]);
 h.recon.resize(h.cf.size());h.gp.assign(1,0);h.sp.assign(1,0);h.si.resize(9*c.nc);h.sv.resize(c.nc);
 for(int i=0;i<c.nc;i++){
  double M[3][3]{},I[9];
  for(int k=h.cp[i];k<h.cp[i+1];k++){int f=h.cf[k];outer(M,(1/h.area[f])*h.fa[f],h.area[f]);}
  inverse(M,I,1e-12);
  for(int k=h.cp[i];k<h.cp[i+1];k++){int f=h.cf[k];h.recon[k]=mv(I,(1/h.area[f])*h.fa[f]);}
  std::fill(&M[0][0],&M[0][0]+9,0.);
  for(int k=h.cp[i];k<h.cp[i+1];k++){
   int f=h.cf[k],a=h.fp[f];if(h.fp[f+1]-a!=2)continue;
   int nb=h.fc[a]==i?h.fc[a+1]:h.fc[a];V d=h.cc[nb]-h.cc[i];double d2=dot(d,d);
   if(d2<=0)continue;h.gn.push_back(nb);h.gcoef.push_back((1/d2)*d);outer(M,d,1/d2);
  }
  h.gp.push_back(h.gn.size());inverse(M,I,1e-12);
  for(int k=h.gp[i];k<h.gp[i+1];k++)h.gcoef[k]=mv(I,h.gcoef[k]);
  std::fill(&M[0][0],&M[0][0]+9,0.);
  if(!h.mat[i])for(int k=h.cp[i];k<h.cp[i+1];k++){
   int f=h.cf[k],a=h.fp[f],nb;V d;
   if(h.kind[f]==4)continue;
   if(h.fp[f+1]-a==2&&h.kind[f]==0){nb=h.fc[a]==i?h.fc[a+1]:h.fc[a];d=h.cc[nb]-h.cc[i];}
   else{V n=(h.cs[k]/h.area[f])*h.fa[f];d=(2*dot(h.fcen[f]-h.cc[i],n))*n;nb=-f-1;}
   double w=1/dot(d,d);h.sn.push_back(nb);h.sd.push_back(d);h.sw.push_back(w);outer(M,d,w);
  }
  h.sp.push_back(h.sn.size());h.sv[i]=inverse(M,&h.si[9*i],1e-9)&&!h.mat[i];
 }
 std::vector<std::vector<int>> nodes(c.nn);std::vector<Id> ns;
 for(int i=0;i<c.nc;i++)if(!h.mat[i]){cx.cell_nodes(i,ns);for(Id n:ns)nodes[n].push_back(i);}
 h.np.assign(1,0);for(auto&list:nodes){h.nc.insert(h.nc.end(),list.begin(),list.end());h.np.push_back(h.nc.size());}
 h.bg.assign(c.nc,V());h.pbg.assign(c.nf,0.);h.phi.assign(c.nf,0.);h.einf.assign(c.ne,0.);h.dir.assign(c.ne,0);
}
// Reference-CPU state exchange with the Python driver: species-major U, then the face flux.
inline const uint64_t STATE_MAGIC=0x315441545344484DULL;   // "MHDSTAT1"
inline void write_state(const std::string&path,const std::vector<const std::vector<double>*>&U,const std::vector<double>&phi,int64_t step,double time){
 std::ofstream f(path,std::ios::binary);int64_t ns=U.size(),nc=U[0]->size()/5,nf=phi.size();
 f.write((const char*)&STATE_MAGIC,8);for(const int64_t*p:{&ns,&nc,&nf,&step})f.write((const char*)p,8);f.write((const char*)&time,8);
 for(auto*u:U)f.write((const char*)u->data(),u->size()*8);
 f.write((const char*)phi.data(),phi.size()*8);
 if(!f)throw std::runtime_error("State write failed");
}
struct State {std::vector<std::vector<double>> U;std::vector<double> phi;int64_t step=0;double time=0;};
inline State read_state(const std::string&path,int64_t ns,int64_t nc,int64_t nf){
 std::ifstream f(path,std::ios::binary);uint64_t magic=0;int64_t a=0,b=0,c=0;State s;
 f.read((char*)&magic,8);f.read((char*)&a,8);f.read((char*)&b,8);f.read((char*)&c,8);f.read((char*)&s.step,8);f.read((char*)&s.time,8);
 if(!f||magic!=STATE_MAGIC||a!=ns||b!=nc||c!=nf||!std::isfinite(s.time))throw std::runtime_error("Invalid state file or mesh size mismatch");
 s.U.assign(ns,std::vector<double>(5*nc));for(auto&u:s.U)f.read((char*)u.data(),u.size()*8);
 s.phi.resize(nf);f.read((char*)s.phi.data(),nf*8);
 if(!f)throw std::runtime_error("Truncated state");
 return s;
}
// rank-local numbering -> global ids (the order of the native fields files)
inline std::vector<double> by_gid(const CellComplex&cx,const std::vector<double>&v,Dim dim,int ncomp){
 std::vector<double>out(v.size());
 for(Id i=0;i<cx.count(dim);i++)for(int k=0;k<ncomp;k++)out.at(cx.ent[di(dim)].gid[i]*ncomp+k)=v[ncomp*i+k];
 return out;
}
}
