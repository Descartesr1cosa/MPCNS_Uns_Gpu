// CPU-only mesh/config adapter and independent C++ reference runner.
#include "model.h"
#include <mpi.h>
#include <algorithm>
#include <array>
#include <filesystem>
#include <iostream>
#include <iomanip>
#include "driver/Solver.h"
#include "initial/Initial.h"
#include "physics/Exosphere.h"
#include "uns/io/MeshIO.h"
#include "uns/complex/Validate.h"
using namespace uns;
V v(Vec3 a){return {a.x,a.y,a.z};}
template<class A> std::vector<int> ints(const A&a){
 std::vector<int> out;out.reserve(a.size());
 for(auto x:a){if((long long)x>2147483647LL)throw std::runtime_error("32-bit topology overflow");out.push_back(int(x));}return out;
}
std::vector<V> vs(const std::vector<Vec3>&a){std::vector<V> r;for(auto x:a)r.push_back(v(x));return r;}
bool inverse(double M[3][3],double I[9],double tol){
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
void outer(double M[3][3],V a,double w){double t[3]={a.x,a.y,a.z};for(int i=0;i<3;i++)for(int j=0;j<3;j++)M[i][j]+=w*t[i]*t[j];}
V mv(const double*I,V a){return {I[0]*a.x+I[1]*a.y+I[2]*a.z,I[3]*a.x+I[4]*a.y+I[5]*a.z,I[6]*a.x+I[7]*a.y+I[8]*a.z};}
void snapshot(const std::string& path,const mercury::Solver&s){
 auto&a=s.state();std::ofstream f(path,std::ios::binary);
 uint64_t magic=0x315354415443524dULL;int64_t n=a.U[0].size()/5,nf=a.Phi.size(),step=s.steps();double t=s.time();
 f.write((char*)&magic,8);f.write((char*)&n,8);f.write((char*)&nf,8);f.write((char*)&step,8);f.write((char*)&t,8);
 for(int k=0;k<2;k++)f.write((const char*)a.U[k].data(),a.U[k].size()*8);
 f.write((const char*)a.Phi.data(),a.Phi.size()*8);
 if(!f)throw std::runtime_error("Snapshot write failed");
}

void convert_state(const LocalMesh&lm,mhd::Config cfg,const std::string&input){
 std::ifstream f(input,std::ios::binary);
 uint64_t magic=0;int64_t n=0,nf=0,step=0;double time=0;
 f.read((char*)&magic,8);f.read((char*)&n,8);f.read((char*)&nf,8);f.read((char*)&step,8);f.read((char*)&time,8);
 if(!f||magic!=0x315354415443524dULL||n!=lm.mesh.cx.n_cells()||nf!=lm.mesh.cx.n_faces()||!std::isfinite(time))
   throw std::runtime_error("Invalid state file or mesh size mismatch");
 std::vector<double>h(5*n),na(5*n),phi(nf);
 f.read((char*)h.data(),h.size()*8);f.read((char*)na.data(),na.size()*8);f.read((char*)phi.data(),phi.size()*8);
 if(!f)throw std::runtime_error("Truncated state");
 const auto&cx=lm.mesh.cx;
 auto reorder=[&](const std::vector<double>&v,Dim dim,int ncomp){
  std::vector<double>out(v.size());
  for(Id i=0;i<cx.count(dim);i++)for(int k=0;k<ncomp;k++)out.at(cx.ent[di(dim)].gid[i]*ncomp+k)=v[ncomp*i+k];
  return out;
 };
 const auto output_dir=std::filesystem::absolute(cfg.output_dir);
 std::filesystem::create_directories(output_dir);
 const std::string fields=(output_dir/"fields_final.unsb").string();
 // The reference VTK writer has fixed-size filename buffers. Keep its filenames
 // short while allowing any installation path (including long paths/spaces).
 std::filesystem::current_path(output_dir);
 cfg.output_dir=".";
 io::write_fields(fields,topology_hash(cx),{
  {"U_H",Dim::Cell,5,reorder(h,Dim::Cell,5)},{"U_Na",Dim::Cell,5,reorder(na,Dim::Cell,5)},
  {"B",Dim::Face,1,reorder(phi,Dim::Face,1)},{"_time",Dim::Node,1,{time}}});
 cfg.init_fields=fields;
 mercury::Solver solver(MPI_COMM_WORLD,lm,cfg);solver.initialize();
 solver.write_global_fields(fields);
 if(cfg.write_vtk)solver.write_vtk();
 std::cout<<"Converted GPU step "<<step<<" at time "<<std::setprecision(17)<<time<<" to "<<fields;
 if(cfg.write_vtk)std::cout<<" and "<<(output_dir/"solution.pvd").string();
 std::cout<<"\n";
}

int main(int argc,char**argv){
 MPI_Init(&argc,&argv);int rc=0;
 try{
 Params p;if(!p.load_args(std::vector<std::string>(argv+1,argv+argc),false))throw std::runtime_error("Supply physics/numerics settings");
 auto lm=io::read_local_mesh(p.get_string("geometry_dir","geometry")+"/part_00000.unsb");
 int nr=0;MPI_Comm_size(MPI_COMM_WORLD,&nr);
 if(nr!=1||lm.nranks!=1)throw std::runtime_error("GPU adapter requires a single-rank mesh (proc_num=1)");
 auto&cx=lm.mesh.cx;auto g=compute_geometry(lm.mesh);
 auto topology=validate_topology(cx);if(!topology.ok)throw std::runtime_error(topology.summary());
 auto cfg=mhd::Config::from_params(p);
 if(cfg.time_order!=1||cfg.steady||cfg.implicit_ideal||cfg.ind_ilu)
   throw std::runtime_error("Supported GPU path: time_order=1, steady=0, implicit_ideal=0, induction_ilu=0");
 if(cfg.ind_rtol<=0||cfg.ind_max_it<=0||cfg.ind_restart<2)throw std::runtime_error("Invalid GMRES parameters");
 if(p.has("state_in")){convert_state(lm,cfg,p.get_string("state_in",""));MPI_Finalize();return 0;}
 std::string output=p.get_string("bundle","mercury.bundle");
 Host h;auto&c=h.cfg;auto&s=cfg.sc;
 c.nc=cx.n_cells();c.nf=cx.n_faces();c.ne=cx.n_edges();c.nn=cx.n_nodes();
 c.second=cfg.second_order;c.chemistry=cfg.chemistry;c.lorentz=cfg.lorentz_force;c.amb=cfg.ambipolar;
 c.hall=cfg.hall&&s.hall_coef>0;c.resistive=cfg.resistive&&s.inver_Rem>0;
 c.restart=cfg.ind_restart;c.maxit=cfg.ind_max_it;c.gamma=s.gamma;c.mref=s.M_ref;c.mh=s.M_H;c.mn=s.M_Na;
 c.ma=s.inver_MA2;c.induce=s.induce_coeff;c.sch=s.state_coeff_H;c.scn=s.state_coeff_Na;c.nef=s.ne_floor;
 c.tref=s.T_ref;c.a1=s.a1_Na;c.a4=s.a4;c.a5=s.a5;c.a6=s.a6;c.pressure=s.pressure_coef;c.hcoef=s.hall_coef;
 c.cfl=cfg.cfl;c.rf=cfg.rho_floor;c.pf=cfg.p_floor;c.rdt=cfg.rho_floor_dt;c.gyro=cfg.gyro_cfl;c.rel=cfg.recon_rel_limit;
 c.cuct=cfg.ideal.cuct;c.rtol=cfg.ind_rtol;c.tn=cfg.chem.Tn0;
 auto uN=cfg.u_Na();
 double fsh[5]={cfg.fsH.rho,cfg.u_inf.x,cfg.u_inf.y,cfg.u_inf.z,cfg.fsH.p};
 double fsn[5]={cfg.fsNa.rho,uN.x,uN.y,uN.z,cfg.fsNa.p};
 std::copy(fsh,fsh+5,c.fs[0]);std::copy(fsn,fsn+5,c.fs[1]);
 auto bc=mhd::BoundaryInfo::build(lm,g,cfg);
 h.kind=ints(bc.face_kind);h.mode=ints(bc.edge_mode);h.mat=cx.cell_material;
 h.cp=ints(cx.c2f.ptr);h.cf=ints(cx.c2f.idx);h.cs=ints(cx.c2f.sgn);
 h.fp=ints(cx.f2c.ptr);h.fc=ints(cx.f2c.idx);h.fs=ints(cx.f2c.sgn);
 h.ep=ints(cx.e2f.ptr);h.ef=ints(cx.e2f.idx);h.es=ints(cx.e2f.sgn);
 h.qp=ints(cx.f2e.ptr);h.qe=ints(cx.f2e.idx);h.qs=ints(cx.f2e.sgn);
 h.ecp=ints(g.ec_ptr);h.ecc=ints(g.ec_cell);h.ecw=g.ec_weight;h.efw=g.ef_weight;
 h.cc=vs(g.cell_center);h.fcen=vs(g.face_center);h.fa=vs(g.face_area);h.vol=g.cell_volume;h.area=g.face_area_mag;
 h.ev=vs(g.edge_vec);h.em=vs(g.edge_mid);h.len=g.edge_len;h.star2=g.star2;
 h.ea.resize(c.ne);h.eb.resize(c.ne);
 for(int e=0;e<c.ne;e++)cx.edge_nodes(e,h.ea[e],h.eb[e]);
 h.recon.resize(h.cf.size());h.gp.push_back(0);h.sp.push_back(0);h.si.resize(9*c.nc);h.sv.resize(c.nc);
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
 std::vector<std::vector<int>> nodes(c.nn);
 for(int i=0;i<c.nc;i++)if(!h.mat[i]){std::vector<int> ns;cx.cell_nodes(i,ns);for(int n:ns)nodes[n].push_back(i);}
 h.np.push_back(0);for(auto&ns:nodes){h.nc.insert(h.nc.end(),ns.begin(),ns.end());h.np.push_back(h.nc.size());}
 h.m.resize(c.ne);h.d2.resize(c.ne);h.einf.resize(c.ne);
 V einf=v(-1.0*cross(cfg.u_inf,cfg.B_imf));
 for(int e=0;e<c.ne;e++){
  double r=norm(h.em[e]),shape=.5*(tanh((r-cfg.eta_r_inner)/cfg.eta_width)-tanh((r-cfg.eta_r_outer)/cfg.eta_width));
  if(c.resistive&&std::isfinite(shape)&&shape>1e-10)h.m[e]=s.inver_Rem*std::min(1.,shape)/g.star1[e];
  for(int k=h.ep[e];k<h.ep[e+1];k++)h.d2[e]+=h.star2[h.ef[k]];
  h.einf[e]=dot(einf,h.ev[e]);
 }
 h.taper.resize(c.nc);h.photo.resize(c.nc);h.vst.resize(c.nc);
 for(int i=0;i<c.nc;i++){
  double r=norm(h.cc[i]),width=cfg.hall_r_max-cfg.hall_r_min,mid=.5*(cfg.hall_r_max+cfg.hall_r_min);
  if(!h.mat[i])h.taper[i]=width<=0?(r>=cfg.hall_r_min?1.:0.):.5*(1+tanh(2*(r-mid)/width));
  h.vst[i]=mercury::in_shadow(g.cell_center[i])?cfg.chem.sk2:cfg.chem.sk1;
  if(!h.mat[i])h.photo[i]=mercury::photo_rate(g.cell_center[i],s.L_ref_m,cfg.chem);
 }
 mercury::set_initial_state(lm,g,cfg,h.uh,h.un,h.phi,&c.time);
 std::vector<double> b;mercury::set_background(lm,g,cfg,h.pbg,b);
 for(int i=0;i<c.nc;i++)h.bg.push_back({b[3*i],b[3*i+1],b[3*i+2]});
 save_bundle(output.c_str(),h);
 std::cout<<"Exported "<<c.nc<<" cells, "<<c.nf<<" faces, "<<c.ne<<" edges to "<<output<<"\n";
 int steps=p.get_int("cpu_steps",0);
 if(steps>0){
  mercury::Solver solver(MPI_COMM_WORLD,lm,cfg);solver.initialize();
  double start=MPI_Wtime();std::ofstream dts(output+".cpu.dts");dts<<std::setprecision(17);
  for(int i=0;i<steps;i++){double dt=solver.step(cfg.t_end-solver.time());dts<<dt<<"\n";if(solver.time()>=cfg.t_end)break;}
  double wall=MPI_Wtime()-start;snapshot(output+".cpu.state",solver);
  auto diag=solver.diagnostics();
  std::cout<<std::setprecision(17)<<"CPU steps="<<solver.steps()<<" time="<<solver.time()<<" wall="<<wall<<" divB="<<diag.div_b<<"\n";
 }
 }catch(const std::exception&e){std::cerr<<e.what()<<"\n";rc=1;}
 MPI_Finalize();return rc;
}
