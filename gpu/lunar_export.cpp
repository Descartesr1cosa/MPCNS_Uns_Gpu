// CPU-only mesh/config adapter and reference runner of the Lunar model.
#include "lunar_model.h"
#include "export_common.h"
#include "driver/LunarSolver.h"
#include "uns/geometry/Reconstruct.h"
using namespace uns;
using adapter::v;

int main(int argc,char**argv){
 MPI_Init(&argc,&argv);int rc=0;
 try{
 Params p;if(!p.load_args(std::vector<std::string>(argv+1,argv+argc),false))throw std::runtime_error("Supply physics/numerics settings");
 auto lm=adapter::read_single_rank_mesh(p.get_string("geometry_dir","geometry"));
 const auto&cx=lm.mesh.cx;auto prm=lunar::LunarParams::from_params(p);
 const auto&cfg=prm.cfg;
 if(cfg.ind_rtol<=0||cfg.ind_max_it<=0||cfg.ind_restart<2)throw std::runtime_error("Invalid GMRES parameters");
 if(p.has("state_in")){
  const auto s=adapter::read_state(p.get_string("state_in",""),1,cx.n_cells(),cx.n_faces());
  const auto output=std::filesystem::absolute(cfg.output_dir);std::filesystem::create_directories(output);
  const std::string fields=(output/"fields_final.unsb").string();
  std::filesystem::current_path(output);   // the reference VTK writer has fixed-size filename buffers
  prm.cfg.output_dir=".";
  io::write_fields(fields,0,{{"U_H",Dim::Cell,5,adapter::by_gid(cx,s.U[0],Dim::Cell,5)},
   {"B",Dim::Face,1,adapter::by_gid(cx,s.phi,Dim::Face,1)},{"_time",Dim::Node,1,{s.time}}});
  prm.cfg.init_fields=fields;
  lunar::LunarSolver solver(MPI_COMM_WORLD,lm,prm);solver.initialize();
  solver.write_global_fields(fields);
  if(prm.cfg.write_vtk)solver.write_vtk();
  std::cout<<"Converted GPU step "<<s.step<<" at time "<<std::setprecision(17)<<s.time<<" to "<<fields<<"\n";
  MPI_Finalize();return 0;
 }
 const std::string output=p.get_string("bundle","lunar.bundle");
 lunar::LunarSolver solver(MPI_COMM_WORLD,lm,prm);solver.initialize();
 const auto&g=solver.geometry();auto bc=mhd::BoundaryInfo::build(lm,g,cfg);
 Host h;auto&c=h.cfg;const auto&sc=cfg.sc;
 adapter::export_mesh(h,lm,g,bc);
 c.second=cfg.second_order;c.lorentz=cfg.lorentz_force;c.amb=cfg.ambipolar;c.hall=cfg.hall&&sc.hall_coef>0;
 c.resistive=prm.resistive;c.absorbing=prm.absorbing;c.restart=cfg.ind_restart;c.maxit=cfg.ind_max_it;c.ilu=cfg.ind_ilu;
 c.gamma=sc.gamma;c.mref=sc.M_ref;c.mh=sc.M_H;c.nef=sc.ne_floor;c.ma=sc.inver_MA2;c.pressure=sc.pressure_coef;c.hcoef=sc.hall_coef;
 c.cfl=cfg.cfl;c.rf=cfg.rho_floor;c.pf=cfg.p_floor;c.rel=cfg.recon_rel_limit;c.cuct=cfg.ideal.cuct;c.rtol=cfg.ind_rtol;
 c.shift=cfg.ind_ilu_shift;c.time=solver.time();
 const double fs[5]={cfg.fsH.rho,cfg.u_inf.x,cfg.u_inf.y,cfg.u_inf.z,cfg.fsH.p};std::copy(fs,fs+5,c.fs);
 c.uinf=v(cfg.u_inf);
 const auto w=solver.wave().raw();
 auto state=[](const lunar::UpstreamState&s){WaveState o;o.rho=s.rho;o.p=s.p;o.B=v(s.B);return o;};
 c.wave=w.mode;c.t0=w.t0;c.dur=w.dur;c.period=w.period;c.s_ref=w.s_ref;c.speed=w.speed;c.uhat=v(w.uhat);c.s1=state(w.s1);c.s2=state(w.s2);
 c.ntable=w.tt.size();h.tt=w.tt;
 for(const auto&s:w.ts)for(double q:{s.rho,s.p,s.B.x,s.B.y,s.B.z})h.ts.push_back(q);
 h.u0=solver.U();h.phi=solver.phi();h.pbg=solver.phi_add();
 const auto bg=reconstruct_cell_vector(cx,g,h.pbg.data(),cx.n_cells());
 for(int i=0;i<c.nc;i++)h.bg[i]=v(bg[i]);
 const Vec3 einf=-1.0*cross(cfg.u_inf,cfg.B_imf);
 for(int e=0;e<c.ne;e++){h.einf[e]=dot(einf,g.edge_vec[e]);h.dir[e]=bc.edge_mode[e]==2||(bc.edge_mode[e]==1&&!prm.resistive);}
 // Hall taper, resistive operator (same definitions as Common/induction/ImplicitInduction)
 const double mid=.5*(cfg.hall_r_min+cfg.hall_r_max),width=cfg.hall_r_max-cfg.hall_r_min;
 h.taper.assign(c.nc,0.);
 for(int i=0;i<c.nc;i++)if(!h.mat[i]){const double r=norm(g.cell_center[i]);h.taper[i]=width<=0?(r>=cfg.hall_r_min?1.:0.):.5*(1+std::tanh(2*(r-mid)/width));}
 h.m.assign(c.ne,0.);h.d2.assign(c.ne,0.);h.ecorr.assign(c.ne,V());h.rcorr.assign(h.cf.size(),V());
 for(int e=0;e<c.ne;e++){
  if(prm.resistive&&solver.eta_edge()[e]>0)h.m[e]=solver.eta_edge()[e]/g.star1[e];
  h.ecorr[e]=v(g.star1[e]*g.edge_vec[e]-g.edge_dual_area[e]);
 }
 for(int f=0;f<c.nf;f++)for(int k=h.qp[f];k<h.qp[f+1];k++)h.d2[h.qe[k]]+=g.star2[f];
 for(int i=0;i<c.nc;i++)for(int k=h.cp[i];k<h.cp[i+1];k++){
  const int f=h.cf[k];const Vec3 d=g.face_center[f]-g.cell_center[i];
  h.rcorr[k]=v(static_cast<double>(h.cs[k])*d-(norm(d)/g.face_area_mag[f])*g.face_area[f]);
 }
 h.fk.assign(h.fc.size(),-1);
 for(int i=0;i<c.nc;i++)for(int k=h.cp[i];k<h.cp[i+1];k++){
  const int f=h.cf[k];for(int q=h.fp[f];q<h.fp[f+1];q++)if(h.fc[q]==i)h.fk[q]=k;
 }
 for(int k:h.fk)if(k<0)throw std::runtime_error("Inconsistent cell/face incidence");
 save_bundle(output.c_str(),h);
 std::cout<<"Exported "<<c.nc<<" cells, "<<c.nf<<" faces, "<<c.ne<<" edges to "<<output<<"\n";
 const int steps=p.get_int("cpu_steps",0);
 if(steps>0){
  const double start=MPI_Wtime();std::ofstream dts(output+".cpu.dts");dts<<std::setprecision(17);
  for(int i=0;i<steps&&solver.time()<cfg.t_end;i++)dts<<solver.step(cfg.t_end-solver.time())<<"\n";
  const double wall=MPI_Wtime()-start;
  adapter::write_state(output+".cpu.state",{&solver.U()},solver.phi(),solver.steps(),solver.time());
  const auto d=solver.diagnostics();
  std::cout<<std::setprecision(17)<<"CPU steps="<<solver.steps()<<" time="<<solver.time()<<" wall="<<wall<<" divB="<<d.div_b
           <<" gmres_per_step="<<d.gmres_it<<" floored="<<d.n_floor<<"\n";
 }
 }catch(const std::exception&e){std::cerr<<e.what()<<"\n";rc=1;}
 MPI_Finalize();return rc;
}
