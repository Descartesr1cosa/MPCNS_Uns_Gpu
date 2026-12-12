// CPU-only mesh/config adapter and reference runner of the Mars model.
#include "mars_model.h"
#include "export_common.h"
#include "driver/MarsSolver.h"
#include "uns/geometry/Reconstruct.h"
using namespace uns;
using adapter::v;
constexpr int NS=mars::NS;

int main(int argc,char**argv){
 MPI_Init(&argc,&argv);int rc=0;
 try{
 Params p;if(!p.load_args(std::vector<std::string>(argv+1,argv+argc),false))throw std::runtime_error("Supply physics/numerics settings");
 auto lm=adapter::read_single_rank_mesh(p.get_string("geometry_dir","geometry"));
 const auto&cx=lm.mesh.cx;auto prm=mars::MarsParams::from_params(p);
 auto&cfg=prm.cfg;
 if(cfg.ind_rtol<=0||cfg.ind_max_it<=0||cfg.ind_restart<2)throw std::runtime_error("Invalid GMRES parameters");
 auto name=[](int s){return std::string("U_")+MARS::SpeciesNames[s].data();};
 if(p.has("state_in")){
  const auto s=adapter::read_state(p.get_string("state_in",""),NS,cx.n_cells(),cx.n_faces());
  const auto output=std::filesystem::absolute(cfg.output_dir);std::filesystem::create_directories(output);
  const std::string fields=(output/"fields_final.unsb").string();
  if(prm.crustal)prm.dipole_file=std::filesystem::absolute(prm.dipole_file).string();
  std::filesystem::current_path(output);   // the reference VTK writer has fixed-size filename buffers
  cfg.output_dir=".";
  std::vector<io::FieldRecord> records;
  for(int k=0;k<NS;k++)records.push_back({name(k),Dim::Cell,5,adapter::by_gid(cx,s.U[k],Dim::Cell,5)});
  records.push_back({"B",Dim::Face,1,adapter::by_gid(cx,s.phi,Dim::Face,1)});records.push_back({"_time",Dim::Node,1,{s.time}});
  io::write_fields(fields,0,records);
  cfg.init_fields=fields;
  mars::MarsSolver solver(MPI_COMM_WORLD,lm,prm);solver.initialize();
  solver.write_global_fields(fields);
  if(cfg.write_vtk)solver.write_vtk();
  std::cout<<"Converted GPU step "<<s.step<<" at time "<<std::setprecision(17)<<s.time<<" to "<<fields<<"\n";
  MPI_Finalize();return 0;
 }
 const std::string output=p.get_string("bundle","mars.bundle");
 mars::MarsSolver solver(MPI_COMM_WORLD,lm,prm);solver.initialize();
 const auto g=compute_geometry(lm.mesh);auto bc=mhd::BoundaryInfo::build(lm,g,cfg);
 Host h;auto&c=h.cfg;const auto&sc=cfg.sc;
 adapter::export_mesh(h,lm,g,bc);
 c.second=cfg.second_order;c.amb=cfg.ambipolar;c.hall=cfg.hall&&sc.hall_coef>0;c.restart=cfg.ind_restart;c.maxit=cfg.ind_max_it;
 c.gamma=sc.gamma;c.hcoef=sc.hall_coef;c.pressure=prm.pressure_scale;c.mag=prm.mag_scale;c.nef=prm.ne_floor;
 c.rf=prm.rho_floor;c.pf=prm.p_floor;c.cfl=cfg.cfl;c.rel=cfg.recon_rel_limit;c.cuct=cfg.ideal.cuct;c.rtol=cfg.ind_rtol;c.time=solver.time();
 c.rho_ref=prm.rho_ref;c.n_ref=prm.n;c.kB=prm.kB;c.p_ref=prm.p_ref;c.time_ref=prm.time_ref;c.q=prm.q;c.B=prm.B;c.L=prm.L;c.U=prm.U;
 c.a5=3.0e6*prm.L*prm.kB/(prm.rho_ref*prm.U*prm.U*prm.U);
 c.energy_scale=1.0e6*prm.L*prm.kB/(prm.rho_ref*prm.U*prm.U*prm.U*(sc.gamma-1.0));
 for(int s=0;s<NS;s++){
  c.mass[s]=MARS::ParticleMass[s];
  const double sw[5]={prm.sw_rho,prm.sw_u.x,prm.sw_u.y,prm.sw_u.z,prm.sw_p},other[5]={prm.rho_floor,0,0,0,std::max(prm.p_floor,prm.sw_p*1e-6)};
  std::copy(s==MARS::H?sw:other,(s==MARS::H?sw:other)+5,c.fs[s]);
 }
 for(int s=0;s<NS;s++)h.u0.insert(h.u0.end(),solver.U(s).begin(),solver.U(s).end());
 h.phi=solver.phi();h.pbg=solver.phi_add();
 const auto bg=reconstruct_cell_vector(cx,g,h.pbg.data(),cx.n_cells());
 for(int i=0;i<c.nc;i++)h.bg[i]=v(bg[i]);
 h.neutral=solver.neutral_density();h.photo=solver.photo_rates();
 h.wallid.assign(c.nf,-1);int nwall=0;
 for(int f=0;f<c.nf;f++)if(h.kind[f]==1){
  h.wallid[f]=nwall++;
  for(int s=0;s<NS;s++){const auto q=solver.wall_state(f,s);for(double x:{q.rho,q.u,q.v,q.w,q.p})h.wall.push_back(x);}
 }
 const Vec3 einf=-1.0*cross(cfg.u_inf,cfg.B_imf);
 for(int e=0;e<c.ne;e++){h.einf[e]=dot(einf,g.edge_vec[e]);h.dir[e]=bc.edge_mode[e]!=0;}
 save_bundle(output.c_str(),h);
 std::cout<<"Exported "<<c.nc<<" cells, "<<c.nf<<" faces, "<<c.ne<<" edges to "<<output<<"\n";
 const int steps=p.get_int("cpu_steps",0);
 if(steps>0){
  const double start=MPI_Wtime();std::ofstream dts(output+".cpu.dts");dts<<std::setprecision(17);
  for(int i=0;i<steps&&solver.time()<cfg.t_end;i++)dts<<solver.step(cfg.t_end-solver.time())<<"\n";
  const double wall=MPI_Wtime()-start;
  std::vector<const std::vector<double>*> U;for(int s=0;s<NS;s++)U.push_back(&solver.U(s));
  adapter::write_state(output+".cpu.state",U,solver.phi(),solver.steps(),solver.time());
  const auto d=solver.diagnostics();
  std::cout<<std::setprecision(17)<<"CPU steps="<<solver.steps()<<" time="<<solver.time()<<" wall="<<wall<<" divB="<<d.div_b<<"\n";
 }
 }catch(const std::exception&e){std::cerr<<e.what()<<"\n";rc=1;}
 MPI_Finalize();return rc;
}
