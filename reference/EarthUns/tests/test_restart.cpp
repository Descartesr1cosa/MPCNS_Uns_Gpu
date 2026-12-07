#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include "TestUtil.h"
#include "driver/EarthSolver.h"
#include "io/Checkpoint.h"
#include "io/RefineCheckpoint.h"
#include "uns/generate/HexMesh.h"
#include "uns/parallel/Distributor.h"
#include "uns/partition/Partitioner.h"
#include "uns/geometry/Reconstruct.h"

using namespace uns;
using namespace earth;
namespace
{
LocalMesh local_of(const Mesh &mesh,int np,int rank)
{
    auto graph=build_cell_graph(mesh,compute_geometry(mesh),CostModel());
    PartOptions po;po.method=PartMethod::Rcb;
    return Distributor(mesh,partition_cells(graph,np,po),np).build(rank);
}
EarthParams parameters()
{
    EarthParams p;p.dipole_eq_nT=0;p.initialization="uniform";p.bc_default="outflow";
    p.second_order=true;p.ct_scheme="contact";p.ct_energy_flux=true;
    p.write_vtk=p.write_csv=false;p.log_every=0;return p;
}
void analytic(EarthSolver &s)
{
    s.initialize_analytic([](const Vec3 &x){return Primitive{1+.1*std::sin(x.x),{.07,-.02,.01},1,{}};},
        [](const Vec3 &x){return Vec3(0,.06*x.z*x.x,.1*x.y+.04*std::sin(2*x.x)*std::sin(x.y));});
}
double difference(const EarthSolver &a,const EarthSolver &b,const LocalMesh &lm)
{
    double error=0;
    for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c)for(int k=0;k<5;++k)error=std::max(error,std::abs(a.U()[5*c+k]-b.U()[5*c+k]));
    for(Id f=0;f<lm.mesh.cx.ent[2].n_owned;++f)error=std::max(error,std::abs(a.phi()[f]-b.phi()[f]));
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);return error;
}
void rejected(const std::function<void()> &f)
{
    bool bad=false;try{f();}catch(const std::exception &){bad=true;}CHECK(bad);
}
void write_on_root(const std::string &path,const std::vector<io::FieldRecord> &records,int rank)
{if(rank==0)io::write_fields(path,0,records);MPI_Barrier(MPI_COMM_WORLD);}

void restart(const Mesh &mesh,int rank,int np,const std::string &dir)
{
    auto lm=local_of(mesh,np,rank);auto p=parameters();
    EarthSolver uninterrupted(MPI_COMM_WORLD,lm,p);analytic(uninterrupted);
    for(int k=0;k<3;++k)uninterrupted.step(.001);
    const std::string file=dir+"/checkpoint.unsb";
    uninterrupted.write_checkpoint(file);uninterrupted.write_checkpoint(file); // atomic replacement
    p.init_fields=file;
    EarthSolver resumed(MPI_COMM_WORLD,lm,p);resumed.initialize();
    CHECK(difference(uninterrupted,resumed,lm)==0);CHECK(resumed.time()==uninterrupted.time());
    CHECK(resumed.diagnostics().step==3);
    for(int k=0;k<5;++k){uninterrupted.step(.001);resumed.step(.001);}
    CHECK(difference(uninterrupted,resumed,lm)<2e-13);
    CHECK(std::abs(resumed.diagnostics().mass_balance_error)<1e-12);
    CHECK(std::abs(resumed.diagnostics().energy_balance_error)<1e-12);
    auto wrong=p;wrong.gamma=1.4;
    rejected([&]{EarthSolver s(MPI_COMM_WORLD,lm,wrong);s.initialize();});
    Mesh shifted=mesh;for(auto &x:shifted.x)x.x+=.01;
    const auto shifted_lm=local_of(shifted,np,rank);
    rejected([&]{EarthSolver s(MPI_COMM_WORLD,shifted_lm,p);s.initialize();});
    wrong=p;if(rank==np-1)wrong.init_fields=dir+"/missing.unsb";
    rejected([&]{EarthSolver s(MPI_COMM_WORLD,lm,wrong);s.initialize();});
    rejected([&]{resumed.write_checkpoint(dir+"/missing_parent/checkpoint.unsb");});
    auto records=io::read_fields(file);
    for(auto &r:records)if(r.name=="U_Earth")r.values.pop_back();
    write_on_root(dir+"/truncated.unsb",records,rank);wrong=p;wrong.init_fields=dir+"/truncated.unsb";
    rejected([&]{EarthSolver s(MPI_COMM_WORLD,lm,wrong);s.initialize();});
    records=io::read_fields(file);
    records.erase(std::remove_if(records.begin(),records.end(),[](const auto &r){return r.name=="_earth_model";}),records.end());
    write_on_root(dir+"/legacy.unsb",records,rank);wrong=p;wrong.init_fields=dir+"/legacy.unsb";
    rejected([&]{EarthSolver s(MPI_COMM_WORLD,lm,wrong);s.initialize();});

    // A checkpoint made by one rank must load into a different decomposition.
    const std::string serial=dir+"/serial.unsb";
    if(rank==0)
    {
        const auto one=local_of(mesh,1,0);auto serialp=parameters();
        EarthSolver s(MPI_COMM_SELF,one,serialp);analytic(s);s.step(.001);s.write_checkpoint(serial);
    }
    MPI_Barrier(MPI_COMM_WORLD);wrong=parameters();wrong.init_fields=serial;
    EarthSolver repartitioned(MPI_COMM_WORLD,lm,wrong);repartitioned.initialize();
    repartitioned.write_checkpoint(dir+"/repartitioned.unsb");
    const auto before=checkpoint::index(io::read_fields(serial));
    const auto after=checkpoint::index(io::read_fields(dir+"/repartitioned.unsb"));
    CHECK(before.at("U_Earth").values==after.at("U_Earth").values);
    CHECK(before.at("B").values==after.at("B").values);

    // Absolute times and output headers after restart; max_Nstep counts this segment.
    wrong=p;wrong.output_dir=dir+"/continued";wrong.sample_interval_s=.02;wrong.max_steps=2;
    wrong.end_s=.3;wrong.log_every=1;wrong.restart_every=1;
    EarthSolver timed(MPI_COMM_WORLD,lm,wrong);timed.initialize();const double start=timed.time();timed.run();
    CHECK(timed.time()>start);CHECK(timed.diagnostics().step==5);
    const auto final=checkpoint::index(io::read_fields(wrong.output_dir+"/fields_final.unsb"));
    CHECK(final.at("_time").values[0]==timed.time());
    if(rank==0)
    {
        std::ifstream log(wrong.output_dir+"/diagnostics.csv");std::string line;std::getline(log,line);CHECK(line.rfind("step,time_s",0)==0);
        std::ifstream history(wrong.output_dir+"/steady_history.csv");std::getline(history,line);CHECK(line.rfind("time_s,interval_s",0)==0);
        std::printf("[restart np=%d] exact state/time; continuous evolution, rank changes, output schedule and invalid-file rejection passed\n",np);
    }
}

void remap(const Mesh &mesh,int rank,int np,const std::string &dir,int level,bool linear)
{
    const auto fields=checkpoint::index(io::read_fields(dir+"/checkpoint.unsb"));
    const auto cg=compute_geometry(mesh);
    RefineSpec spec;spec.max_level=level;
    std::vector<int> levels(mesh.cx.n_cells(),0);levels[13]=level;
    const auto rr=build_refined_mesh(mesh,spec,levels);const auto fg=compute_geometry(rr.fine);
    auto records=checkpoint::refine(mesh,cg,fields,rr,fg,linear);
    const auto fine=checkpoint::index(records);
    std::vector<std::array<double,5>> sums(mesh.cx.n_cells());
    for(Id c=0;c<rr.fine.cx.n_cells();++c)for(int k=0;k<5;++k)
        sums[rr.parent_cell[c]][k]+=fine.at("U_Earth").values[5*c+k]*fg.cell_volume[c];
    for(Id c=0;c<mesh.cx.n_cells();++c)for(int k=0;k<5;++k)
        CHECK(std::abs(sums[c][k]-fields.at("U_Earth").values[5*c+k]*cg.cell_volume[c])<2e-12);
    CHECK(fine.at("_time").values==fields.at("_time").values);
    CHECK(fine.at("_earth_step").values==fields.at("_earth_step").values);
    const auto path=dir+"/fine"+std::to_string(level)+(linear?"linear":"constant")+".unsb";
    write_on_root(path,records,rank);
    const auto lm=local_of(rr.fine,np,rank);auto p=parameters();p.init_fields=path;
    EarthSolver s(MPI_COMM_WORLD,lm,p);s.initialize();const auto time=s.time();
    for(int k=0;k<3;++k)s.step(.0001);
    const auto d=s.diagnostics();CHECK(s.time()>time);CHECK(d.div_b<1e-12);CHECK(d.p_min>p.p_floor);
    CHECK(std::abs(d.mass_balance_error)<1e-12);CHECK(std::abs(d.energy_balance_error)<1e-12);
    if(rank==0)std::printf("[remap L%d linear=%d np=%d] %d -> %d cells; conservative positive continuation passed\n",level,int(linear),np,mesh.cx.n_cells(),rr.fine.cx.n_cells());
}

void energy_budget(const Mesh &mesh,int rank,const std::string &dir)
{
    auto fields=checkpoint::index(io::read_fields(dir+"/checkpoint.unsb"));
    const auto cg=compute_geometry(mesh);
    RefineSpec spec;spec.max_level=2;std::vector<int> levels(mesh.cx.n_cells(),2);
    const auto rr=build_refined_mesh(mesh,spec,levels);const auto fg=compute_geometry(rr.fine);
    const auto coarse_b=reconstruct_cell_vector(mesh,cg,fields.at("B").values);
    const auto fine_b=reconstruct_cell_vector(rr.fine,fg,transfer_B(mesh,cg,fields.at("B").values,rr,fg));
    std::vector<double> mean(mesh.cx.n_cells()),maximum(mean.size());
    for(Id c=0;c<rr.fine.cx.n_cells();++c)
    {
        const auto parent=rr.parent_cell[c];const double magnetic=.5*dot(fine_b[c],fine_b[c]);
        mean[parent]+=magnetic*fg.cell_volume[c]/cg.cell_volume[parent];maximum[parent]=std::max(maximum[parent],magnetic);
    }
    int impossible=-1,can_redistribute=0;
    auto &u=fields.at("U_Earth").values;
    for(Id c=0;c<mesh.cx.n_cells();++c)
    {
        const double coarse_mag=.5*dot(coarse_b[c],coarse_b[c]);
        const double energy=std::max(coarse_mag+1e-7,mean[c]+.3*(maximum[c]-mean[c])+1e-7);
        u[5*c]=1;u[5*c+1]=u[5*c+2]=u[5*c+3]=0;u[5*c+4]=energy;
        can_redistribute+=energy<maximum[c];
        if(mean[c]>coarse_mag+1e-6)impossible=c;
    }
    CHECK(can_redistribute>0);CHECK(impossible>=0);
    const auto out=checkpoint::index(checkpoint::refine(mesh,cg,fields,rr,fg,false));
    CHECK(out.at("_earth_transfer").values[10]>0);
    if(impossible>=0)
    {
        u[5*impossible+4]=.5*(mean[impossible]+.5*dot(coarse_b[impossible],coarse_b[impossible]));
        rejected([&]{checkpoint::refine(mesh,cg,fields,rr,fg,false);});
    }
    if(rank==0)std::printf("[energy budget] conservative thermal redistribution and infeasible-budget rejection passed\n");
}
}

int main(int argc,char **argv)
{
    MPI_Init(&argc,&argv);int rank,np;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&np);
    try
    {
        const std::string dir="earth_restart_np"+std::to_string(np);
        if(rank==0)std::filesystem::create_directories(dir);
        MPI_Barrier(MPI_COMM_WORLD);
        BoxSpec box;box.nx=box.ny=box.nz=3;box.lo={-1,-1,-1};box.hi={1,1,1};
        const auto mesh=build_mesh(make_box(box));
        restart(mesh,rank,np,dir);remap(mesh,rank,np,dir,2,false);remap(mesh,rank,np,dir,3,true);energy_budget(mesh,rank,dir);
    }
    catch(const std::exception &e){std::printf("rank %d restart exception: %s\n",rank,e.what());++g_failures;}
    int total=0;MPI_Allreduce(&g_failures,&total,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
    if(rank==0)std::printf("Earth restart tests: %s (%d failures, %d ranks)\n",total?"FAILED":"PASSED",total,np);
    MPI_Finalize();return total?1:0;
}
