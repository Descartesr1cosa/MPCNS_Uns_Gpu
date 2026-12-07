#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include "TestUtil.h"
#include "driver/EarthSolver.h"
#include "uns/generate/HexMesh.h"
#include "uns/parallel/Distributor.h"
#include "uns/partition/Partitioner.h"
#include "uns/refine/Refine.h"

using namespace uns;
using namespace earth;
namespace {
LocalMesh local_of(const Mesh& mesh,int np,int rank)
{
    const auto geometry=compute_geometry(mesh);
    auto graph=build_cell_graph(mesh,geometry,CostModel());
    PartOptions options;options.method=PartMethod::Rcb;
    Distributor distributor(mesh,partition_cells(graph,np,options),np);
    return distributor.build(rank);
}
void initialize_wave(EarthSolver& solver)
{
    constexpr double amplitude=.1,pressure=1e-4;
    const double k=2*std::acos(-1.)/6;
    solver.initialize_analytic([&](const Vec3& x){
        return Primitive{1,{0,-amplitude*std::cos(k*(x.x-10)),
                              -amplitude*std::sin(k*(x.x-10))},pressure,{}};
    },[&](const Vec3& x){
        return .5*cross(Vec3(1,0,0),x)-amplitude/k*
            Vec3(0,std::cos(k*(x.x-10)),std::sin(k*(x.x-10)));
    });
}
void advance(EarthSolver& solver)
{
    for(int step=0;step<50;++step)
    {
        solver.step(.02);
        const auto d=solver.diagnostics();
        CHECK(std::isfinite(d.p_min)&&d.p_min>1e-9);
        CHECK(std::isfinite(d.rho_min)&&d.rho_min>1e-7);
        CHECK(d.div_b<1e-12);
        CHECK(std::abs(d.mass_balance_error)<1e-12);
        CHECK(std::abs(d.energy_balance_error)<1e-12);
        CHECK(d.energy_sync_abs==0);
    }
    const auto d=solver.diagnostics();
    CHECK(std::abs(solver.time()-1)<1e-12);
    CHECK(d.step==50);CHECK(d.rejected==0);
}
void test_low_beta_interface(int rank,int np)
{
    // A smooth circularly polarized Alfven wave with beta approximately 2e-4.
    // Refining one interior parent exposes T edges and nine-face coarse cells.
    // The old four-quadrant contact formula fails at t=0.0303466796875 here;
    // the same wave on the unrefined 4^3 mesh remains positive through t=1.
    BoxSpec box;box.nx=box.ny=box.nz=4;box.lo={10,-6,2};box.hi={16,0,8};
    auto mesh=build_mesh(make_box(box));
    RefineSpec spec;spec.max_level=1;
    std::vector<int> levels(mesh.cx.n_cells(),0);levels[22]=1;
    mesh=build_refined_mesh(mesh,spec,levels).fine;
    bool hanging=false;
    for(Id c=0;c<mesh.cx.n_cells();++c)hanging=hanging||mesh.cx.c2f.count(c)>6;
    CHECK(hanging);
    auto local=local_of(mesh,np,rank);
    EarthParams p;p.dipole_eq_nT=0;p.initialization="uniform";p.bc_default="outflow";
    p.riemann="hybrid";p.hlld_min_beta=1;p.second_order=true;
    p.ct_scheme="contact";p.ct_energy_flux=true;p.ct_energy_sync=false;
    p.write_fields=p.write_csv=p.write_vtk=false;p.log_every=0;
    EarthSolver distributed(MPI_COMM_WORLD,local,p);
    initialize_wave(distributed);advance(distributed);

    // An independent one-rank evolution on each rank checks decomposition
    // invariance without hard-coding the candidate's numerical solution.
    auto serial_mesh=local_of(mesh,1,0);
    EarthSolver serial(MPI_COMM_SELF,serial_mesh,p);
    initialize_wave(serial);advance(serial);
    std::vector<double> reference_u(5*mesh.cx.n_cells()),reference_phi(mesh.cx.n_faces());
    for(Id c=0;c<serial_mesh.mesh.cx.ent[3].n_owned;++c)
        for(int q=0;q<5;++q)reference_u.at(5*serial_mesh.mesh.cx.ent[3].gid[c]+q)=serial.U()[5*c+q];
    for(Id f=0;f<serial_mesh.mesh.cx.ent[2].n_owned;++f)
        reference_phi.at(serial_mesh.mesh.cx.ent[2].gid[f])=serial.phi()[f];
    double error=0;
    for(Id c=0;c<local.mesh.cx.ent[3].n_owned;++c)
        for(int q=0;q<5;++q)error=std::max(error,std::abs(distributed.U()[5*c+q]-reference_u.at(5*local.mesh.cx.ent[3].gid[c]+q)));
    for(Id f=0;f<local.mesh.cx.ent[2].n_owned;++f)
        error=std::max(error,std::abs(distributed.phi()[f]-reference_phi.at(local.mesh.cx.ent[2].gid[f])));
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    CHECK(error<2e-12);
    const auto d=distributed.diagnostics();
    if(rank==0)std::printf("[low-beta Alfven 2:1 np=%d] t=%.17g minp=%.9g divB=%.3e mass=%.3e E1=%.3e partition_error=%.3e rejects=%ld\n",
        np,distributed.time(),d.p_min,d.div_b,d.mass_balance_error,d.energy_balance_error,error,d.rejected);
}
}
int main(int argc,char** argv)
{
    MPI_Init(&argc,&argv);int rank,np;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&np);
    try{test_low_beta_interface(rank,np);}
    catch(const std::exception& e){std::printf("rank %d nonconformal positivity exception: %s\n",rank,e.what());++g_failures;}
    int total=0;MPI_Allreduce(&g_failures,&total,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
    if(rank==0)std::printf("Earth nonconformal positivity: %s (%d failures, %d ranks)\n",total?"FAILED":"PASSED",total,np);
    MPI_Finalize();return total?1:0;
}
