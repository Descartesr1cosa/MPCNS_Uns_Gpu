#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include "TestUtil.h"
#include "driver/EarthSolver.h"
#include "physics/Riemann.h"
#include "uns/generate/HexMesh.h"
#include "uns/parallel/Distributor.h"
#include "uns/partition/Partitioner.h"
#include "uns/refine/Refine.h"
#include "uns/geometry/Reconstruct.h"

using namespace uns;
using namespace earth;
namespace
{
LocalMesh local_of(const Mesh &m, int np, int rank)
{
    const auto g=compute_geometry(m);
    auto graph=build_cell_graph(m,g,CostModel());
    PartOptions po; po.method=PartMethod::Rcb;
    Distributor d(m,partition_cells(graph,np,po),np);
    return d.build(rank);
}
EarthParams base()
{
    EarthParams p;
    p.dipole_eq_nT=0; p.initialization="uniform"; p.bc_default="outflow";
    p.write_vtk=p.write_csv=false; p.log_every=0;
    return p;
}
void test_flux(int rank)
{
    const Primitive w{1.3,{0.4,-0.2,0.1},0.7,{0.3,0.5,-0.2}};
    const Vec3 n{0.6,0,0.8},B0{1.1,0.2,-0.4}; const double gamma=5.0/3;
    const auto split=physical_flux(w,B0,n,gamma);
    Primitive total=w; total.b+=B0;
    const auto full=physical_flux(total,{},n,gamma);
    const Vec3 stress=0.5*dot(B0,B0)*n-dot(B0,n)*B0;
    CHECK(std::abs(split.fluid[0]-full.fluid[0])<1e-14);
    CHECK(norm(Vec3(full.fluid[1]-split.fluid[1],full.fluid[2]-split.fluid[2],full.fluid[3]-split.fluid[3])-stress)<1e-14);
    CHECK(std::abs(full.fluid[4]-split.fluid[4]-dot(B0,full.induction))<1e-14);
    const auto ri=rusanov(w,w,B0,n,dot(w.b,n),gamma);
    for(int i=0;i<5;++i) CHECK(std::abs(ri.fluid[i]-split.fluid[i])<1e-14);
    CHECK(norm(ri.induction-split.induction)<1e-14);
    Primitive hydro=w; hydro.b={};
    const auto f=physical_flux(hydro,{},Vec3(1,0,0),gamma);
    CHECK(std::abs(f.fluid[1]-(hydro.rho*hydro.u.x*hydro.u.x+hydro.p))<1e-14);
    CHECK(std::abs(f.fluid[4]-(conservative(hydro,gamma)[4]+hydro.p)*hydro.u.x)<1e-14);
    Primitive wave{1,{},1,{1,0,0}};
    CHECK(std::abs(fast_speed(wave,{},Vec3(1,0,0),gamma)-std::sqrt(gamma))<1e-14);
    CHECK(std::abs(fast_speed(wave,{},Vec3(0,1,0),gamma)-std::sqrt(gamma+1))<1e-14);
    bool rejected=false;
    try {auto p=base();p.cfl=0.9;p.validate();} catch(const std::exception&){rejected=true;}
    CHECK(rejected);
    if(rank==0) std::printf("[flux] split/full MHD identity, Euler limit, fast waves, invalid input checked\n");
}
void test_uniform(int rank,int np,bool warped=false,bool refined=false,double uct=0,bool advanced=false)
{
    BoxSpec box; box.nx=box.ny=box.nz=3; box.lo={-1,-1,-1}; box.hi={1,1,1};
    auto hex=make_box(box);
    if(warped)
        for(auto &x:hex.x)
        {
            const Vec3 old=x;
            x.x+=0.11*std::sin(2*old.y)*std::sin(1.7*old.z);
            x.y+=0.09*std::sin(1.9*old.x)*std::sin(1.3*old.z);
            x.z+=0.07*std::sin(1.4*old.x)*std::sin(1.6*old.y);
        }
    auto mesh=build_mesh(hex);
    if(refined)
    {
        std::vector<int> levels(mesh.cx.n_cells(),0);levels[13]=1;
        RefineSpec spec;spec.max_level=1;
        mesh=build_refined_mesh(mesh,spec,levels).fine;
    }
    const auto lm=local_of(mesh,np,rank);
    auto p=base();p.uct=uct;p.sw_B_nT={3,-4,5};p.sw_u_kms={-400,70,20};p.bc_default="inflow";
    if(advanced){p.riemann="hlld";p.ct_scheme="contact";p.ct_energy_flux=true;p.second_order=true;}
    EarthSolver s(MPI_COMM_WORLD,lm,p);s.initialize();
    const auto q=s.U(),phi=s.phi();
    for(int i=0;i<8;++i) s.step(1.0);
    double err=0;
    for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c)
        for(int j=0;j<5;++j) err=std::max(err,std::abs(s.U()[5*c+j]-q[5*c+j]));
    for(Id f=0;f<lm.mesh.cx.ent[2].n_owned;++f) err=std::max(err,std::abs(s.phi()[f]-phi[f]));
    MPI_Allreduce(MPI_IN_PLACE,&err,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    const auto d=s.diagnostics();
    CHECK(err<1e-12);CHECK(d.div_b<1e-12);CHECK(d.rejected==0);
    CHECK(std::abs(d.mass_balance_error)<1e-12);CHECK(std::abs(d.energy_balance_error)<1e-12);
    if(rank==0) std::printf("[uniform warped=%d refined=%d uct=%.1f np=%d] max state/flux change %.3e, divB %.3e\n",int(warped),int(refined),uct,np,err,d.div_b);
}
void test_dipole(int rank,int np)
{
    CubedSphereSpec mesh;mesh.ncube=4;mesh.nr=4;mesh.r_in=3;mesh.r_out=12;mesh.r_stretch=1.3;
    const auto lm=local_of(build_mesh(make_cubed_sphere_shell(mesh)),np,rank);
    auto p=base();p.uct=0.5;p.dipole_eq_nT=30000;p.dipole_tilt_deg=23;p.sw_B_nT={};p.sw_u_kms={};
    EarthSolver s(MPI_COMM_WORLD,lm,p);s.initialize();const auto u=s.U();
    for(int i=0;i<8;++i) s.step(1);
    double err=0;
    for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c)
        for(int j=0;j<5;++j) err=std::max(err,std::abs(u[5*c+j]-s.U()[5*c+j]));
    MPI_Allreduce(MPI_IN_PLACE,&err,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    auto d=s.diagnostics();
    CHECK(err<1e-12);CHECK(d.div_b<2e-13);CHECK(d.rejected==0);
    if(rank==0)std::printf("[tilted dipole equilibrium np=%d] max drift %.3e, total divB %.3e\n",np,err,d.div_b);

    p.sw_u_kms={-400,0,0};p.sw_B_nT={0,0,-5};p.initialization="magnetosphere";
    EarthSolver flow(MPI_COMM_WORLD,lm,p);flow.initialize();const auto phi=flow.phi();
    for(int i=0;i<10;++i)flow.step(0.01);
    err=0;
    for(Id f=0;f<lm.mesh.cx.ent[2].n_owned;++f)
        if(lm.mesh.cx.face_tag[f]==1)err=std::max(err,std::abs(flow.phi()[f]-phi[f]));
    MPI_Allreduce(MPI_IN_PLACE,&err,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    d=flow.diagnostics();
    CHECK(err<1e-14);CHECK(d.div_b<2e-13);CHECK(d.rho_min>0&&d.p_min>0);
    CHECK(std::abs(d.mass_balance_error)<2e-12);CHECK(std::abs(d.energy_balance_error)<2e-12);
    if(rank==0)std::printf("[Earth startup np=%d] anchored inner flux %.3e, divB %.3e, balance %.3e %.3e\n",np,err,d.div_b,d.mass_balance_error,d.energy_balance_error);
}
double alfven(int nx,int rank,int np,double uct=0,bool muscl=false)
{
    BoxSpec box;box.nx=nx;box.ny=box.nz=2;box.lo={0,0,0};box.hi={1,0.1,0.1};
    const auto lm=local_of(build_mesh(make_box(box)),np,rank);
    auto p=base();p.uct=uct;p.second_order=muscl;if(muscl){p.ct_scheme="contact";p.ct_energy_flux=true;}
    EarthSolver s(MPI_COMM_WORLD,lm,p);
    const double k=2*3.14159265358979323846,amp=1e-4,T=0.05;
    s.initialize_analytic([&](const Vec3 &x){return Primitive{1,{0,-amp*std::sin(k*x.x),0},1,{}};},
                          [&](const Vec3 &x){return Vec3(0,0,x.y+amp/k*std::cos(k*x.x));});
    int count=0;
    while(s.time()<T*(1-1e-12)&&++count<1000)s.step(T-s.time());
    CHECK(count<1000);s.prepare();
    double sum[2]={0,0};
    for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c)
    {
        const double x=s.geometry().cell_center[c].x;
        if(x<0.2||x>0.8)continue;
        const double exact=amp*std::sin(k*(x-T));
        sum[0]+=std::abs(s.states()[c].b.y-exact)*s.geometry().cell_volume[c];
        sum[1]+=s.geometry().cell_volume[c];
    }
    MPI_Allreduce(MPI_IN_PLACE,sum,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    const auto d=s.diagnostics();CHECK(d.div_b<1e-12);CHECK(d.rejected==0);
    CHECK(std::abs(d.energy_balance_error)<1e-12);
    const double error=sum[0]/sum[1]/amp;
    if(rank==0)std::printf("[Alfven nx=%d uct=%.1f np=%d] relative L1 %.6e, %d steps, divB %.3e\n",nx,uct,np,error,count,d.div_b);
    return error;
}
void test_brio_wu(int rank,int np,bool sync=false,double uct=0,bool advanced=false,bool muscl=false)
{
    BoxSpec box;box.nx=64;box.ny=box.nz=2;box.lo={0,0,0};box.hi={1,0.1,0.1};
    const auto lm=local_of(build_mesh(make_box(box)),np,rank);
    auto p=base();p.gamma=2;p.ct_energy_sync=sync;p.uct=uct;
    if(advanced){p.riemann="hlld";p.ct_scheme="contact";p.ct_energy_flux=true;}
    if(muscl){p.second_order=true;p.ct_scheme="contact";p.ct_energy_flux=true;}
    EarthSolver s(MPI_COMM_WORLD,lm,p);
    s.initialize_analytic([](const Vec3 &x){return Primitive{x.x<0.5?1.0:0.125,{},x.x<0.5?1.0:0.1,{}};},
                          [](const Vec3 &x){return Vec3(0,0,0.75*x.y+(x.x<0.5?-x.x:x.x-1));});
    const double initial_energy=s.diagnostics().energy;
    const double T=0.03;int count=0;
    while(s.time()<T*(1-1e-12)&&++count<1000)s.step(T-s.time());
    const auto d=s.diagnostics();CHECK(count<1000);CHECK(d.div_b<1e-12);CHECK(d.rho_min>0.1);CHECK(d.p_min>0.08);
    CHECK(std::abs(d.mass_balance_error)<2e-12);CHECK(std::abs(d.energy_budget_error)<2e-12);
    CHECK(std::abs(d.energy_balance_error-d.energy_sync/std::max(1.0,std::abs(initial_energy)))<2e-12);
    if (!sync) CHECK(std::abs(d.energy_balance_error)<2e-12);
    else
    {
        CHECK(d.energy_sync_abs+1e-14>=std::abs(d.energy_sync));
        if (uct==0.5||advanced||muscl) CHECK(d.energy_sync_abs<1e-12); // planar 1-D CT/FV consistency
        else CHECK(d.energy_sync_abs>1e-8); // this diagnostic must detect arithmetic CT's mismatch
    }
    double transverse=0;
    for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c)transverse=std::max(transverse,std::abs(s.states()[c].u.y));
    MPI_Allreduce(MPI_IN_PLACE,&transverse,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    CHECK(transverse>0.1); // magnetic tension must actually generate a transverse wave
    if(rank==0)std::printf("[Brio-Wu short np=%d sync=%d uct=%.1f riemann=%s MUSCL=%d] %d steps, rho_min %.6g p_min %.6g max|vy| %.6g divB %.3e budget %.3e sync_abs %.3e\n",np,int(sync),uct,p.riemann.c_str(),int(muscl),count,d.rho_min,d.p_min,transverse,d.div_b,d.energy_budget_error,d.energy_sync_abs);
}
void test_screened_inflow(int rank,int np)
{
    CubedSphereSpec mesh;mesh.ncube=3;mesh.nr=6;mesh.r_in=3.5;mesh.r_out=20;
    const auto lm=local_of(build_mesh(make_cubed_sphere_shell(mesh)),np,rank);
    auto p=base();p.uct=0.5;p.solar_wind_boundary=true;p.dipole_eq_nT=30000;
    p.bc_default="farfield";p.initialization="magnetosphere";p.inner_n_cc=350;
    EarthSolver s(MPI_COMM_WORLD,lm,p);s.initialize();
    const auto &cx=lm.mesh.cx;const auto &geo=s.geometry();
    double error=0;
    for(Id f=0;f<cx.ent[2].n_owned;++f)
        if(cx.f2c.count(f)==1&&cx.face_tag[f]!=0&&lm.mesh.tag_names.at(cx.face_tag[f])!="inner")
            error=std::max(error,std::abs(s.phi()[f]+s.background_flux()[f]-dot(p.solar_wind().b,geo.face_area[f])));
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    CHECK(error<2e-13);CHECK(s.diagnostics().div_b<2e-13);
    const auto initial=s.phi();
    for(int i=0;i<8;++i)s.step(0.001);
    error=0;
    for(Id f=0;f<cx.ent[2].n_owned;++f)
        if(cx.f2c.count(f)==1&&cx.face_tag[f]!=0)
        {
            const bool inner=lm.mesh.tag_names.at(cx.face_tag[f])=="inner";
            const double sign=cx.f2c.sgn[cx.f2c.begin(f)];
            if(inner||sign*dot(p.sw_u_kms,geo.face_area[f])<0)
                error=std::max(error,std::abs(s.phi()[f]-initial[f]));
        }
    MPI_Allreduce(MPI_IN_PLACE,&error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
    CHECK(error<2e-13);const auto d=s.diagnostics();CHECK(d.div_b<2e-13);
    CHECK(std::abs(d.energy_balance_error)<2e-12);CHECK(d.energy_sync_abs==0);
    bool rejected=false;
    try {p.screen_radius=19;p.screen_width=4;EarthSolver invalid(MPI_COMM_WORLD,lm,p);}
    catch(const std::exception&){rejected=true;}
    CHECK(rejected);
    if(rank==0)std::printf("[screened total-IMF inflow np=%d] fixed boundary flux %.3e, invalid taper rejected\n",np,error);
}
void test_hlld_flux(int rank)
{
    const double gamma=5.0/3;const Vec3 n{0.6,0,0.8},bg{2,-1,3};
    Primitive l{1,{},0.02,{0.3,-0.5,0.2}},r=l;r.rho=70;
    bool fallback=false;const auto f=hlld(l,r,bg,n,dot(l.b,n),gamma,&fallback),exact=physical_flux(l,bg,n,gamma);
    CHECK(!fallback);for(int k=0;k<5;++k)CHECK(std::abs(f.fluid[k]-exact.fluid[k])<1e-12);
    CHECK(norm(f.induction)<1e-12);CHECK(std::abs(rusanov(l,r,bg,n,dot(l.b,n),gamma).fluid[0])>1);
    // Identical-state consistency with a nonzero background and moving fluid.
    l.u={.2,-.3,.7};const auto eq=hlld(l,l,bg,n,dot(l.b,n),gamma),ph=physical_flux(l,bg,n,gamma);
    for(int k=0;k<5;++k)CHECK(std::abs(eq.fluid[k]-ph.fluid[k])<1e-12);
    CHECK(norm(eq.induction-ph.induction)<1e-12);
    // Strong rarefaction must safely fall back instead of using negative stars.
    l={1,{-10,0,0},.001,{0,1,0}};r=l;r.u.x=10;
    const auto rare=hlld(l,r,{},Vec3(1,0,0),0,gamma,&fallback);
    CHECK(fallback);for(auto v:rare.fluid)CHECK(std::isfinite(v));
    l={1,{},1,{0,.1,0}};r=l;r.rho=10;bool use=false;
    auto mix=hybrid_flux(l,r,{},Vec3(1,0,0),0,gamma,.1,false,&use);
    CHECK(use);CHECK(std::abs(mix.fluid[0])<1e-12);
    l.p=r.p=1e-5;
    mix=hybrid_flux(l,r,{},Vec3(1,0,0),0,gamma,.1,false,&use);
    const auto llf=rusanov(l,r,{},Vec3(1,0,0),0,gamma);
    CHECK(!use);for(int k=0;k<5;++k)CHECK(std::abs(mix.fluid[k]-llf.fluid[k])<1e-12);
    l.p=r.p=1;
    hybrid_flux(l,r,{},Vec3(1,0,0),0,gamma,.1,true,&use);CHECK(!use);
    if(rank==0)std::printf("[HLLD] stationary contact, oblique-frame consistency and expansion fallback checked\n");
}
double contact_error(int rank,int np,bool advanced,bool muscl=false)
{
    BoxSpec box;box.nx=32;box.ny=box.nz=2;box.lo={0,0,0};box.hi={1,.1,.1};
    const auto lm=local_of(build_mesh(make_box(box)),np,rank);
    auto p=base();p.uct=.5;if(advanced){p.riemann="hlld";p.ct_scheme="contact";}
    if(muscl){p.second_order=true;p.ct_scheme="contact";p.ct_energy_flux=true;}
    EarthSolver s(MPI_COMM_WORLD,lm,p);
    s.initialize_analytic([](const Vec3& x){return Primitive{x.x<.4?10.:1.,{.5,0,0},.05,{}};},
                          [](const Vec3& x){return Vec3(0,0,x.y-.5*x.x);});
    int count=0;while(s.time()<.1*(1-1e-12)&&count++<1000)s.step(.1-s.time());CHECK(count<1000);
    double sums[2]={};
    for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c){const double x=s.geometry().cell_center[c].x,V=s.geometry().cell_volume[c];
        // Finite-volume reference, including the cut cell at the moving front.
        const double f=std::clamp((.45-(x-.5/32))*32,0.,1.);
        sums[0]+=V*std::abs(s.states()[c].rho-(1+9*f));sums[1]+=V;}
    MPI_Allreduce(MPI_IN_PLACE,sums,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
    const auto d=s.diagnostics();CHECK(d.p_min>0.049);CHECK(d.div_b<1e-12);CHECK(std::abs(d.energy_balance_error)<1e-12);
    if(rank==0)std::printf("[advected contact %s MUSCL=%d] L1 %.6e\n",advanced?"HLLD/contactCT":"LLF",int(muscl),sums[0]/sums[1]);
    return sums[0]/sums[1];
}
void test_global_startup(int rank,int np,int panel,double seconds,bool hybrid=false)
{
    CubedSphereSpec mesh;mesh.ncube=panel;mesh.nr=4*panel;mesh.r_in=3.5;mesh.r_stretch=std::pow(std::pow(1.12,13),1./(mesh.nr-1));
    mesh.ellipsoid=true;mesh.ell_lo={-40,-25,-25};mesh.ell_hi={20,25,25};
    const auto lm=local_of(build_mesh(make_cubed_sphere_shell(mesh)),np,rank);
    auto p=base();p.dipole_eq_nT=30000;p.sw_B_nT={0,-2.5,5};p.initialization="magnetosphere";
    p.inner_n_cc=350;p.inner_p_nPa=.0048;p.solar_wind_boundary=true;p.bc_default="farfield";
    p.second_order=true;p.ct_scheme="contact";p.ct_energy_flux=true;
    if(hybrid)p.riemann="hybrid";
    EarthSolver s(MPI_COMM_WORLD,lm,p);s.initialize();const double end=seconds/p.time_ref();int steps=0;
    while(s.time()<end*(1-1e-12)&&steps++<2000)s.step(end-s.time());
    const auto d=s.diagnostics();CHECK(steps<2000);CHECK(std::abs(d.time_s-seconds)<1e-8);
    CHECK(d.rho_min>p.rho_floor);CHECK(d.p_min>=p.p_floor);CHECK(d.div_b<1e-11);
    CHECK(d.energy_sync_abs==0);CHECK(std::abs(d.energy_balance_error)<1e-11);CHECK(std::abs(d.mass_balance_error)<1e-11);
    if(panel==3&&!hybrid)CHECK(d.first_order_update_fraction>0); // exercise the retry path
    CHECK(d.first_order_update_fraction<.15);
    CHECK(std::abs(d.inner_region_balance)<1e-11);
    const auto uncached=reconstruct_cell_vector(lm.mesh.cx,s.geometry(),s.phi().data(),lm.mesh.cx.n_cells());
    for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c)CHECK(norm(uncached[c]-s.states()[c].b)<1e-12);
    if(rank==0)std::printf("[startup regression n%d np=%d hybrid=%d] t=%.3f, steps=%d, min_p=%.4e, divB=%.3e E1=%.3e local first-order fraction=%.5g\n",
        panel,np,int(hybrid),d.time_s,steps,d.p_min,d.div_b,d.energy_balance_error,d.first_order_update_fraction);
}
void test_initial_profile_and_inner_outflow(int rank,int np)
{
    CubedSphereSpec mesh;mesh.ncube=3;mesh.nr=8;mesh.r_in=3.5;mesh.r_out=16;
    const auto lm=local_of(build_mesh(make_cubed_sphere_shell(mesh)),np,rank);
    auto p=base();p.dipole_eq_nT=30000;p.initialization="magnetosphere";p.inner_n_cc=350;
    p.initial_density_power=6;p.initial_background_n_cc=1;p.sw_u_kms={};p.sw_B_nT={};
    EarthSolver initial(MPI_COMM_WORLD,lm,p);initial.initialize();
    for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c)
    {
        const double r=norm(initial.geometry().cell_center[c]);
        if(r<7)CHECK(std::abs(initial.states()[c].rho*5-(1+349*std::pow(3.5/r,6)))<1e-10);
    }
    p.initialization="static";p.inner_n_cc=1;
    initial.initialize_analytic([](const Vec3&){return Primitive{3,{},1,{}};},[](const Vec3&){return Vec3();});
    for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c)CHECK(std::abs(initial.states()[c].rho-3)<1e-13);
    CHECK(std::abs(initial.diagnostics().inner_region_balance)<1e-13);
    EarthSolver low(MPI_COMM_WORLD,lm,p);low.initialize();
    for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c)CHECK(std::abs(low.states()[c].rho-.2)<1e-13);
    p.inner_bc="field_outflow";p.ct_scheme="contact";p.ct_energy_flux=true;
    EarthSolver out(MPI_COMM_WORLD,lm,p);
    out.initialize_analytic([](const Vec3 &x){return Primitive{10,-.01/norm(x)*x,.1,{}};},[](const Vec3&){return Vec3();});
    const auto flux=out.phi();for(int k=0;k<8;++k)out.step(.001);
    const auto d=out.diagnostics();CHECK(d.inner_mass_exchange<0);CHECK(d.inner_energy_exchange<0);
    CHECK(std::abs(d.mass_balance_error)<1e-12);CHECK(std::abs(d.energy_balance_error)<1e-12);CHECK(d.div_b<1e-12);
    for(Id f=0;f<lm.mesh.cx.ent[2].n_owned;++f)
        if(lm.mesh.cx.face_tag[f]==1)CHECK(std::abs(out.phi()[f]-flux[f])<1e-13);
    if(rank==0)std::printf("[initial/inner np=%d] radial and static density checked; inner mass %.4e, energy %.4e; anchored flux\n",np,d.inner_mass_exchange,d.inner_energy_exchange);
}
}
int main(int argc,char **argv)
{
    MPI_Init(&argc,&argv);int rank,np;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&np);
    try
    {
        if(argc>1&&std::string(argv[1])=="--startup")
        {test_global_startup(rank,np,3,60);test_global_startup(rank,np,7,90);
         test_global_startup(rank,np,3,60,true);test_global_startup(rank,np,7,90,true);}
        else
        {
        test_flux(rank);test_uniform(rank,np);test_uniform(rank,np,true);test_uniform(rank,np,true,true);test_dipole(rank,np);
        test_initial_profile_and_inner_outflow(rank,np);
        const double coarse=alfven(16,rank,np),fine=alfven(32,rank,np);
        CHECK(fine<0.8*coarse);CHECK(fine<0.07);
        test_brio_wu(rank,np);
        test_brio_wu(rank,np,true);
        test_uniform(rank,np,false,false,0.5);test_uniform(rank,np,true,false,0.5);test_uniform(rank,np,true,true,0.5);
        const double coarse_uct=alfven(16,rank,np,0.5),fine_uct=alfven(32,rank,np,0.5);
        CHECK(fine_uct<0.8*coarse_uct);CHECK(fine_uct<0.07);
        test_brio_wu(rank,np,false,0.5);test_brio_wu(rank,np,true,0.5);
        test_screened_inflow(rank,np);
        test_hlld_flux(rank);
        test_uniform(rank,np,true,true,0,true);
        test_brio_wu(rank,np,false,0,true);test_brio_wu(rank,np,true,0,true);
        test_brio_wu(rank,np,false,0,false,true);test_brio_wu(rank,np,true,0,false,true);
        const double llf_contact=contact_error(rank,np,false),hlld_contact=contact_error(rank,np,true);
        CHECK(hlld_contact<.65*llf_contact);
        const double muscl_contact=contact_error(rank,np,false,true);CHECK(muscl_contact<.65*llf_contact);
        const double muscl16=alfven(16,rank,np,0,true),muscl32=alfven(32,rank,np,0,true);
        CHECK(muscl32<.5*muscl16);CHECK(muscl32<.5*fine_uct);
        }
    }
    catch(const std::exception &e){std::printf("rank %d exception: %s\n",rank,e.what());++g_failures;}
    int total=0;MPI_Allreduce(&g_failures,&total,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
    if(rank==0)std::printf("Earth tests: %s (%d failures, %d ranks)\n",total?"FAILED":"PASSED",total,np);
    MPI_Finalize();return total?1:0;
}
