// Pure induction sphere: no plasma and no Hall. Gaussian analytic diffusion,
// homogeneous-E decay, or imposed surface-flux ramp 2 -> 12 (uniform/layered eta).
// Args: ncube angle_deg corrected T dt [csv_prefix] [mode] [rtol] [max_it] [restart].
// Layered time unit is 4.3435 s. The imposed surface flux is NOT a vacuum boundary.
// Run outputs outside the repository. See docs/Lunar.md for limits and validation.
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>
#include "induction/ImplicitInduction.h"
#include "induction/Faraday.h"
#include "diagnostics/DivB.h"
#include "physics/Conductivity.h"
#include "uns/generate/HexMesh.h"
#include "uns/geometry/Reconstruct.h"
#include "uns/parallel/Distributor.h"
#include "uns/partition/Partitioner.h"
using namespace uns;
const double eta=.1;
Vec3 avec(Vec3 x,double t) {
    double s=1+t;
    return std::pow(s,-2.5)*std::exp(-dot(x,x)/(4*eta*s))*Vec3(-x.y,x.x,0);
}
Vec3 bvec(Vec3 x,double t) {
    double s=1+t,f=std::pow(s,-2.5)*std::exp(-dot(x,x)/(4*eta*s));
    return f*Vec3(x.x*x.z/(2*eta*s),x.y*x.z/(2*eta*s),2-(x.x*x.x+x.y*x.y)/(2*eta*s));
}
std::vector<double> exact(const Mesh&m,const Geometry&g,double t) {
    auto&cx=m.cx;
    std::vector<double>a(cx.n_edges()),p(cx.n_faces(),0);
    for(Id e=0;e<cx.n_edges();++e) {
        const double q[] = {-std::sqrt(3./5), 0, std::sqrt(3./5)};
        const double w[] = {5./18, 4./9, 5./18};
        for(int j=0;j<3;++j)a[e]+=w[j]*dot(avec(g.edge_mid[e]+(.5*q[j])*g.edge_vec[e],t),g.edge_vec[e]);
    }
    for(Id f=0;f<cx.n_faces();++f)for(auto k=cx.f2e.begin(f);k<cx.f2e.end(f);++k)p[f]+=cx.f2e.sgn[k]*a[cx.f2e.idx[k]];
    return p;
}
int main(int argc,char**argv) {
    MPI_Init(&argc,&argv);
    int np,rank;
    MPI_Comm_size(MPI_COMM_WORLD,&np);
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    int n=argc>1?atoi(argv[1]):4;
    double angle=argc>2?atof(argv[2]):0;
    bool fixed=argc>3?atoi(argv[3]):true;
    double T=argc>4?atof(argv[4]):.2,dt=argc>5?atof(argv[5]):.002;
    std::string out=argc>6?argv[6]:"";
    std::string mode=argc>7?argv[7]:"gaussian";
    const double rtol = argc>8?std::atof(argv[8]):1e-10;
    const int max_it = argc>9?std::atoi(argv[9]):1000;
    const int restart = argc>10?std::atoi(argv[10]):40;
    if (n < 2 || !(T > 0) || !std::isfinite(T) || !(dt > 0) || !std::isfinite(dt) ||
        !(rtol > 0 && rtol <= 1e-9) || !std::isfinite(angle) || max_it < 1 || restart < 2 ||
        (mode != "gaussian" && mode != "decay" && mode != "step_uniform" && mode != "step_layered"))
    {
        if (rank == 0) std::fprintf(stderr, "Invalid sphere arguments: n >= 2, finite T/dt > 0, 0 < rtol <= 1e-9, valid mode required.\n");
        MPI_Finalize();
        return 2;
    }
    bool step=mode.rfind("step",0)==0;
    CubedSphereSpec s;
    s.ncube=n;
    s.nr=2*n;
    s.n_solid=s.nr;
    s.r_in=.4;
    s.r_out=1;
    s.core_cube=true;
    auto global=build_mesh(make_cubed_sphere_shell(s));
    double th=angle*acos(-1.)/180;
    for(auto&x:global.x) {
        auto p=x;
        x = {cos(th)*p.x-sin(th)*p.y, sin(th)*p.x+cos(th)*p.y, p.z};
    }
    PartOptions po;
    po.method=PartMethod::Rcb;
    auto gg=compute_geometry(global);
    Distributor dist(global,partition_cells(build_cell_graph(global,gg,CostModel()),np,po),np);
    auto lm=dist.build(rank);
    auto&cx=lm.mesh.cx;
    auto g=compute_geometry(lm.mesh);
    comm::Exchanger ex(MPI_COMM_WORLD,lm);
    mhd::Config cfg;
    cfg.hall=false;
    cfg.resistive=false;
    cfg.ind_rtol=rtol;
    cfg.ind_max_it=max_it;
    cfg.ind_restart=restart;
    cfg.ind_ilu=true;
    cfg.ind_ilu_shift=.3;
    mhd::ImplicitInduction ind(lm,g,ex,cfg);
    std::vector<double> etas(cx.n_edges(),eta);
    lunar::ConductivityProfile sig;
    sig.r= {
        .02,.1,.2,.3,.4,.5,.6,.7,.8,.85,.97
    };
    sig.sigma= {
        .512869,.327821,.181145,.0846475,.0305182,.0115148,.004278,.00112251,7.95163e-5,7.95775e-8,0
    };
    sig.mu0_UL=1.256637061e-6*4e5*1.7374e6;
    if(mode=="step_layered")for(Id e=0;e<cx.n_edges();++e)etas[e]=sig.eta_nd(norm(g.edge_mid[e]));
    ind.set_edge_resistivity(etas,fixed);
    std::vector<char>dir(cx.n_edges(),0);
    for(Id f=0;f<cx.n_faces();++f)if(cx.face_tag[f]==2)for(auto k=cx.f2e.begin(f);k<cx.f2e.end(f);++k)dir[cx.f2e.idx[k]]=1;
    std::vector<double>p(cx.n_faces()),F(cx.n_edges()),E(cx.n_edges()),E0(cx.n_edges(),0);
    for(Id f=0;f<cx.n_faces();++f)p[f]=g.face_area[f].z;
    ind.apply_F(p.data(),F.data());
    double consterr=0;
    for(Id e=0;e<cx.ent[1].n_owned;++e)if(!dir[e])consterr=std::max(consterr,std::abs(F[e])/g.edge_len[e]);
    ex.allreduce(&consterr,1,MPI_MAX);
    p=exact(lm.mesh,g,0);
    if(step)for(Id f=0;f<cx.n_faces();++f)p[f]=2*g.face_area[f].z;
    double maxres=0,energy0=0,energy1=0,maxgrowth=0,prev=0;
    auto energy=[&]() {
        auto b=reconstruct_cell_vector(cx,g,p.data(),cx.n_cells());
        double val=0;
        for(Id c=0;c<cx.ent[3].n_owned;++c)val+=g.cell_volume[c]*dot(b[c],b[c]);
        ex.allreduce(&val,1,MPI_SUM);
        return val;
    };
    energy0=prev=energy();
    int steps=0,iters=0,missed_tolerance=0;
    for(double t=0;t<T-1e-12;) {
        double h=std::min(dt,T-t);
        for(Id e=0;e<cx.n_edges();++e)if(dir[e]) {
            double ss=1+t+h;
            auto x=g.edge_mid[e];
            E0[e]=dot((2.5/ss-dot(x,x)/(4*eta*ss*ss))*avec(x,t+h),g.edge_vec[e]);
            if(mode=="decay")E0[e]=0;
            if(step) {
                double db=10*(std::min((t+h)/.1,1.)-std::min(t/.1,1.))/h;
                E0[e]=dot(-.5*db*Vec3(-x.y,x.x,0),g.edge_vec[e]);
            }
        }
        double res;
        const int iterations = ind.solve(p.data(),E0.data(),dir,h,E.data(),&res);
        iters += iterations;
        if (res > rtol * (1+1e-6)) ++missed_tolerance;
        maxres=std::max(maxres,res);
        if(!std::isfinite(res) || res>2e-9) {
            if(rank==0) {
                printf("FAILED t=%.9g dt=%.9g it=%d residual=%.12g requested=%.12g\n",t,h,iterations,res,rtol);
                std::fflush(stdout);
            }
            MPI_Abort(MPI_COMM_WORLD,2);
        }
        mhd::faraday_update(cx,mhd::active_faces(cx),E.data(),p.data(),h);
        ex.forward(Dim::Face,p.data());
        t+=h;
        ++steps;
        double en=energy();
        if (!std::isfinite(en)) MPI_Abort(MPI_COMM_WORLD, 3);
        maxgrowth=std::max(maxgrowth,en-prev);
        prev=en;
        if (rank == 0 && mode == "step_layered" && steps % 10 == 0) {
            printf("progress t=%.6g energy=%.12g res=%.4g it=%d\n",t,en,res,iterations);
            std::fflush(stdout);
        }
    }
    energy1=prev;
    auto pe=exact(lm.mesh,g,T);
    double err[2]={0,0};
    for(Id f=0;f<cx.ent[2].n_owned;++f) {
        err[0]+=g.star2[f]*std::pow(p[f]-pe[f],2);
        err[1]+=g.star2[f]*pe[f]*pe[f];
    }
    ex.allreduce(err,2,MPI_SUM);
    auto b=reconstruct_cell_vector(cx,g,p.data(),cx.n_cells());
    double div=mhd::div_b(cx,p.data()).max_rel;
    ex.allreduce(&div,1,MPI_MAX);
    if(!out.empty()) {
        std::ofstream f(out+"_r"+std::to_string(rank)+".csv");
        if (!f) MPI_Abort(MPI_COMM_WORLD, 4);
        f<<"gid,x,y,z,vol,bx,by,bz,ex,ey,ez\n"<<std::setprecision(17);
        for(Id c=0;c<cx.ent[3].n_owned;++c) {
            auto x=g.cell_center[c],z=bvec(x,T);
            // The analytic vector is only defined for the Gaussian experiment.
            if (mode != "gaussian") z = Vec3(NAN, NAN, NAN);
            f<<cx.ent[3].gid[c]<<','<<x.x<<','<<x.y<<','<<x.z<<','<<g.cell_volume[c]<<','<<b[c].x<<','<<b[c].y<<','<<b[c].z<<','<<z.x<<','<<z.y<<','<<z.z<<'\n';
        }
        f.flush();
        if (!f) MPI_Abort(MPI_COMM_WORLD, 4);
    }
    if(rank==0)printf("n=%d angle=%g fixed=%d np=%d cells=%d steps=%d constE=%.12g L2flux=%.12g energy=%.12g->%.12g maxgrowth=%.4g div=%.4g res=%.4g it=%d\n",n,angle,int(fixed),np,int(global.cx.n_cells()),steps,consterr,(step||mode=="decay")?NAN:sqrt(err[0]/err[1]),energy0,energy1,maxgrowth,div,maxres,iters);
    if(rank==0)printf("requested_rtol=%.4g max_it=%d restart=%d steps_above_requested_tolerance=%d\n",rtol,max_it,restart,missed_tolerance);
    int fail=0;
    if(fixed && consterr>1e-8)fail=1;
    const double error_limit = .64/(n*n) + .002; // n=4: 4.2%, n=8: 1.2%; rejects either missing correction.
    if(fixed&&mode=="gaussian"&&(!std::isfinite(err[0])||sqrt(err[0]/err[1])>error_limit||maxgrowth>1e-10))fail=1;
    if(mode=="decay"&&maxgrowth>1e-10)fail=1;
    if(div>1e-10||maxres>2e-9)fail=1;
    MPI_Finalize();
    return fail;
}
