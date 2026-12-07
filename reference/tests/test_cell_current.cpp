// Gauss cell-current reconstruction: affine accuracy at interior AMR/skew faces,
// explicit/implicit Hall consistency, and owner/ghost/MPI contracts.
// Physical boundary faces retain the solver's one-sided B_cell closure; affine
// exactness is consequently asserted only on cells without a physical boundary.
#include <mpi.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#include "TestUtil.h"
#include "diagnostics/DivB.h"
#include "induction/Current.h"
#include "induction/Faraday.h"
#include "induction/ImplicitInduction.h"
#include "uns/generate/HexMesh.h"
#include "uns/geometry/Reconstruct.h"
#include "uns/parallel/Distributor.h"
#include "uns/partition/Partitioner.h"
#include "uns/refine/Refine.h"

using namespace uns;
using namespace mhd;
namespace {

LocalMesh local_of(const Mesh& m, int np, int rank) {
    PartOptions p; p.method = PartMethod::Rcb;
    const auto graph = build_cell_graph(m, compute_geometry(m), CostModel());
    Distributor d(m, partition_cells(graph, np, p), np);
    return d.build(rank);
}

double global_max(double value, MPI_Comm comm) {
    MPI_Allreduce(MPI_IN_PLACE, &value, 1, MPI_DOUBLE, MPI_MAX, comm);
    return value;
}

Vec3 affine(const Vec3& p) {
    return {.3 + .2*p.x - .7*p.y + .4*p.z,
            -.4 + .6*p.x + .3*p.y - .5*p.z,
            1.1 - .8*p.x + .9*p.y - .5*p.z};
}

std::vector<Id> gid_index(const EntityInfo& ent) {
    GId largest = 0;
    for (auto g : ent.gid) largest = std::max(largest, g);
    std::vector<Id> idx(static_cast<std::size_t>(largest) + 1, -1);
    for (Id i = 0; i < static_cast<Id>(ent.gid.size()); ++i) idx[ent.gid[i]] = i;
    return idx;
}

struct CurrentRun {
    std::vector<double> j;
    double exact_error = 0, ghost_error = 0;
    long exact_cells = 0;
};

CurrentRun apply_current(MPI_Comm comm, const LocalMesh& lm, bool linear, bool check_exact) {
    const auto g = compute_geometry(lm.mesh);
    const auto& cx = lm.mesh.cx;
    comm::Exchanger ex(comm, lm);
    CellCurrent current(lm, g);
    std::vector<double> b(3*cx.n_cells());
    CurrentRun out; out.j.assign(b.size(), 42.0);
    for (Id c = 0; c < cx.n_cells(); ++c) {
        const Vec3 v = linear ? affine(g.cell_center[c]) : Vec3(.3,-.7,1.1);
        b[3*c] = v.x; b[3*c+1] = v.y; b[3*c+2] = v.z;
    }
    current.apply(ex, b.data(), out.j.data());
    // Reuse the same cached operator: no stale gradients or accumulated J.
    const auto first = out.j;
    current.apply(ex, b.data(), out.j.data());
    for (std::size_t i = 0; i < first.size(); ++i) CHECK(first[i] == out.j[i]);
    const Vec3 expected = linear ? Vec3(1.4,1.2,1.3) : Vec3();
    for (Id c = 0; c < cx.n_cells(); ++c) {
        const Vec3 j(out.j[3*c],out.j[3*c+1],out.j[3*c+2]);
        CHECK(std::isfinite(j.x) && std::isfinite(j.y) && std::isfinite(j.z));
        if (c >= cx.ent[3].n_owned) { out.ghost_error = std::max(out.ghost_error, norm(j)); continue; }
        bool boundary = false;
        for (auto k = cx.c2f.begin(c); k < cx.c2f.end(c); ++k)
            boundary = boundary || cx.f2c.count(cx.c2f.idx[k]) == 1;
        if (check_exact && (!linear || !boundary)) {
            out.exact_error = std::max(out.exact_error, norm(j - expected)); ++out.exact_cells;
        }
    }
    out.exact_error = global_max(out.exact_error, comm);
    out.ghost_error = global_max(out.ghost_error, comm);
    CHECK(out.ghost_error == 0.0);
    if (check_exact) CHECK(out.exact_error < 2e-10);
    return out;
}

std::vector<double> curl_flux(const LocalMesh& lm, const Geometry& g, int mode) {
    const auto& cx = lm.mesh.cx;
    std::vector<double> a(cx.n_edges()), phi(cx.n_faces(),0.0);
    for (Id e = 0; e < cx.n_edges(); ++e) {
        const auto x = g.edge_mid[e];
        const Vec3 potential = mode == 0 ? Vec3(std::sin(.7*x.y), std::cos(.4*x.z), std::sin(.8*x.x+.2*x.y))
                                        : Vec3(.1*x.z*x.y, std::sin(.3*x.x), std::cos(.5*x.y));
        a[e] = dot(potential, g.edge_vec[e]);
    }
    for (Id f = 0; f < cx.n_faces(); ++f)
        for (auto k = cx.f2e.begin(f); k < cx.f2e.end(f); ++k)
            phi[f] += cx.f2e.sgn[k]*a[cx.f2e.idx[k]];
    return phi;
}

struct HallRun { std::vector<double> f, phi, emf; double explicit_error=0, linear_error=0, div=0, residual=0; };

HallRun hall_run(MPI_Comm comm, const LocalMesh& lm, bool mixed=false, bool ilu=false) {
    const auto g = compute_geometry(lm.mesh);
    const auto& cx = lm.mesh.cx;
    comm::Exchanger ex(comm,lm);
    Config cfg;
    cfg.hall=true; cfg.resistive=false; cfg.implicit_ideal=false;
    cfg.sc.hall_coef=.1; cfg.hall_r_min=cfg.hall_r_max=-1; // exactly unit taper
    cfg.ind_rtol=1e-11; cfg.ind_max_it=200; cfg.ind_restart=30; cfg.ind_ilu=ilu; cfg.ind_ilu_shift=.3;
    ImplicitInduction ind(lm,g,ex,cfg);
    std::vector<double> eta(cx.n_edges(),0.0);
    if(mixed) {
        // Coordinate-defined coefficient is identical on every alias. Keep a
        // zero-resistivity collar at the physical box boundary, but include the
        // interior coarse/fine interface in the resistive support.
        for(Id e=0;e<cx.n_edges();++e) {
            const auto x=g.edge_mid[e];
            if(std::max({std::abs(x.x),std::abs(x.y),std::abs(x.z)})<1.75)
                eta[e]=.02*(1+.1*x.x);
        }
        ind.set_edge_resistivity(eta);
    }
    std::vector<double> b0(3*cx.n_cells()), ne(cx.n_cells());
    for (Id c=0;c<cx.n_cells();++c) {
        const auto x=g.cell_center[c];
        b0[3*c]=.2+.03*x.x; b0[3*c+1]=.5-.02*x.y; b0[3*c+2]=1.1+.01*x.z;
        ne[c]=1+.02*dot(x,x);
    }
    ind.set_frozen_state(b0.data(),ne.data());
    HallRun out; out.phi=curl_flux(lm,g,0); out.f.resize(cx.n_edges());
    ind.apply_F(out.phi.data(),out.f.data());

    // Independently compose reconstructed B -> public current -> J x frozen B,
    // then integrate the existing geometric cell shares on each edge.
    const auto reconstructed=reconstruct_cell_vector(cx,g,out.phi.data(),cx.n_cells());
    std::vector<double> b(3*cx.n_cells()),j(b.size()),explicit_f(cx.n_edges(),0.0);
    for(Id c=0;c<cx.n_cells();++c) {b[3*c]=reconstructed[c].x;b[3*c+1]=reconstructed[c].y;b[3*c+2]=reconstructed[c].z;}
    ex.forward(Dim::Cell,b.data(),3);
    CellCurrent current(lm,g);current.apply(ex,b.data(),j.data());
    for(Id e=0;e<cx.n_edges();++e)
        for(auto k=g.ec_ptr[e];k<g.ec_ptr[e+1];++k) {
            const Id c=g.ec_cell[k];if(c>=cx.ent[3].n_owned) continue;
            const Vec3 jc(j[3*c],j[3*c+1],j[3*c+2]),bc(b0[3*c],b0[3*c+1],b0[3*c+2]);
            explicit_f[e]+=g.ec_weight[k]*cfg.sc.hall_coef/ne[c]*dot(cross(jc,bc),g.edge_vec[e]);
        }
    ex.assemble_edges(explicit_f.data());
    if(mixed) {
        std::vector<double> dual_current(cx.n_edges(),0.0);
        for(Id f=0;f<cx.ent[2].n_owned;++f)
            for(auto k=cx.f2e.begin(f);k<cx.f2e.end(f);++k)
                dual_current[cx.f2e.idx[k]]+=cx.f2e.sgn[k]*g.star2[f]*out.phi[f];
        ex.assemble_edges(dual_current.data());
        for(Id e=0;e<cx.n_edges();++e)explicit_f[e]+=eta[e]*dual_current[e]/g.star1[e];
    }
    for(Id e=0;e<cx.ent[1].n_owned;++e) out.explicit_error=std::max(out.explicit_error,std::abs(out.f[e]-explicit_f[e]));
    out.explicit_error=global_max(out.explicit_error,comm);
    CHECK(out.explicit_error<2e-11);

    const auto phi2=curl_flux(lm,g,1);auto combined=out.phi;
    for(Id f=0;f<cx.n_faces();++f)combined[f]=.7*out.phi[f]-.4*phi2[f];
    std::vector<double> f2(cx.n_edges()),fc(cx.n_edges());
    ind.apply_F(phi2.data(),f2.data());ind.apply_F(combined.data(),fc.data());
    for(Id e=0;e<cx.ent[1].n_owned;++e)out.linear_error=std::max(out.linear_error,std::abs(fc[e]-(.7*out.f[e]-.4*f2[e])));
    out.linear_error=global_max(out.linear_error,comm);CHECK(out.linear_error<2e-11);

    std::vector<double> zero(cx.n_edges(),0.0);std::vector<char> dir(cx.n_edges(),0);
    out.emf.resize(cx.n_edges());
    const double dt=mixed?.01:.001;
    ind.solve(out.phi.data(),zero.data(),dir,dt,out.emf.data(),&out.residual);
    CHECK(std::isfinite(out.residual)&&out.residual<2e-10);
    faraday_update(cx,active_faces(cx),out.emf.data(),out.phi.data(),dt);
    ex.forward(Dim::Face,out.phi.data());
    out.div=global_max(div_b(cx,out.phi.data()).max_rel,comm);CHECK(out.div<2e-12);
    return out;
}

void run_mesh(const char* name,const Mesh& mesh,int np,int rank,bool full_rank=true,bool mixed_check=false) {
    const auto lm=local_of(mesh,np,rank),serial=local_of(mesh,1,0);
    const auto ci=gid_index(serial.mesh.cx.ent[3]);
    for(bool linear:{false,true}) {
        const auto got=apply_current(MPI_COMM_WORLD,lm,linear,full_rank||!linear);
        const auto ref=apply_current(MPI_COMM_SELF,serial,linear,full_rank||!linear);
        double err=0;
        for(Id c=0;c<lm.mesh.cx.ent[3].n_owned;++c)
            for(int a=0;a<3;++a)err=std::max(err,std::abs(got.j[3*c+a]-ref.j[3*ci[lm.mesh.cx.ent[3].gid[c]]+a]));
        err=global_max(err,MPI_COMM_WORLD);CHECK(err<2e-10);
        if(rank==0)std::printf("[current %s %s np=%d] exact max %.3e, owned MPI-vs-SELF %.3e, ghost max %.3e\n",
            name,linear?"affine":"constant",np,got.exact_error,err,got.ghost_error);
    }
    if(!full_rank)return; // Thin/rank-deficient stencils are a finite-fallback test, not an affine accuracy/dispersion claim.
    const auto got=hall_run(MPI_COMM_WORLD,lm),ref=hall_run(MPI_COMM_SELF,serial);
    const auto ei=gid_index(serial.mesh.cx.ent[1]),fi=gid_index(serial.mesh.cx.ent[2]);
    double ef=0,ep=0;
    for(Id e=0;e<lm.mesh.cx.ent[1].n_owned;++e)ef=std::max(ef,std::abs(got.f[e]-ref.f[ei[lm.mesh.cx.ent[1].gid[e]]]));
    for(Id f=0;f<lm.mesh.cx.ent[2].n_owned;++f)ep=std::max(ep,std::abs(got.phi[f]-ref.phi[fi[lm.mesh.cx.ent[2].gid[f]]]));
    ef=global_max(ef,MPI_COMM_WORLD);ep=global_max(ep,MPI_COMM_WORLD);
    CHECK(ef<2e-10);CHECK(ep<2e-10);
    if(rank==0)std::printf("[Hall %s np=%d] explicit %.3e, linear %.3e, MPI F %.3e, MPI Phi %.3e, divB %.3e, solve residual %.3e\n",
        name,np,got.explicit_error,got.linear_error,ef,ep,got.div,got.residual);
    if(mixed_check) {
        HallRun jacobi;
        for(bool ilu:{false,true}) {
            const auto coupled=hall_run(MPI_COMM_WORLD,lm,true,ilu);
            const auto coupled_self=hall_run(MPI_COMM_SELF,serial,true,ilu);
            double ferr=0,perr=0,eerr=0;
            for(Id e=0;e<lm.mesh.cx.ent[1].n_owned;++e) {
                const auto se=ei[lm.mesh.cx.ent[1].gid[e]];
                ferr=std::max(ferr,std::abs(coupled.f[e]-coupled_self.f[se]));
                eerr=std::max(eerr,std::abs(coupled.emf[e]-coupled_self.emf[se]));
            }
            for(Id f=0;f<lm.mesh.cx.ent[2].n_owned;++f)
                perr=std::max(perr,std::abs(coupled.phi[f]-coupled_self.phi[fi[lm.mesh.cx.ent[2].gid[f]]]));
            ferr=global_max(ferr,MPI_COMM_WORLD);perr=global_max(perr,MPI_COMM_WORLD);eerr=global_max(eerr,MPI_COMM_WORLD);
            CHECK(ferr<2e-10);CHECK(perr<2e-10);CHECK(eerr<2e-9);
            if(rank==0)std::printf("[Hall+resistive %s %s np=%d dt=.01] explicit %.3e, linear %.3e, MPI F %.3e, MPI E %.3e, MPI Phi %.3e, divB %.3e, residual %.3e\n",
                name,ilu?"ILU":"Jacobi",np,coupled.explicit_error,coupled.linear_error,ferr,eerr,perr,coupled.div,coupled.residual);
            if(!ilu)jacobi=coupled;
            else {
                double de=0,dp=0;
                for(Id e=0;e<lm.mesh.cx.ent[1].n_owned;++e)de=std::max(de,std::abs(coupled.emf[e]-jacobi.emf[e]));
                for(Id f=0;f<lm.mesh.cx.ent[2].n_owned;++f)dp=std::max(dp,std::abs(coupled.phi[f]-jacobi.phi[f]));
                de=global_max(de,MPI_COMM_WORLD);dp=global_max(dp,MPI_COMM_WORLD);
                CHECK(de<2e-9);CHECK(dp<2e-10);
                if(rank==0)std::printf("[Hall+resistive %s preconditioner independence] max E %.3e, max Phi %.3e\n",name,de,dp);
            }
        }
    }
}

Mesh shear(Mesh m) {
    for(auto& p:m.x) { const auto x=p;p={1.1*x.x+.25*x.y-.15*x.z,.1*x.x+.9*x.y+.2*x.z,.05*x.x-.1*x.y+1.2*x.z}; }
    return m;
}

} // namespace

int main(int argc,char** argv) {
    MPI_Init(&argc,&argv);int rank,np;MPI_Comm_rank(MPI_COMM_WORLD,&rank);MPI_Comm_size(MPI_COMM_WORLD,&np);
    BoxSpec bs;bs.nx=bs.ny=bs.nz=6;bs.lo={-2,-2,-2};bs.hi={2,2,2};
    const auto base=build_mesh(make_box(bs));run_mesh("Cartesian",base,np,rank);run_mesh("affine-skew",shear(base),np,rank);
    for(bool cylinder:{false,true}) {
        RefineSpec spec;spec.max_level=1;Region r;r.level=1;
        if(cylinder){r.kind=Region::Kind::CylinderX;r.a={0,0,.8,-.8,.8};}
        else {r.kind=Region::Kind::Box;r.a={-.8,-.8,-.8,.8,.8,.8};}
        spec.regions.push_back(r);
        const auto refined=build_refined_mesh(base,spec,std::vector<int>(base.cx.n_cells(),0));
        run_mesh(cylinder?"2:1-cylinder":"2:1-box",refined.fine,np,rank,true,true);
    }
    BoxSpec thin;thin.nx=6;thin.ny=1;thin.nz=2;thin.lo={0,0,0};thin.hi={2,1e-5,1};
    run_mesh("rank-deficient-thin",build_mesh(make_box(thin)),np,rank,false);
    int all=0;MPI_Allreduce(&g_failures,&all,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
    if(rank==0)std::printf("%s\n",all?"TEST FAILED":"TEST PASSED");
    MPI_Finalize();
    return all?1:0;
}
