// Lunar branch verification (MPI, any number of ranks):
//  A  conductivity profile: table values, log-space interpolation up to 0.85 R, linear 0.85 -> 0.97 R, constant below 0.02 R, cap of eta
//  B  solid ball mesh (cubed sphere + core cube): valid complex, positive volumes, no inner boundary, solid volume = 4/3 pi to discretisation error
//  C  free stream far from the Moon (Hall + ambipolar on, every face inflow): the uniform solar wind and B are preserved
//  D  resistive decay in a solid cube:  B_x = sin(k y) sin(k z)  decays like exp(-2 eta k^2 t)   (per-edge resistivity of ImplicitInduction).
//     The edge form has the natural condition 'tangential B = 0' on the boundary of the solid; this mode satisfies it (in the Moon the
//     solid is enclosed by fluid cells, so no such boundary exists - one reason for the core cube instead of an inner hole).
//  E  short Moon run on the ball mesh: div B at round-off, rho > 0, mass lost through the absorbing dayside surface
//  F  upstream plane wave (step): with the Lorentz force off, B_z 2 -> 12 nT and a pressure-balanced density step 5 -> 10 cm^-3 are carried
//     passively; after t the front sits at x0 - |u| t (half-way crossing), the states away from the front converge with h, div B at round-off
//  G  wave forms of the upstream plane wave (ramp, smooth, sine, table) and the phase (plane x0, convection with |u|)
//  H  remanent (crustal) field: g_1^0 dipole against the closed form, curl A = B, the sub-solar rotation, continuity at the pole;
//     on the Moon mesh: div B of the background flux at round-off and the face fluxes converge to B.n of the model
#include <mpi.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

#include "TestUtil.h"
#include "diagnostics/DivB.h"
#include "driver/LunarSolver.h"
#include "physics/CrustalField.h"
#include "induction/Faraday.h"
#include "uns/complex/Validate.h"
#include "uns/generate/HexMesh.h"
#include "uns/parallel/Distributor.h"
#include "uns/partition/Partitioner.h"

using namespace uns;
using namespace mhd;
using namespace lunar;

namespace
{
LocalMesh local_of(const Mesh &m, int nranks, int rank)
{
    Geometry g = compute_geometry(m);
    CellGraph cg = build_cell_graph(m, g, CostModel());
    PartOptions po;
    po.method = PartMethod::Rcb;
    Distributor d(m, partition_cells(cg, nranks, po), nranks);
    return d.build(rank);
}

Params base_params()
{
    Params p;
    for (const char *a : {"write_vtk=0", "write_fields=0", "log_every=0", "is_Hall_Efield=1", "is_Ambipolar_Efield=1", "r_min=1.1", "r_max=1.2",
                          "sw_n_cc=5", "sw_T_K=1.5e5", "sw_u_kms=-400,0,0", "sw_B_nT=0,0,2", "CFL=0.5", "second_order=0",
                          "lunar_sigma_r=0.02,0.10,0.20,0.30,0.40,0.50,0.60,0.70,0.80,0.85,0.97",
                          "lunar_sigma_S_m=5.12869e-01,3.27821e-01,1.81145e-01,8.46475e-02,3.05182e-02,1.15148e-02,4.27800e-03,1.12251e-03,7.95163e-05,7.95775e-08,0",
                          "lunar_sigma_log_r_max=0.85", "lunar_eta_cap=1000"})
        p.set_override(a);
    return p;
}

Mesh ball_mesh(int ncube, int nsolid, int nr, double r_in, double r_out)
{
    CubedSphereSpec s;
    s.ncube = ncube; s.nr = nr; s.n_solid = nsolid;
    s.r_in = r_in; s.r_surf = 1.0; s.r_out = r_out; s.r_stretch = 1.1;
    s.core_cube = true;
    return build_mesh(make_cubed_sphere_shell(s));
}

// ------------------------------------------------------------------------------------------------ A
void test_profile(int rank)
{
    const LunarParams lp = LunarParams::from_params(base_params());
    const ConductivityProfile &c = lp.sigma;
    const double s05 = c.sigma_at(0.5), s055 = c.sigma_at(0.55), s091 = c.sigma_at(0.91);
    const double geo = std::sqrt(1.15148e-02 * 4.27800e-03), lin = 7.95775e-08 * 0.5;
    if (rank == 0)
        std::printf("[A profile] sigma(0)=%.5e sigma(0.5)=%.5e sigma(0.55)=%.5e (geometric mean %.5e) sigma(0.91)=%.4e (linear %.4e) sigma(0.99)=%g eta(0.99)=%g eta(0.02)=%.3e floor %.3e S/m\n",
                    c.sigma_at(0.0), s05, s055, geo, s091, lin, c.sigma_at(0.99), c.eta_nd(0.99), c.eta_nd(0.02), c.sigma_floor());
    CHECK(std::abs(c.sigma_at(0.0) - 5.12869e-01) < 1e-12);
    CHECK(std::abs(s05 - 1.15148e-02) < 1e-12);
    CHECK(std::abs(s055 / geo - 1.0) < 1e-12);
    CHECK(std::abs(s091 / lin - 1.0) < 1e-9);
    CHECK(c.sigma_at(0.99) == 0.0 && c.eta_nd(0.99) == c.eta_cap);
    CHECK(std::abs(c.eta_nd(0.02) * c.mu0_UL * 5.12869e-01 - 1.0) < 1e-12);
}

// ------------------------------------------------------------------------------------------------ B
void test_ball(int rank)
{
    const Mesh m = ball_mesh(6, 4, 10, 0.4, 3.0);
    const TopologyReport t = validate_topology(m.cx);
    const Geometry g = compute_geometry(m);
    const GeometryReport gr = check_geometry(m, g);
    double vs = 0;
    long nin = 0, nsolid = 0;
    for (Id c = 0; c < m.cx.n_cells(); ++c)
        if (m.cx.cell_material[c] == kSolid) { vs += g.cell_volume[c]; ++nsolid; }
    for (Id f = 0; f < m.cx.n_faces(); ++f) nin += m.cx.f2c.count(f) == 1 && norm(g.face_center[f]) < 1.5; // a hole would show up here
    const double vex = 4.0 / 3.0 * 3.14159265358979 * 1.0;
    if (rank == 0) std::printf("[B ball] %s | %s | solid cells %ld, solid volume %.5f (sphere %.5f, rel %.2e), boundary faces inside r<1.5: %ld\n", t.summary().c_str(),
                               gr.summary().c_str(), nsolid, vs, vex, vs / vex - 1.0, nin);
    CHECK(t.ok);
    CHECK(gr.ok);
    CHECK(nin == 0);
    CHECK(std::abs(vs / vex - 1.0) < 0.05); // flat panel facets of a 6-cell-per-edge sphere: -3 %
}

// ------------------------------------------------------------------------------------------------ C
void test_freestream(MPI_Comm comm, int rank, int np)
{
    BoxSpec bs;
    bs.nx = bs.ny = bs.nz = 4;
    bs.lo = {20, 3, -1}; bs.hi = {22, 5, 1};
    LocalMesh lm = local_of(build_mesh(make_box(bs)), np, rank);
    Params p = base_params();
    p.set_override("bc_default=inflow");
    LunarSolver s(comm, lm, LunarParams::from_params(p));
    s.initialize();
    const std::vector<double> U0 = s.U(), P0 = s.phi();
    for (int i = 0; i < 6; ++i) s.step(1e9);
    double loc[2] = {0, 0}, g[2];
    for (Id c = 0; c < lm.mesh.cx.ent[3].n_owned; ++c)
        for (int m = 0; m < 5; ++m) loc[0] = std::max(loc[0], std::abs(s.U()[5 * c + m] - U0[5 * c + m]));
    for (Id f = 0; f < lm.mesh.cx.ent[2].n_owned; ++f) loc[1] = std::max(loc[1], std::abs(s.phi()[f] - P0[f]));
    MPI_Allreduce(loc, g, 2, MPI_DOUBLE, MPI_MAX, comm);
    if (rank == 0) std::printf("[C freestream, np=%d] max change after 6 steps: U %.2e, induced flux %.2e\n", np, g[0], g[1]);
    CHECK(g[0] < 1e-12);
    CHECK(g[1] < 1e-12);
}

// ------------------------------------------------------------------------------------------------ D
void test_resistive_decay(MPI_Comm comm, int rank, int np)
{
    BoxSpec bs;
    bs.nx = 2; bs.ny = bs.nz = 12;
    bs.lo = {0, 0, 0}; bs.hi = {0.25, 1, 1};
    HexMesh h = make_box(bs);
    for (int &m : h.material) m = kSolid;
    LocalMesh lm = local_of(build_mesh(h), np, rank);
    const CellComplex &cx = lm.mesh.cx;
    const Geometry geo = compute_geometry(lm.mesh);
    comm::Exchanger ex(comm, lm);
    Config cfg;
    cfg.ind_rtol = 1e-10; cfg.ind_max_it = 400;
    ImplicitInduction ind(lm, geo, ex, cfg);
    const double eta = 0.01, k = 3.14159265358979, dt = 0.02, T = 2.0;
    ind.set_edge_resistivity(std::vector<double>(cx.n_edges(), eta));
    std::vector<double> A(cx.n_edges()), Phi(cx.n_faces(), 0.0);
    for (Id e = 0; e < cx.n_edges(); ++e) // A_z = -cos(k y) sin(k z) / k  ->  B_x = sin(k y) sin(k z)
        A[e] = dot(Vec3(0, 0, -std::cos(k * geo.edge_mid[e].y) * std::sin(k * geo.edge_mid[e].z) / k), geo.edge_vec[e]);
    for (Id f = 0; f < cx.n_faces(); ++f)
        for (auto q = cx.f2e.begin(f); q < cx.f2e.end(f); ++q) Phi[f] += cx.f2e.sgn[q] * A[cx.f2e.idx[q]];
    const std::vector<double> P0 = Phi;
    const auto active = active_faces(cx);
    std::vector<char> dir(cx.n_edges(), 0);
    std::vector<double> E0(cx.n_edges(), 0.0), E(cx.n_edges());
    const int n = static_cast<int>(std::lround(T / dt));
    double worst = 0;
    for (int i = 0; i < n; ++i)
    {
        double res = 0;
        ind.solve(Phi.data(), E0.data(), dir, dt, E.data(), &res);
        faraday_update(cx, active, E.data(), Phi.data(), dt);
        ex.forward(Dim::Face, Phi.data(), 1);
        worst = std::max(worst, div_b(cx, Phi.data()).max_rel);
    }
    double loc[3] = {0, 0, worst}, g[3];
    for (Id f = 0; f < cx.ent[2].n_owned; ++f) { loc[0] += Phi[f] * P0[f]; loc[1] += P0[f] * P0[f]; }
    MPI_Allreduce(loc, g, 2, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(loc + 2, g + 2, 1, MPI_DOUBLE, MPI_MAX, comm);
    const double amp = g[0] / g[1], exact = std::exp(-2.0 * eta * k * k * T);
    if (rank == 0) std::printf("[D resistive decay, np=%d] amplitude %.6f, exact exp(-2 eta k^2 t) %.6f (rel %.2e), max div B %.2e\n", np, amp, exact, amp / exact - 1.0, g[2]);
    CHECK(std::abs(amp / exact - 1.0) < 1e-2);
    CHECK(g[2] < 1e-12);
}

// ------------------------------------------------------------------------------------------------ E
void test_moon(MPI_Comm comm, int rank, int np)
{
    LocalMesh lm = local_of(ball_mesh(4, 3, 9, 0.4, 3.0), np, rank);
    LunarSolver s(comm, lm, LunarParams::from_params(base_params()));
    s.initialize();
    const LunarSolver::Diag d0 = s.diagnostics();
    for (int i = 0; i < 40; ++i) s.step(1e9);
    const LunarSolver::Diag d = s.diagnostics();
    if (rank == 0)
        std::printf("[E Moon, np=%d] t=%.4f after 40 steps: div B %.2e, rho [%.4e, %.4e], |u|max %.4f, mass %.10e -> %.10e, gmres %.1f it/step\n", np, d.time, d.div_b,
                    d.rho_min, d.rho_max, d.u_max, d0.mass, d.mass, d.gmres_it);
    CHECK(d.div_b < 1e-12);
    CHECK(d.rho_min > 0 && std::isfinite(d.mass) && d.u_max < 3.0);
    CHECK(d.mass < d0.mass); // the dayside surface absorbs the solar wind
}

// ------------------------------------------------------------------------------------------------ F
double test_plane_wave(MPI_Comm comm, int rank, int np, int nx)
{
    BoxSpec bs;
    bs.nx = nx; bs.ny = bs.nz = 3;
    bs.lo = {0, -0.3, -0.3}; bs.hi = {4, 0.3, 0.3};
    LocalMesh lm = local_of(build_mesh(make_box(bs)), np, rank);
    Params p = base_params();
    for (const char *a : {"bc_default=farfield", "lorentz_force=0", "is_Hall_Efield=0", "is_Ambipolar_Efield=0", "sw_wave=step", "sw_wave_t0_s=0",
                          "sw2_B_nT=0,0,12", "sw2_n_cc=10", "sw2_T_K=75000"})
        p.set_override(a);
    LunarSolver s(comm, lm, LunarParams::from_params(p));
    s.initialize();
    const double T = 2.0;
    while (s.time() < T * (1 - 1e-12)) s.step(T - s.time());
    s.prepare();
    const CellComplex &cx = lm.mesh.cx;
    const Geometry &g = s.geometry();
    // half-way crossings along x (cells are columns of 0.1): linear interpolation between the cell centres of the global profile
    std::vector<double> bz(bs.nx, 0.0), rho(bs.nx, 0.0), cnt(bs.nx, 0.0);
    double ex[2] = {0, 0};
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
    {
        const int i = std::min(bs.nx - 1, static_cast<int>(g.cell_center[c].x / (4.0 / bs.nx)));
        bz[i] += s.B_total_cell()[3 * c + 2]; rho[i] += s.U()[5 * c]; cnt[i] += 1;
        const double x = g.cell_center[c].x;
        // relative to the jumps (10 nT, 1 density unit), one lunar radius or more from the front
        if (x > 3.0) ex[0] = std::max(ex[0], std::max(std::abs(s.B_total_cell()[3 * c + 2] - 12.0) / 10.0, std::abs(s.U()[5 * c] - 2.0)));
        if (x < 1.0) ex[1] = std::max(ex[1], std::max(std::abs(s.B_total_cell()[3 * c + 2] - 2.0) / 10.0, std::abs(s.U()[5 * c] - 1.0)));
    }
    std::vector<double> gb(bs.nx), gr(bs.nx), gc(bs.nx);
    double gex[2];
    MPI_Allreduce(bz.data(), gb.data(), bs.nx, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(rho.data(), gr.data(), bs.nx, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(cnt.data(), gc.data(), bs.nx, MPI_DOUBLE, MPI_SUM, comm);
    MPI_Allreduce(ex, gex, 2, MPI_DOUBLE, MPI_MAX, comm);
    auto crossing = [&](const std::vector<double> &v, double half) {
        for (int i = 0; i + 1 < bs.nx; ++i)
        {
            const double a = v[i] / gc[i], b = v[i + 1] / gc[i + 1];
            if ((a - half) * (b - half) <= 0 && a != b) return (4.0 / bs.nx) * (i + 0.5 + (half - a) / (b - a));
        }
        return -1.0;
    };
    const double xb = crossing(gb, 7.0), xr = crossing(gr, 1.5), xe = 4.0 - T;
    const double dv = div_b(cx, s.phi().data(), s.phi_add().data()).max_rel;
    double gdv;
    MPI_Allreduce(&dv, &gdv, 1, MPI_DOUBLE, MPI_MAX, comm);
    if (rank == 0)
        std::printf("[F plane wave, np=%d, h=%.3f] t=%.3f: B_z front at x=%.4f, density front at x=%.4f (exact %.4f); relative error 1 R from the front: upstream %.2e, downstream %.2e; div B %.2e\n",
                    np, 4.0 / bs.nx, s.time(), xb, xr, xe, gex[0], gex[1], gdv);
    CHECK(std::abs(xb - xe) < 0.05);
    CHECK(std::abs(xr - xe) < 0.05);
    CHECK(gex[0] < 1e-2 && gex[1] < 1e-2); // numerical smearing of the front only (h = 0.1: ~7e-3)
    CHECK(gdv < 1e-12);
    return std::max(gex[0], gex[1]);
}

// ------------------------------------------------------------------------------------------------ G
void test_wave_forms(int rank)
{
    if (rank != 0) return;
    const double tu = 1.7374e6 / 4.0e5; // seconds per time unit
    auto make = [&](std::vector<std::string> kv) {
        Params p = base_params();
        for (auto &a : kv) p.set_override(a);
        return LunarParams::from_params(p).wave;
    };
    const Vec3 x0(2, 0.3, -0.7), x1(0, 0.3, -0.7); // on the plane x = 2, and 2 R further downstream
    // ramp from t0 = 10 s over 20 s; the plane x0 = 2; downstream point x = 0 receives it 2 time units later
    UpstreamWave w = make({"sw_wave=ramp", "sw_wave_t0_s=10", "sw_wave_duration_s=20", "sw_wave_x0=2", "sw2_B_nT=0,0,12", "sw2_n_cc=10"});
    const double t = (10 + 5) / tu;
    const double b_mid = w.state(x0, t).B.z, b_down = w.state(x1, t + 2.0).B.z, rho_mid = w.state(x0, t).rho;
    UpstreamWave ws = make({"sw_wave=smooth", "sw_wave_t0_s=10", "sw_wave_duration_s=20", "sw_wave_x0=2", "sw2_B_nT=0,0,12"});
    UpstreamWave wn = make({"sw_wave=sine", "sw_wave_t0_s=10", "sw_wave_period_s=40", "sw_wave_x0=2", "sw2_B_nT=0,0,12"});
    const char *tab = "test_lunar_wave_table.txt";
    { std::ofstream f(tab); f << "# tau_s n_cc T_K Bx By Bz\n0 5 150000 0 0 2\n10 10 150000 0 0 6\n30 10 150000 3 0 6\n"; }
    UpstreamWave wt = make({"sw_wave=table", "sw_wave_t0_s=0", "sw_wave_x0=2", std::string("sw_wave_table=") + tab});
    std::remove(tab);
    const double bs = ws.state(x0, t).B.z, bn = wn.state(x0, (10 + 10) / tu).B.z, bt = wt.state(x0, 5 / tu).B.z, bt2 = wt.state(x0, 20 / tu).B.x;
    const double nt = wt.state(x0, 5 / tu).rho, before = w.state(x0, 9.9 / tu).B.z;
    std::printf("[G wave forms] ramp (a quarter in): B_z %.4f (4.5) rho %.4f (1.25), 2 R downstream 2 units later %.4f; smooth %.4f (%.4f); sine at a quarter period %.4f (12); "
                "table %.4f (4) rho %.4f (1.5) B_x %.4f (1.5); before t0 %.4f (2)\n", b_mid, rho_mid, b_down, bs, 2 + 10 * 0.5 * (1 - std::cos(3.14159265358979 * 0.25)),
                bn, bt, nt, bt2, before);
    CHECK(std::abs(b_mid - 4.5) < 1e-12 && std::abs(rho_mid - 1.25) < 1e-12 && std::abs(b_down - b_mid) < 1e-9);
    CHECK(std::abs(bs - (2 + 10 * 0.5 * (1 - std::cos(3.14159265358979 * 0.25)))) < 1e-9);
    CHECK(std::abs(bn - 12.0) < 1e-9);
    CHECK(std::abs(bt - 4.0) < 1e-9 && std::abs(nt - 1.5) < 1e-9 && std::abs(bt2 - 1.5) < 1e-9);
    CHECK(std::abs(before - 2.0) < 1e-12);
}
} // namespace

// ------------------------------------------------------------------------------------------------ H
void write_coefficients(const char *name)
{
    std::ofstream f(name);
    f << "  test coefficients\n   R = 1737.4 km\n    n    m           g           h\n";
    for (int n = 1; n <= 4; ++n)
        for (int m = 0; m <= n; ++m)
            f << " " << n << " " << m << " " << 10.0 * std::sin(1.7 * n + 0.9 * m + 0.3) / n << " " << (m ? 10.0 * std::cos(2.3 * n - 1.1 * m) / n : 0.0) << "\n";
}

void test_crustal(MPI_Comm comm, int rank, int np)
{
    const char *file = "test_lunar_crustal.txt", *dip = "test_lunar_crustal_dipole.txt";
    if (rank == 0)
    {
        write_coefficients(file);
        std::ofstream d(dip);
        d << "R = 1737.4 km\n 1 0 1.0 0.0\n";
    }
    MPI_Barrier(comm);
    auto load = [](const char *f, int nmax) { CrustalField m; std::ifstream in(f); m.read(in, nmax, 1.7374e6, f); return m; };
    // g_1^0 = 1: B_r = 2 (R/r)^3 cos(theta), B_theta = (R/r)^3 sin(theta)  (R = 1 here)
    {
        CrustalField m = load(dip, 4);
        const double x = 0.6, y = -0.9, z = 1.3, r = std::sqrt(x * x + y * y + z * z), ct = z / r, st = std::sqrt(1 - ct * ct), r3 = 1 / (r * r * r);
        const CrustalField::Vec B = m.field({x, y, z});
        const double Br = (B[0] * x + B[1] * y + B[2] * z) / r;
        const double Bt = (B[0] * x * z / std::hypot(x, y) + B[1] * y * z / std::hypot(x, y) - B[2] * std::hypot(x, y)) / r; // along theta_hat
        CHECK(std::abs(Br - 2 * r3 * ct) < 1e-12 && std::abs(Bt - r3 * st) < 1e-12);
    }
    CrustalField m = load(file, 4);
    // curl A = B (central differences of the vector potential), away from the pole and in several quadrants
    double worst = 0;
    for (const CrustalField::Vec p : {CrustalField::Vec{1.4, 0.3, 0.8}, {-0.9, 1.2, -0.7}, {0.2, -1.6, 0.5}, {-1.1, -0.8, -1.3}, {2.5, 0.4, -0.3}})
    {
        const double h = 1e-4;
        auto A = [&](int c, int d, double s) { CrustalField::Vec q = p; q[d] += s; return m.vector_potential(q)[c]; };
        auto dA = [&](int c, int d) { return (A(c, d, h) - A(c, d, -h)) / (2 * h); };
        const CrustalField::Vec curl{dA(2, 1) - dA(1, 2), dA(0, 2) - dA(2, 0), dA(1, 0) - dA(0, 1)}, B = m.field(p);
        const double nb = std::sqrt(B[0] * B[0] + B[1] * B[1] + B[2] * B[2]);
        for (int k = 0; k < 3; ++k) worst = std::max(worst, std::abs(curl[k] - B[k]) / nb);
    }
    // sub-solar rotation: lon 90 deg means e_x = Moon-fixed y, e_y = -Moon-fixed x
    CrustalField rot = load(file, 4);
    rot.set_orientation(90.0, 0.0);
    const CrustalField::Vec ps{0.7, -0.4, 1.1};
    const CrustalField::Vec Bm = m.field({-ps[1], ps[0], ps[2]}), Bs = rot.field(ps); // simulation point -> Moon-fixed point (-y, x, z)
    const double rot_err = std::max({std::abs(Bs[0] - Bm[1]), std::abs(Bs[1] + Bm[0]), std::abs(Bs[2] - Bm[2])});
    // the field is smooth on the axis (the axis point is nudged by 1e-7 rad)
    const CrustalField::Vec Ba = m.field({0, 0, 1.3}), Bb = m.field({1e-3, 0, 1.3});
    const double pole = std::max({std::abs(Ba[0] - Bb[0]), std::abs(Ba[1] - Bb[1]), std::abs(Ba[2] - Bb[2])}) / std::abs(Ba[2]);
    if (rank == 0) std::printf("[H crustal] curl A - B %.2e, rotation %.2e, pole continuity %.2e\n", worst, rot_err, pole);
    CHECK(worst < 1e-6);
    CHECK(rot_err < 1e-12);
    CHECK(pole < 5e-3);
    // Moon mesh: the background flux is d1 of the edge integrals; its flux through faces away from the Moon approximates B.n
    double err_prev = 0;
    for (int ncube : {6, 12})
    {
        LocalMesh lm = local_of(ball_mesh(ncube, ncube / 2, ncube + 6, 0.4, 3.0), np, rank);
        Params p = base_params();
        p.set_override("lunar_crustal_field=1");
        p.set_override(std::string("lunar_crustal_file=") + file);
        p.set_override("lunar_crustal_nmax=4");
        p.set_override("sw_B_nT=0,0,0");
        LunarSolver s(comm, lm, LunarParams::from_params(p));
        s.initialize();
        const CellComplex &cx = lm.mesh.cx;
        double num = 0, den = 0;
        for (Id f = 0; f < cx.ent[2].n_owned; ++f)
        {
            const Vec3 &c = s.geometry().face_center[f];
            if (norm(c) < 1.3 || norm(c) > 2.2) continue;
            const Vec3 A = s.geometry().face_area[f];
            const CrustalField::Vec B = m.field({c.x, c.y, c.z});
            const double ref = B[0] * A.x + B[1] * A.y + B[2] * A.z, d = s.phi_add()[f] - ref;
            num += d * d;
            den += ref * ref;
        }
        double g[2] = {num, den}, gs[2];
        MPI_Allreduce(g, gs, 2, MPI_DOUBLE, MPI_SUM, comm);
        const double err = std::sqrt(gs[0] / gs[1]), div = s.diagnostics().div_b;
        if (rank == 0) std::printf("[H crustal mesh, ncube=%d, np=%d] div B %.2e, face-flux error %.3e\n", ncube, np, div, err);
        CHECK(div < 1e-12);
        CHECK(err < 0.1);
        if (err_prev > 0) CHECK(err < 0.5 * err_prev);
        err_prev = err;
    }
}

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    int rank, np;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &np);
    test_profile(rank);
    test_ball(rank);
    test_freestream(MPI_COMM_WORLD, rank, np);
    test_resistive_decay(MPI_COMM_WORLD, rank, np);
    test_moon(MPI_COMM_WORLD, rank, np);
    test_wave_forms(rank);
    test_crustal(MPI_COMM_WORLD, rank, np);
    {
        const double e1 = test_plane_wave(MPI_COMM_WORLD, rank, np, 40), e2 = test_plane_wave(MPI_COMM_WORLD, rank, np, 80);
        CHECK(e2 < 0.5 * e1); // the residual is numerical diffusion of the front: it shrinks fast with h
    }
    int fails = g_failures, all = 0;
    MPI_Allreduce(&fails, &all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0) std::printf("%s\n", all ? "TEST FAILED" : "TEST PASSED");
    MPI_Finalize();
    return all ? 1 : 0;
}
