// Mars branch verification (MPI, any number of ranks):
//  A  free stream far from the planet (Hall + ambipolar on, all faces inflow, hanging-node mesh): H+ and the induced flux stay at the level of
//     the physical sources (hydrogen corona collisions / photo-ionisation); div B stays at round-off
//  B  crustal dipole background: B_add = d1(A.dl) is divergence free and matches the analytic dipole field
//  C  point-implicit sources: stiff ion-neutral drag / thermal relaxation / gyration stay bounded with dt far above the explicit limits
//  D  gyration handedness: the Cartesian Lorentz equation, parallel velocity and momentum for both field signs and oblique fields
//  E  chemistry floors: round-off in an active constraint must not stall the coupled Newton step
#include <mpi.h>

#include <cmath>
#include <cstdio>
#include <fstream>

#include "TestUtil.h"
#include "diagnostics/DivB.h"
#include "driver/MarsSolver.h"
#include "uns/generate/HexMesh.h"
#include "uns/parallel/Distributor.h"
#include "uns/partition/Partitioner.h"
#include "uns/refine/Refine.h"

using namespace uns;
using namespace mhd;
using namespace mars;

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
    for (const char *a : {"bc_default=inflow", "write_vtk=0", "write_fields=0", "log_every=0", "is_Hall_Efield=1", "is_Ambipolar_Efield=1",
                          "mars_lower_boundary_km=100"})
        p.set_override(a);
    return p;
}

Mesh box_mesh(double x0, double h, int n)
{
    BoxSpec bs;
    bs.nx = bs.ny = bs.nz = n;
    bs.lo = {x0, x0 * 0.3, -0.5 * n * h};
    bs.hi = {x0 + n * h, x0 * 0.3 + n * h, 0.5 * n * h};
    return build_mesh(make_box(bs));
}

// ------------------------------------------------------------------------------------------------ A
void test_freestream(MPI_Comm comm, int rank, int np)
{
    Mesh box = box_mesh(30.0, 0.5, 4);
    RefineSpec rs;
    rs.max_level = 1;
    Region reg;
    reg.kind = Region::Kind::Sphere;
    reg.a = {31.0, 10.0, 0.0, 0.9};
    reg.level = 1;
    rs.regions.push_back(reg);
    Mesh hang = build_refined_mesh(box, rs, std::vector<int>(box.cx.n_cells(), 0)).fine;
    LocalMesh lm = local_of(hang, np, rank);
    MarsSolver s(comm, lm, MarsParams::from_params(base_params()));
    s.initialize();
    std::vector<double> U0[NS];
    for (int k = 0; k < NS; ++k) U0[k] = s.U(k);
    const std::vector<double> Phi0 = s.phi();
    for (int i = 0; i < 6; ++i) s.step(1e9);
    const CellComplex &cx = lm.mesh.cx;
    double errH = 0, errT = 0, errB = 0;
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
        for (int k = 0; k < NS; ++k)
            for (int m = 0; m < 5; ++m)
            {
                const double d = std::abs(s.U(k)[5 * c + m] - U0[k][5 * c + m]);
                (k == MARS::H ? errH : errT) = std::max(k == MARS::H ? errH : errT, d / (k == MARS::H ? 1.0 : 1e-10));
            }
    for (Id f = 0; f < cx.ent[2].n_owned; ++f) errB = std::max(errB, std::abs(s.phi()[f] - Phi0[f]));
    double loc[3] = {errH, errT, errB}, g[3];
    MPI_Allreduce(loc, g, 3, MPI_DOUBLE, MPI_MAX, comm);
    if (rank == 0) std::printf("[A freestream, np=%d] max change after 6 steps: H+ %.2e (abs), trace ions %.2e (rel to floor), induced flux %.2e\n", np, g[0], g[1], g[2]);
    CHECK(g[0] < 1e-4);   // observed ~4e-6: ion-neutral drag on the H corona (1.3e3 cm^-3) and photo-ionisation
    CHECK(std::isfinite(g[1]));
    CHECK(g[2] < 1e-7);
}

// ------------------------------------------------------------------------------------------------ B
void test_dipole(MPI_Comm comm, int rank, int np)
{
    const double L = 3.396e6, B0 = 3e-9, mu0 = 1.256637061e-6, m = 1.0e20;
    const char *file = "test_mars_dipole.txt";
    if (rank == 0)
    {
        std::ofstream f(file);
        f << "MARS_DIPOLES_V1 1\n0 0 0 0 0 " << m << " 0\n";
    }
    MPI_Barrier(comm);
    Params p = base_params();
    p.set_override("is_Crustal_Bfield=1");
    p.set_override(std::string("Crustal_Dipoles_File=") + file);
    p.set_override("Crustal_Dipoles_Cutoff_km=0");
    p.set_override("sw_Bx=0");
    p.set_override("sw_By=0");
    Mesh box = box_mesh(1.5, 0.1, 10);
    LocalMesh lm = local_of(box, np, rank);
    MarsSolver s(comm, lm, MarsParams::from_params(p));
    s.initialize();
    const CellComplex &cx = lm.mesh.cx;
    const Geometry geo = compute_geometry(lm.mesh);
    const double dv = div_b(cx, s.phi_add().data()).max_rel;
    double num = 0, den = 0;
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
    {
        const Vec3 r = geo.cell_center[c] * L;
        const double rn = norm(r);
        const Vec3 rh = (1.0 / rn) * r;
        const Vec3 mv(0, 0, m);
        const Vec3 b = (mu0 / (4 * 3.14159265358979) / (rn * rn * rn) / B0) * (3.0 * dot(mv, rh) * rh - mv);
        const Vec3 bn(s.B_total_cell()[3 * c], s.B_total_cell()[3 * c + 1], s.B_total_cell()[3 * c + 2]);
        num += dot(bn - b, bn - b);
        den += dot(b, b);
    }
    double loc[3] = {dv, num, den}, g[3];
    MPI_Allreduce(loc, g, 1, MPI_DOUBLE, MPI_MAX, comm);
    MPI_Allreduce(loc + 1, g + 1, 2, MPI_DOUBLE, MPI_SUM, comm);
    const double rel = std::sqrt(g[1] / g[2]);
    if (rank == 0) std::printf("[B dipole background, np=%d] max rel div B_add = %.2e, L2 error of the cell field vs the analytic dipole = %.2e\n", np, g[0], rel);
    CHECK(g[0] < 1e-12);
    CHECK(rel < 0.03);
    MPI_Barrier(comm);
    if (rank == 0) std::remove(file);
}

// ------------------------------------------------------------------------------------------------ C
// Point-implicit sources with huge steps (explicit limits are ~1e-6 .. 1e-3):
//  C1 dense low-altitude gas: nu dt >> 1, drag must damp O2+ to rest, pressure stays positive and finite
//  C2 far from the planet (no gas): gyration with Omega dt >> 1 conserves the mass momentum  sum rho_s u_s  and stays bounded
void test_stiff(MPI_Comm comm, int rank, int np)
{
    const CellComplex *cxp = nullptr;
    {
        Params p = base_params();
        p.set_override("is_Hall_Efield=0");
        p.set_override("bc_default=outflow");
        BoxSpec bs;
        bs.nx = bs.ny = bs.nz = 4;
        bs.lo = {1.03, -0.1, -0.1};
        bs.hi = {1.13, 0.1, 0.1};
        Mesh box = build_mesh(make_box(bs));
        LocalMesh lm = local_of(box, np, rank);
        cxp = &lm.mesh.cx;
        MarsSolver s(comm, lm, MarsParams::from_params(p));
        s.initialize();
        const int O2 = MARS::O2;
        for (Id c = 0; c < cxp->n_cells(); ++c)
        {
            double *u = &s.U_mutable(O2)[5 * c];
            u[0] = 1e3; u[1] = 1e3 * 0.5; u[2] = 0; u[3] = 0; u[4] = 1e-3 / 0.4 + 0.5 * 1e3 * 0.25;
        }
        s.apply_implicit_sources(1.0);
        const Geometry geo1 = compute_geometry(lm.mesh);
        double umax = 0, pmin = 1e300;
        bool finite = true;
        for (Id c = 0; c < cxp->ent[3].n_owned; ++c)
            for (int k = 0; k < NS; ++k)
            {
                const double *u = &s.U_mutable(k)[5 * c];
                finite = finite && std::isfinite(u[0]) && std::isfinite(u[1]) && std::isfinite(u[4]);
                if (k == O2 && norm(geo1.cell_center[c]) < 1.045)
                {
                    umax = std::max(umax, std::abs(u[1]) / u[0]);
                    pmin = std::min(pmin, 0.4 * (u[4] - 0.5 * (u[1] * u[1] + u[2] * u[2] + u[3] * u[3]) / u[0]));
                }
            }
        double loc[2] = {umax, -pmin}, g[2];
        MPI_Allreduce(loc, g, 2, MPI_DOUBLE, MPI_MAX, comm);
        if (rank == 0) std::printf("[C1 drag, np=%d] one implicit step dt = 1: max |u_x| of O2+ below 150 km %.3e (from 0.5), min p %.3e\n", np, g[0], -g[1]);
        CHECK(finite);
        CHECK(g[0] < 1e-2);
        CHECK(-g[1] > 0);
    }
    {
        Params p = base_params();
        p.set_override("is_Hall_Efield=0");
        p.set_override("bc_default=outflow");
        Mesh box = box_mesh(30.0, 0.5, 3);
        LocalMesh lm = local_of(box, np, rank);
        MarsSolver s(comm, lm, MarsParams::from_params(p));
        s.initialize();
        const CellComplex &cx = lm.mesh.cx;
        const double mass[3] = {MARS::ParticleMass[MARS::H], MARS::ParticleMass[MARS::O], MARS::ParticleMass[MARS::O2]};
        const int sp[3] = {MARS::H, MARS::O, MARS::O2};
        const double rho_ref = 1.0 / mass[0]; // number densities n_H : n_O : n_O2 = 1 : 0.5 : 0.25 (nondimensional)
        (void)rho_ref;
        for (Id c = 0; c < cx.n_cells(); ++c)
            for (int q = 0; q < 3; ++q)
            {
                const double n = 1.0 / double(1 << q);
                const double rho = n * mass[q] / mass[0];
                const double vel[3][3] = {{-15, 0, 0}, {2, 3, 1}, {-4, 1, 5}};
                double *u = &s.U_mutable(sp[q])[5 * c];
                u[0] = rho;
                for (int a = 0; a < 3; ++a) u[1 + a] = rho * vel[q][a];
                u[4] = 1.0 + 0.5 * rho * (vel[q][0] * vel[q][0] + vel[q][1] * vel[q][1] + vel[q][2] * vel[q][2]);
            }
        auto momentum = [&](double out[3]) {
            s.prepare();
            const CellComplex &cxx = lm.mesh.cx;
            out[0] = out[1] = out[2] = 0;
            for (Id c = 0; c < cxx.ent[3].n_owned; ++c)
                for (int k = 0; k < NS; ++k)
                {
                    for (int a = 0; a < 3; ++a) out[a] += s.U(k)[5 * c + 1 + a]; // mass momentum  sum_s rho_s u_s
                }
        };
        double m0[3], m1[3], g0[3], g1[3];
        momentum(m0);
        s.apply_implicit_sources(50.0); // Omega_H dt ~ 1e3
        momentum(m1);
        MPI_Allreduce(m0, g0, 3, MPI_DOUBLE, MPI_SUM, comm);
        MPI_Allreduce(m1, g1, 3, MPI_DOUBLE, MPI_SUM, comm);
        double vmax = 0;
        for (Id c = 0; c < cx.ent[3].n_owned; ++c)
            for (int k = 0; k < NS; ++k)
                for (int a = 0; a < 3; ++a) vmax = std::max(vmax, std::abs(s.U(k)[5 * c + 1 + a] / s.U(k)[5 * c]));
        double gv;
        MPI_Allreduce(&vmax, &gv, 1, MPI_DOUBLE, MPI_MAX, comm);
        double dm = 0, sc = 0;
        for (int a = 0; a < 3; ++a) { dm = std::max(dm, std::abs(g1[a] - g0[a])); sc = std::max(sc, std::abs(g0[a])); }
        if (rank == 0) std::printf("   sum rho u before (%.4e %.4e %.4e) after (%.4e %.4e %.4e)\n", g0[0], g0[1], g0[2], g1[0], g1[1], g1[2]);
        if (rank == 0) std::printf("[C2 gyration, np=%d] Omega dt >> 1: change of sum rho_s u_s = %.2e (relative), max |u| %.3f (initial max 15)\n", np, dm / sc, gv);
        CHECK(dm / sc < 3e-3);  // the only other effect is drag on the H corona (1.3e3 cm^-3): nu dt = 2.7e-5 * 50 = 1.3e-3
        CHECK(gv < 20.0);
    }
}
// ------------------------------------------------------------------------------------------------ D
void test_gyration_direction(MPI_Comm comm, int rank, int np)
{
    Params p = base_params();
    p.set_override("is_Hall_Efield=0");
    p.set_override("bc_default=outflow");
    const Mesh box = box_mesh(30.0, 0.5, 2);
    const LocalMesh lm = local_of(box, np, rank);
    const CellComplex &cx = lm.mesh.cx;
    const Geometry geo = compute_geometry(lm.mesh);
    const Vec3 fields[] = {{0, 0, 1}, {0, 0, -1}, {1, 0, 0}, {-1, 0, 0},
                           {0.3, -0.4, 0.5}, {-0.3, 0.4, -0.5}, {0, 0, 0}};
    double errors[3] = {}; // Lorentz residual, mass momentum, parallel velocity
    for (const Vec3 &b : fields)
    {
        MarsParams prm = MarsParams::from_params(p);
        prm.sw_B = prm.cfg.B_imf = b;
        MarsSolver solver(comm, lm, prm);
        solver.initialize();
        const MARS::AtmosphereModel atmosphere(prm.atm);
        double rho[NS], number[NS], ntot = 0;
        Vec3 v0[NS], up0, momentum0;
        for (int s = 0; s < NS; ++s)
        {
            number[s] = 0.4 + 0.1 * s;
            rho[s] = number[s] * MARS::ParticleMass[s] * prm.n / prm.rho_ref;
            v0[s] = {s == MARS::H ? 2.0 : -0.1 * s, 0.03 * s * s, 0.15 * (s % 3) - 0.4};
            up0 += number[s] * v0[s];
            momentum0 += rho[s] * v0[s];
            ntot += number[s];
        }
        up0 = (1.0 / ntot) * up0;
        for (double dt : {1e-4, 0.1, 50.0})
        {
            for (Id c = 0; c < cx.n_cells(); ++c)
                for (int s = 0; s < NS; ++s)
                {
                    double *u = &solver.U_mutable(s)[5 * c];
                    u[0] = rho[s];
                    u[1] = rho[s] * v0[s].x; u[2] = rho[s] * v0[s].y; u[3] = rho[s] * v0[s].z;
                    u[4] = 10.0 + 0.5 * rho[s] * dot(v0[s], v0[s]);
                }
            solver.apply_implicit_sources(dt);
            for (Id c = 0; c < cx.ent[3].n_owned; ++c)
            {
                // The H corona remains nonzero even far away. Undo its backward-Euler
                // drag to inspect the preceding gyration step; thermal relaxation does not change momentum.
                const double altitude = (prm.L * norm(geo.cell_center[c]) - prm.atm.mars_radius_m) * 1e-3;
                const auto neutral = atmosphere.NeutralDensity(altitude);
                double collision = 0;
                for (std::size_t n = 0; n < MARS::NumReactiveNeutral; ++n) collision += neutral[n] * 2e-10;
                const double undo_drag = 1.0 + prm.time_ref * collision * dt;
                Vec3 v1[NS], up1, momentum1;
                for (int s = 0; s < NS; ++s)
                {
                    const double *u = &solver.U(s)[5 * c];
                    v1[s] = (undo_drag / u[0]) * Vec3(u[1], u[2], u[3]);
                    up1 += number[s] * v1[s];
                    momentum1 += rho[s] * v1[s];
                }
                up1 = (1.0 / ntot) * up1;
                errors[1] = std::max(errors[1], norm(momentum1 - momentum0) / (1.0 + norm(momentum0)));
                for (int s = 0; s < NS; ++s)
                {
                    // Independent Cartesian equation: dv/dt = (q/m) (v-u+) x B.
                    // This catches a reversed rotation even when momentum and speed are preserved.
                    const double half_step = 0.5 * dt * prm.q * prm.B * prm.L / (MARS::ParticleMass[s] * prm.U);
                    const Vec3 expected = half_step * cross((v0[s] - up0) + (v1[s] - up1), b);
                    const Vec3 change = v1[s] - v0[s];
                    CHECK(std::isfinite(norm(change)) && std::isfinite(norm(expected)));
                    errors[0] = std::max(errors[0], norm(change - expected) / (1.0 + norm(change) + norm(expected)));
                    if (norm(b) > 0)
                        errors[2] = std::max(errors[2], std::abs(dot(change, b)) / (norm(b) * (1.0 + norm(v0[s]))));
                }
                // H+ starts faster in +x than the number-weighted mean: +Bz bends it toward -y.
                if (dt == 1e-4 && b.x == 0 && b.y == 0 && b.z != 0)
                    CHECK(b.z * (v1[MARS::H].y - v0[MARS::H].y) < 0);
            }
        }
    }
    double global[3];
    MPI_Allreduce(errors, global, 3, MPI_DOUBLE, MPI_MAX, comm);
    if (rank == 0) std::printf("[D gyration direction, np=%d] Cartesian Lorentz residual %.2e, momentum error %.2e, parallel change %.2e\n",
                               np, global[0], global[1], global[2]);
    CHECK(global[0] < 1e-10);
    CHECK(global[1] < 1e-11);
    CHECK(global[2] < 1e-11);
}
// ------------------------------------------------------------------------------------------------ E
void test_chemistry_floor(int rank)
{
    // Captured just before chemistry at step 18, cell gid 1944 of the six-rank
    // crustal case. Ar/C/N2/N reach their floors; tiny input changes used to
    // switch the solver between a full step and fallback substeps.
    MARS::ChemistryInput input;
    input.neutral_cm3 = {1.8e10, 3900175618025.9893, 1.93e10, 349, 205101.00359322055,
                         2.32e10, 4.5e6, 1.04e6, 4883291743.2281761, 1.03e9, 4883274362.8925238, 17380.335652794241};
    input.ion_cm3 = {1.3944635746450416e-11, 1.9899108406551426e-8, 5.7254223543566047e-11,
                     4.1415617417892183e-11, 3.1165784479479024, 4.3875307824037759e-11,
                     3.6214433383472864e-11, 0.0003568475748793784, 0.0010262478900626348, 0.44878027431070527};
    input.ion_temperature_K = {327896.19013223069, 475615.37433054391, 356782.45512109518,
                               324234.93218053004, 8354163.360795266, 298256.83139342885,
                               325456.00395929307, 185.04584478514806, 186.3870991088499, 185.03712443010153};
    input.electron_temperature_K = 7299796.8654226232;
    const std::array<double, MARS::NumSpecies> floor = {
        9.9957204946506965e-12, 9.0876402636412463e-12, 1.4281135817448691e-11, 3.3327427339164011e-11,
        3.9702069747133214e-10, 1.4281135817448691e-11, 2.8556131851656866e-11, 1.3329633290578742e-11,
        2.4989301236626733e-11, 1.2494650618313367e-11};
    constexpr double dt = 0.004057283626406347;
    auto check_balance = [&](const MARS::ChemistryInput &before, double step, const MARS::PointImplicitChemistryResult &result) {
        CHECK(result.converged);
        auto after = before;
        after.ion_cm3 = result.ion_cm3;
        const auto rates = MARS::EvaluateChemistry(after);
        double residual = 0;
        for (int s = 0; s < NS; ++s)
        {
            const double n = result.ion_cm3[s];
            CHECK(std::isfinite(n) && n >= floor[s]);
            const double balance = n - before.ion_cm3[s] - step * (rates.production_cm3_s[s] - rates.loss_cm3_s[s]);
            // A floor may supply the deficit of a destruction-dominated species;
            // every free species must satisfy the physical backward-Euler balance.
            const double violation = n <= floor[s] * (1.0 + 1e-12) ? std::max(0.0, -balance) : std::abs(balance);
            CHECK(std::isfinite(balance));
            residual = std::max(residual, violation / (1.0 + n + before.ion_cm3[s]));
        }
        CHECK(residual < 1e-8);
        return residual;
    };
    const auto reference = MARS::SolvePointImplicitChemistry(input, dt, floor, 16, 1e-8);
    double worst = check_balance(input, dt, reference), sensitivity = 0;
    for (double epsilon : {-1e-12, 1e-12})
    {
        auto perturbed = input;
        for (int s = 0; s < NS; ++s)
        {
            perturbed.ion_cm3[s] *= 1.0 + (s % 2 ? -epsilon : epsilon);
            perturbed.ion_temperature_K[s] *= 1.0 + epsilon;
        }
        perturbed.electron_temperature_K *= 1.0 + epsilon;
        const auto result = MARS::SolvePointImplicitChemistry(perturbed, dt, floor, 16, 1e-8);
        worst = std::max(worst, check_balance(perturbed, dt, result));
        for (int s : {MARS::Ar, MARS::C, MARS::N2, MARS::N})
            CHECK(std::abs(result.ion_cm3[s] - floor[s]) <= 1e-12 * floor[s]);
        for (int s : {MARS::H, MARS::O2})
            sensitivity = std::max(sensitivity, std::abs(result.ion_cm3[s] - reference.ion_cm3[s]) / (1.0 + reference.ion_cm3[s]));
    }
    CHECK(sensitivity < 1e-8);

    // A density floor is an inequality, not a permanently fixed concentration:
    // positive photo-production must release a species that starts on the floor.
    MARS::ChemistryInput illuminated;
    illuminated.ion_cm3 = floor;
    illuminated.ion_temperature_K.fill(300.0);
    illuminated.electron_temperature_K = 300.0;
    illuminated.photo_cm3_s[MARS::Ar] = 1.0;
    const auto released = MARS::SolvePointImplicitChemistry(illuminated, 1.0, floor, 16, 1e-8);
    worst = std::max(worst, check_balance(illuminated, 1.0, released));
    CHECK(released.ion_cm3[MARS::Ar] > 0.9);
    if (rank == 0) std::printf("[E chemistry floors] full-step balance %.2e, perturbation sensitivity %.2e, released Ar+ %.3e\n",
                               worst, sensitivity, released.ion_cm3[MARS::Ar]);
}
} // namespace

int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    int rank, np;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &np);
    test_freestream(MPI_COMM_WORLD, rank, np);
    test_dipole(MPI_COMM_WORLD, rank, np);
    test_stiff(MPI_COMM_WORLD, rank, np);
    test_gyration_direction(MPI_COMM_WORLD, rank, np);
    test_chemistry_floor(rank);
    int fails = g_failures, all = 0;
    MPI_Allreduce(&fails, &all, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);
    if (rank == 0) std::printf("%s\n", all ? "TEST FAILED" : "TEST PASSED");
    MPI_Finalize();
    return all ? 1 : 0;
}
