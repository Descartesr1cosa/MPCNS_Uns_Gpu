#include "driver/LunarSolver.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <stdexcept>

#include "diagnostics/DivB.h"
#include "induction/Current.h"
#include "induction/Faraday.h"
#include "io/GlobalFields.h"
#include "physics/Euler.h"
#include "uns/geometry/Reconstruct.h"
#include "uns/io/MeshIO.h"
#include "uns/io/VtkWriter.h"

namespace lunar
{
using namespace mhd;
using namespace uns;

namespace
{
void make_dir(const std::string &d)
{
    std::error_code ec; // mkdir -p, portable
    std::filesystem::create_directories(d, ec);
}
inline std::size_t S(Id c) { return static_cast<std::size_t>(c); }
} // namespace

// ------------------------------------------------------------------------------------------------ parameters
LunarParams LunarParams::from_params(const Params &pin)
{
    // Lunar defaults of the reference scales (the shared Scales would otherwise fall back to the Mercury values)
    Params p = pin;
    for (const char *kv : {"U_ref=4.0E5", "T_ref=1.5E5", "n_ref=5.0E6", "B_ref=1.0E-9", "L_ref=1.7374E6", "Molecular_mass=0.001", "mole_mass1=0.001"})
    {
        const std::string s(kv);
        if (!p.has(s.substr(0, s.find('=')))) p.set_override(s);
    }
    LunarParams m;
    m.cfg = Config::from_params(p);
    m.mu0 = p.get_double("mu_mag", 1.256637061e-6);
    m.U = p.get_double("U_ref", 4e5);
    m.T = p.get_double("T_ref", 1.5e5);
    m.n = p.get_double("n_ref", 5e6);
    m.B = p.get_double("B_ref", 1e-9);
    m.L = p.get_double("L_ref", 1.7374e6);
    // solar wind in the units of the usual input table: n [cm^-3], T [K], u [km/s], B [nT]
    m.sw_n_cc = p.get_double("sw_n_cc", m.sw_n_cc);
    m.sw_T_K = p.get_double("sw_T_K", m.sw_T_K);
    const auto u = p.get_doubles("sw_u_kms"), b = p.get_doubles("sw_B_nT");
    if (u.size() == 3) m.sw_u_kms = {u[0], u[1], u[2]};
    if (b.size() == 3) m.sw_B_nT = {b[0], b[1], b[2]};
    m.rho_floor_frac = p.get_double("lunar_rho_floor_frac", m.rho_floor_frac);
    m.resistive = p.get_bool("lunar_resistive", true);
    m.absorbing = p.get_bool("lunar_absorbing_surface", true);
    m.surface_eta_scale = p.get_double("lunar_surface_eta_scale", 1.0);
    if (!(m.surface_eta_scale > 0) || !std::isfinite(m.surface_eta_scale))
        throw std::runtime_error("lunar_surface_eta_scale must be finite and positive (diagnostic; default 1)");
    m.sigma = ConductivityProfile::from_params(p, m.mu0, m.U, m.L);
    m.crustal = p.get_bool("lunar_crustal_field", false);
    m.crustal_file = p.get_string("lunar_crustal_file", "");
    m.crustal_nmax = p.get_int("lunar_crustal_nmax", 60);
    m.crustal_scale = p.get_double("lunar_crustal_scale", 1.0);
    m.subsolar_lon_deg = p.get_double("lunar_subsolar_lon_deg", 0.0);
    m.subsolar_lat_deg = p.get_double("lunar_subsolar_lat_deg", 0.0);
    if (m.crustal && m.crustal_file.empty()) throw std::runtime_error("lunar_crustal_field 1 needs lunar_crustal_file");
    if (m.crustal && m.crustal_nmax < 1) throw std::runtime_error("lunar_crustal_nmax must be >= 1");

    Config &c = m.cfg;
    const Scales &sc = c.sc;
    const double rho = m.sw_n_cc * 1e6 / m.n * sc.M_H / sc.M_ref;
    c.fsH = {rho, rho * (m.sw_T_K / m.T) * sc.state_coeff_H};
    c.u_inf = (1e3 / m.U) * m.sw_u_kms;
    c.B_imf = (1e-9 / m.B) * m.sw_B_nT;
    c.rho_floor = m.rho_floor_frac * rho;
    // time-dependent upstream solar wind (plane wave), output times, end time in seconds
    m.time_unit_s = m.L / m.U;
    const double n_per_rho = m.n * 1e-6 * sc.M_ref / sc.M_H, p_per_rho_T = sc.state_coeff_H / m.T;
    m.wave = UpstreamWave::from_params(p, UpstreamState{c.fsH.rho, c.fsH.p, c.B_imf}, c.u_inf, m.time_unit_s, n_per_rho, p_per_rho_T, 1e-9 / m.B);
    for (double ts : p.get_doubles("output_times_s")) m.output_times.push_back(ts / m.time_unit_s);
    std::sort(m.output_times.begin(), m.output_times.end());
    if (p.has("max_Time_s")) c.t_end = p.get_double("max_Time_s", 0) / m.time_unit_s;
    c.fsNa = {c.rho_floor, c.p_floor}; // unused (single fluid)
    // one fluid, no Mercury sources / window, the resistive profile is handed to ImplicitInduction edge by edge
    c.time_order = 1;
    c.steady = false;
    c.implicit_ideal = false;
    c.mg_levels = 0;
    c.chemistry = false;
    c.resistive = false;
    c.dipole = false;
    return m;
}

// ------------------------------------------------------------------------------------------------ construction
LunarSolver::LunarSolver(MPI_Comm comm, const LocalMesh &lm, const LunarParams &prm)
    : comm_(comm), lm_(lm), prm_(prm), cfg_(prm.cfg), geo_(compute_geometry(lm.mesh)), ex_(comm, lm), emf_asm_(lm, geo_, ex_),
      bc_(BoundaryInfo::build(lm, geo_, cfg_)), stencil_(lm, geo_, bc_), ind_(lm, geo_, ex_, cfg_), current_recon_(lm, geo_), active_(active_faces(lm.mesh.cx))
{
    MPI_Comm_rank(comm, &rank_);
    stencil_.set_rel_limit(cfg_.recon_rel_limit);
    fs_ = Prim{cfg_.fsH.rho, cfg_.u_inf.x, cfg_.u_inf.y, cfg_.u_inf.z, cfg_.fsH.p};
    // fluid/solid interface = lunar surface: absorbing (LunarZ3 BC_UH_Absorbing_).  n = outward normal of the fluid cell, i.e. into the Moon.
    ghost_ = [this](Id f, int s, const Prim &in, const Vec3 &n) -> Prim {
        const FaceKind k = bc_.face_kind[f];
        if (k == FaceKind::Inflow) return prm_.wave.active() ? prm_.wave.prim(geo_.face_center[f], t_bc_) : fs_; // solar wind (plane wave)
        if (k != FaceKind::Wall || !prm_.absorbing) return ghost_state(k, s, in, n, fs_);
        const double un = in.u * n.x + in.v * n.y + in.w * n.z;
        if (un >= 0) return in; // moving into the surface: zero gradient, the plasma is absorbed
        Prim g = in;            // moving away from the surface: reflect the normal component (the Moon emits nothing)
        g.u -= 2 * un * n.x; g.v -= 2 * un * n.y; g.w -= 2 * un * n.z;
        return g;
    };
    const CellComplex &cx = lm.mesh.cx;
    nptr_.assign(cx.n_nodes() + 1, 0);
    std::vector<std::pair<Id, Id>> pr;
    std::vector<Id> cn;
    for (Id c = 0; c < cx.n_cells(); ++c)
    {
        if (cx.cell_material[c] == kSolid) continue;
        cx.cell_nodes(c, cn);
        for (Id v : cn) pr.emplace_back(v, c);
    }
    for (auto &q : pr) ++nptr_[q.first + 1];
    for (Id v = 0; v < cx.n_nodes(); ++v) nptr_[v + 1] += nptr_[v];
    ncell_.resize(pr.size());
    std::vector<std::int64_t> fill(nptr_.begin(), nptr_.end() - 1);
    for (auto &q : pr) ncell_[fill[q.first]++] = q.second;
}

void LunarSolver::initialize()
{
    const CellComplex &cx = lm_.mesh.cx;
    const std::size_t nc = cx.n_cells();
    U_.assign(5 * nc, 0.0);
    W_.assign(5 * nc, 0.0);
    grad_.assign(15 * nc, 0.0);
    rhs_.assign(5 * nc, 0.0);
    const Prim solid{cfg_.solidState.rho, 0, 0, 0, cfg_.solidState.p};
    for (std::size_t c = 0; c < nc; ++c) to_cons(cx.cell_material[c] == kSolid ? solid : fs_, cfg_.sc.gamma, &U_[5 * c]);
    Phi_.assign(cx.n_faces(), 0.0); // induced field starts at zero, the IMF is the background
    if (!cfg_.init_fields.empty())
    {
        bool gotU = false, gotB = false;
        for (const auto &fr : io::read_fields(cfg_.init_fields))
        {
            if (fr.name == "_time" && !fr.values.empty()) time_ = fr.values[0];
            else if (fr.name == "U_H" && fr.dim == Dim::Cell && fr.ncomp == 5)
            {
                for (std::size_t c = 0; c < nc; ++c)
                    for (int m = 0; m < 5; ++m) U_[5 * c + m] = fr.values.at(S(cx.ent[3].gid[c]) * 5 + m);
                gotU = true;
            }
            else if (fr.name == "B" && fr.dim == Dim::Face)
            {
                for (Id f = 0; f < cx.n_faces(); ++f) Phi_[f] = fr.values.at(S(cx.ent[2].gid[f]));
                gotB = true;
            }
        }
        if (!gotU || !gotB) throw std::runtime_error("init_fields '" + cfg_.init_fields + "' lacks U_H or B");
    }
    // background: uniform IMF (no intrinsic lunar dipole)
    PhiAdd_.assign(cx.n_faces(), 0.0);
    for (Id f = 0; f < cx.n_faces(); ++f) PhiAdd_[f] = dot(cfg_.B_imf, geo_.face_area[f]);
    if (prm_.crustal)
    {
        // Remanent field: A.dl on every edge from the vector potential of the spherical-harmonic model, then the discrete curl d1,
        // so the background flux stays divergence free to round-off.  Edge values depend only on the two end nodes, hence are
        // identical on every rank holding the edge.
        std::ifstream in(prm_.crustal_file);
        if (!in) throw std::runtime_error("cannot open crustal field file " + prm_.crustal_file);
        CrustalField model;
        model.read(in, prm_.crustal_nmax, prm_.L, prm_.crustal_file);
        model.set_orientation(prm_.subsolar_lon_deg, prm_.subsolar_lat_deg);
        model.set_scale(prm_.crustal_scale);
        const double to_nd = 1e-9 / prm_.B; // nT -> B_ref
        std::vector<double> A(cx.n_edges(), 0.0);
        for (Id e = 0; e < cx.n_edges(); ++e)
        {
            Id a, b;
            cx.edge_nodes(e, a, b);
            const Vec3 &xa = lm_.mesh.x[a], &xb = lm_.mesh.x[b];
            A[e] = to_nd * model.edge_integral({xa.x, xa.y, xa.z}, {xb.x, xb.y, xb.z});
        }
        for (Id f = 0; f < cx.n_faces(); ++f)
            for (auto k = cx.f2e.begin(f); k < cx.f2e.end(f); ++k) PhiAdd_[f] += cx.f2e.sgn[k] * A[cx.f2e.idx[k]];
        if (rank_ == 0)
            std::printf("[Lunar crustal field] %s, degree <= %d (file R = %.1f km), scale %.3g, sub-solar point lon %.1f lat %.1f deg\n", prm_.crustal_file.c_str(), model.nmax(),
                        model.radius() * prm_.L * 1e-3, prm_.crustal_scale, prm_.subsolar_lon_deg, prm_.subsolar_lat_deg);
    }
    BaddCell_.assign(3 * nc, 0.0);
    const auto b = reconstruct_cell_vector(cx, geo_, PhiAdd_.data(), cx.n_cells());
    for (Id c = 0; c < cx.n_cells(); ++c) { BaddCell_[3 * S(c)] = b[c].x; BaddCell_[3 * S(c) + 1] = b[c].y; BaddCell_[3 * S(c) + 2] = b[c].z; }

    // resistivity of every edge that touches a solid cell (the surface edges included), from the radius of the edge midpoint.
    // The flag is decided by the owner (all cells of an owned edge are local) and copied to the aliases.
    eta_edge_.assign(cx.n_edges(), 0.0);
    std::vector<double> flag(cx.n_edges(), 0.0);
    for (Id e = 0; e < cx.n_edges(); ++e)
        for (auto k = geo_.ec_ptr[e]; k < geo_.ec_ptr[e + 1]; ++k)
            if (cx.cell_material[geo_.ec_cell[k]] == kSolid) flag[e] = 1.0;
    ex_.forward(Dim::Edge, flag.data(), 1);
    double eta_lo = 1e300, eta_hi = 0, n_res = 0;
    for (Id e = 0; e < cx.n_edges(); ++e)
    {
        if (flag[e] == 0.0) continue;
        eta_edge_[e] = prm_.sigma.eta_nd(norm(geo_.edge_mid[e]));
        if (e < cx.ent[1].n_owned) { eta_lo = std::min(eta_lo, eta_edge_[e]); eta_hi = std::max(eta_hi, eta_edge_[e]); n_res += 1; }
    }
    if (prm_.surface_eta_scale != 1.0)
    {
        // Controlled interface experiment: do not alter radial sigma or bulk eta.
        // Only the edge owner has every incident cell/face; distribute its choice.
        for (Id e = 0; e < cx.ent[1].n_owned; ++e)
            if (bc_.edge_mode[e] == 1) eta_edge_[e] *= prm_.surface_eta_scale;
        ex_.forward(Dim::Edge, eta_edge_.data());
        eta_lo = 1e300; eta_hi = 0;
        for (Id e = 0; e < cx.ent[1].n_owned; ++e)
            if (eta_edge_[e] > 0) { eta_lo = std::min(eta_lo, eta_edge_[e]); eta_hi = std::max(eta_hi, eta_edge_[e]); }
        if (rank_ == 0) std::printf("[Lunar diagnostic] surface-edge eta scale = %.9g; interior profile unchanged\n", prm_.surface_eta_scale);
    }
    if (prm_.resistive) ind_.set_edge_resistivity(eta_edge_, true); // full dual-geometry correction in the lunar interior
    ex_.allreduce(&eta_lo, 1, MPI_MIN);
    ex_.allreduce(&eta_hi, 1, MPI_MAX);
    ex_.allreduce(&n_res, 1, MPI_SUM);

    PhiTot_.assign(cx.n_faces(), 0.0);
    Bind_.assign(3 * nc, 0.0);
    Btot_.assign(3 * nc, 0.0);
    J_.assign(3 * nc, 0.0);
    ne_eff_.assign(nc, 0.0);
    dpe_.assign(3 * nc, 0.0);
    if (prm_.wave.active() && prm_.wave.auto_reference()) // reference plane = most upstream point of the domain
    {
        const Vec3 uh = (1.0 / norm(cfg_.u_inf)) * cfg_.u_inf;
        double smin = 1e300;
        for (Id v = 0; v < cx.n_nodes(); ++v) smin = std::min(smin, dot(lm_.mesh.x[v], uh));
        ex_.allreduce(&smin, 1, MPI_MIN);
        prm_.wave.set_reference(smin);
    }
    if (rank_ == 0)
    {
        const Scales &sc = cfg_.sc;
        if (prm_.wave.active()) std::printf("[Lunar] upstream plane wave: %s\n", prm_.wave.describe().c_str());
        std::printf("[Lunar] solar wind (nondim): rho=%.4g p=%.4g u=(%.4g %.4g %.4g) B_imf=(%.4g %.4g %.4g); L/U=%.4g s\n", fs_.rho, fs_.p, fs_.u, fs_.v, fs_.w,
                    cfg_.B_imf.x, cfg_.B_imf.y, cfg_.B_imf.z, prm_.L / prm_.U);
        const double cs = std::sqrt(sc.gamma * fs_.p / fs_.rho), va = std::sqrt(sc.inver_MA2 * dot(cfg_.B_imf, cfg_.B_imf) / fs_.rho), um = norm(cfg_.u_inf);
        std::printf("[Lunar] sound %.4g  Alfven %.4g  (M_s=%.2f  M_A=%.2f)  inver_MA2=%.4g hall_coef=%.4g pressure_coef=%.4g  rho_floor=%.3g\n", cs, va, um / cs,
                    va > 0 ? um / va : 0.0, sc.inver_MA2, sc.hall_coef, sc.pressure_coef, cfg_.rho_floor);
        std::printf("[Lunar] interior: %s, %.0f resistive edges, eta_nd in [%.3g, %.3g], cap %.3g (= sigma %.3g S/m), surface %s\n",
                    prm_.resistive ? "resistive" : "perfect conductor (lunar_resistive 0)", n_res, eta_lo, eta_hi, prm_.sigma.eta_cap, prm_.sigma.sigma_floor(),
                    prm_.absorbing ? "absorbing" : "slip wall");
        for (double r : {0.0, 0.02, 0.3, 0.6, 0.8, 0.84, 0.85, 0.9, 0.97, 1.0})
            std::printf("         r=%.2f  sigma=%.4e S/m  eta_nd=%.4e\n", r, prm_.sigma.sigma_at(r), prm_.sigma.eta_nd(r));
    }
    initialized_ = true;
    prepare();
}

// ------------------------------------------------------------------------------------------------ derived fields
void LunarSolver::prepare()
{
    const CellComplex &cx = lm_.mesh.cx;
    const std::size_t nc = cx.n_cells();
    ex_.forward(Dim::Cell, U_.data(), 5);
    ex_.forward(Dim::Face, Phi_.data(), 1);
    for (std::size_t c = 0; c < nc; ++c)
    {
        const Prim w = to_prim(&U_[5 * c], cfg_.sc.gamma, cfg_.rho_floor, cfg_.p_floor);
        double *o = &W_[5 * c];
        o[0] = w.rho; o[1] = w.u; o[2] = w.v; o[3] = w.w; o[4] = w.p;
        if (cx.cell_material[c] == kSolid) { o[1] = o[2] = o[3] = 0.0; } // the Moon does not move
        ne_eff_[c] = cx.cell_material[c] == kFluid ? cfg_.sc.numinfo(w.rho, 0.0).ne_eff : 0.0;
    }
    const auto bi = reconstruct_cell_vector(cx, geo_, Phi_.data(), cx.n_cells());
    for (std::size_t c = 0; c < nc; ++c)
    {
        const double b[3] = {bi[c].x, bi[c].y, bi[c].z};
        for (int a = 0; a < 3; ++a) { Bind_[3 * c + a] = b[a]; Btot_[3 * c + a] = b[a] + BaddCell_[3 * c + a]; }
    }
    for (Id f = 0; f < cx.n_faces(); ++f) PhiTot_[f] = Phi_[f] + PhiAdd_[f];
    current_recon_.apply(ex_, Bind_.data(), J_.data());
    // grad p_e (p_e = p of the single fluid, as LunarZ3) by Gauss' theorem with face-averaged pressure
    std::fill(dpe_.begin(), dpe_.end(), 0.0);
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
    {
        if (cx.cell_material[c] == kSolid) continue;
        Vec3 sum;
        for (auto k = cx.c2f.begin(c); k < cx.c2f.end(c); ++k)
        {
            const Id f = cx.c2f.idx[k];
            double pf = W_[5 * S(c) + 4];
            if (cx.f2c.count(f) == 2)
            {
                const Id o = cx.f2c.idx[cx.f2c.begin(f)] == c ? cx.f2c.idx[cx.f2c.begin(f) + 1] : cx.f2c.idx[cx.f2c.begin(f)];
                if (cx.cell_material[o] == kFluid) pf = 0.5 * (pf + W_[5 * S(o) + 4]);
            }
            sum += (pf * static_cast<double>(cx.c2f.sgn[k])) * geo_.face_area[f];
        }
        const double iv = 1.0 / geo_.cell_volume[c];
        dpe_[3 * S(c)] = sum.x * iv; dpe_[3 * S(c) + 1] = sum.y * iv; dpe_[3 * S(c) + 2] = sum.z * iv;
    }
}

// ------------------------------------------------------------------------------------------------ time step: cfl V / sum_f (|u.n| + c_fast) A
double LunarSolver::local_dt_() const
{
    const CellComplex &cx = lm_.mesh.cx;
    double dt = 1e300;
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
    {
        if (cx.cell_material[c] == kSolid) continue;
        const double *w = &W_[5 * S(c)];
        const double rho = std::max(w[0], cfg_.rho_floor);
        const double cs2 = cfg_.sc.gamma * w[4] / rho;
        const Vec3 b(Btot_[3 * S(c)], Btot_[3 * S(c) + 1], Btot_[3 * S(c) + 2]);
        const double va2 = cfg_.sc.inver_MA2 * dot(b, b) / rho;
        double den = 0;
        for (auto k = cx.c2f.begin(c); k < cx.c2f.end(c); ++k)
        {
            const Id f = cx.c2f.idx[k];
            const double A = geo_.face_area_mag[f];
            const Vec3 n = (1.0 / A) * geo_.face_area[f];
            const double bn = dot(b, n), van2 = cfg_.sc.inver_MA2 * bn * bn / rho;
            const double sum = cs2 + va2;
            const double cf = std::sqrt(0.5 * (sum + std::sqrt(std::max(0.0, sum * sum - 4.0 * cs2 * van2))));
            den += (std::abs(w[1] * n.x + w[2] * n.y + w[3] * n.z) + cf) * A;
        }
        if (den > 0) dt = std::min(dt, cfg_.cfl * geo_.cell_volume[c] / den);
    }
    return dt;
}

// ------------------------------------------------------------------------------------------------ fluid: flux + Lorentz + ambipolar force
void LunarSolver::fluid_rhs_()
{
    if (cfg_.second_order)
    {
        stencil_.limited_gradients(lm_, geo_, bc_, W_.data(), 0, fs_, true, grad_.data(), &ghost_);
        ex_.forward(Dim::Cell, grad_.data(), 15);
    }
    else
        std::fill(grad_.begin(), grad_.end(), 0.0);
    fluid_flux_rhs(lm_, geo_, bc_, cfg_, 0, fs_, W_.data(), grad_.data(), rhs_.data(), &ghost_);
}

void LunarSolver::ambipolar_emf_(double *E) const
{
    const CellComplex &cx = lm_.mesh.cx;
    std::vector<double> pn(cx.n_nodes(), 0.0);
    std::vector<char> have(cx.n_nodes(), 0);
    auto node_p = [&](Id v) {
        if (have[v]) return pn[v];
        have[v] = 1;
        double s = 0, w = 0;
        for (auto k = nptr_[v]; k < nptr_[v + 1]; ++k) { s += geo_.cell_volume[ncell_[k]] * W_[5 * S(ncell_[k]) + 4]; w += geo_.cell_volume[ncell_[k]]; }
        return pn[v] = w > 0 ? s / w : 0.0;
    };
    for (Id e = 0; e < cx.ent[1].n_owned; ++e)
    {
        double rho = 0, wsum = 0;
        for (auto k = geo_.ec_ptr[e]; k < geo_.ec_ptr[e + 1]; ++k)
        {
            const Id c = geo_.ec_cell[k];
            if (cx.cell_material[c] == kSolid) continue;
            rho += geo_.ec_weight[k] * W_[5 * S(c)];
            wsum += geo_.ec_weight[k];
        }
        if (wsum <= 0) continue;
        Id a, b;
        cx.edge_nodes(e, a, b);
        if (nptr_[a + 1] == nptr_[a] || nptr_[b + 1] == nptr_[b]) continue;
        E[e] -= cfg_.sc.pressure_coef * (node_p(b) - node_p(a)) / cfg_.sc.numinfo(rho / wsum, 0.0).ne_eff;
    }
}

void LunarSolver::explicit_emf_(std::vector<double> &E)
{
    const CellComplex &cx = lm_.mesh.cx;
    E.assign(cx.n_edges(), 0.0);
    std::vector<double> u(3 * S(cx.n_cells()), 0.0);
    for (Id c = 0; c < cx.n_cells(); ++c)
        for (int a = 0; a < 3; ++a) u[3 * S(c) + a] = W_[5 * S(c) + 1 + a]; // zero in the solid (prepare)
    emf_asm_.begin(E.data());
    IdealInputs in;
    in.u_cell = u.data();
    in.B_cell_tot = Btot_.data();
    in.B_cell_ind = Bind_.data();
    in.phi_tot = PhiTot_.data();
    in.phi_ind = Phi_.data();
    add_ideal_emf(lm_, geo_, in, cfg_.ideal, E.data());
    if (cfg_.ambipolar) ambipolar_emf_(E.data());
    const Vec3 E_inf = -1.0 * cross(cfg_.u_inf, cfg_.B_imf);
    for (Id e = 0; e < cx.ent[1].n_owned; ++e)
    {
        if (bc_.edge_mode[e] == 1) E[e] = 0.0;                                // lunar surface: decided by the resistive layer (implicit eta J)
        else if (bc_.edge_mode[e] == 2)                                       // solar-wind convective field (plane wave: B at the edge midpoint)
            E[e] = prm_.wave.active() ? dot(-1.0 * cross(cfg_.u_inf, prm_.wave.state(geo_.edge_mid[e], t_bc_).B), geo_.edge_vec[e])
                                      : dot(E_inf, geo_.edge_vec[e]);
    }
    emf_asm_.finish(E.data());
}

// Density floor of LunarZ3 (ApplyDensityFloor_): a cell below the floor gets the floor density with its velocity and thermal pressure kept.
long LunarSolver::floors_()
{
    const CellComplex &cx = lm_.mesh.cx;
    const double gm1 = cfg_.sc.gamma - 1.0, rf = cfg_.rho_floor, pf = cfg_.p_floor;
    long n = 0;
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
    {
        if (cx.cell_material[c] == kSolid) continue;
        double *u = &U_[5 * S(c)];
        const bool finite = std::isfinite(u[0]) && std::isfinite(u[1]) && std::isfinite(u[2]) && std::isfinite(u[3]) && std::isfinite(u[4]);
        if (finite && u[0] >= rf)
        {
            const double ke = 0.5 * (u[1] * u[1] + u[2] * u[2] + u[3] * u[3]) / u[0];
            if (gm1 * (u[4] - ke) < pf) u[4] = ke + pf / gm1;
            continue;
        }
        ++n;
        if (finite && u[0] > 0)
        {
            const Vec3 v(u[1] / u[0], u[2] / u[0], u[3] / u[0]);
            const double eint = std::max(u[4] - 0.5 * u[0] * dot(v, v), pf / gm1);
            u[0] = rf; u[1] = rf * v.x; u[2] = rf * v.y; u[3] = rf * v.z;
            u[4] = eint + 0.5 * rf * dot(v, v);
        }
        else
            to_cons(Prim{rf, 0, 0, 0, pf}, cfg_.sc.gamma, u);
    }
    return n;
}

// ------------------------------------------------------------------------------------------------ one step
double LunarSolver::step(double dt_max)
{
    if (!initialized_) throw std::logic_error("LunarSolver::step before initialize()");
    const CellComplex &cx = lm_.mesh.cx;
    prepare();
    double dt = local_dt_();
    ex_.allreduce(&dt, 1, MPI_MIN);
    dt = std::min(dt, dt_max);
    if (!std::isfinite(dt) || dt <= 0) throw std::runtime_error("LunarSolver: invalid time step");
    t_bc_ = time_; // forward Euler: boundary data at t^n
    fluid_rhs_();
    // explicit sources (owned fluid cells): Lorentz force w inver_MA2 J x B, ambipolar - w grad p_e; work with the mid-point velocity
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
    {
        if (cx.cell_material[c] == kSolid) continue;
        const std::size_t i = S(c);
        const double rho = W_[5 * i];
        const double w = cfg_.sc.numinfo(rho, 0.0).wH;
        Vec3 f;
        if (cfg_.lorentz_force) f += (w * cfg_.sc.inver_MA2) * cross(Vec3(J_[3 * i], J_[3 * i + 1], J_[3 * i + 2]), Vec3(Btot_[3 * i], Btot_[3 * i + 1], Btot_[3 * i + 2]));
        if (cfg_.ambipolar) f -= w * Vec3(dpe_[3 * i], dpe_[3 * i + 1], dpe_[3 * i + 2]);
        double *r = &rhs_[5 * i];
        r[1] += f.x; r[2] += f.y; r[3] += f.z;
        r[4] += dot(f, Vec3(W_[5 * i + 1], W_[5 * i + 2], W_[5 * i + 3])) + (rho > 1e-30 ? 0.5 * dt * dot(f, f) / rho : 0.0);
    }
    std::vector<double> E;
    explicit_emf_(E);
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
    {
        if (cx.cell_material[c] == kSolid) continue;
        for (int m = 0; m < 5; ++m) U_[5 * S(c) + m] += dt * rhs_[5 * S(c) + m];
    }
    if (ind_.active()) // Hall (fluid) + interior resistivity, implicit in Phi^{n+1}; inflow edges are Dirichlet (and the surface if the Moon is a perfect conductor)
    {
        ind_.set_frozen_state(Btot_.data(), ne_eff_.data());
        std::vector<char> dir(cx.n_edges(), 0);
        for (Id e = 0; e < cx.n_edges(); ++e) dir[e] = bc_.edge_mode[e] == 2 || (bc_.edge_mode[e] == 1 && !prm_.resistive);
        std::vector<double> Eimp = E;
        double res = 0;
        gmres_total_ += ind_.solve(Phi_.data(), E.data(), dir, dt, Eimp.data(), &res);
        gmres_res_max_ = std::max(gmres_res_max_, res);
        E.swap(Eimp);
    }
    faraday_update(cx, active_, E.data(), Phi_.data(), dt);
    floors_last_ += floors_();
    time_ += dt;
    ++nstep_;
    return dt;
}

// ------------------------------------------------------------------------------------------------ diagnostics, output
LunarSolver::Diag LunarSolver::diagnostics()
{
    const CellComplex &cx = lm_.mesh.cx;
    prepare();
    Diag d;
    d.time = time_; d.step = nstep_;
    double mx[5] = {mhd::div_b(cx, Phi_.data(), PhiAdd_.data()).max_rel, -1e300, -1e300, -1e300, 0}; // divB, rho_max, u_max, b_max
    double mn[2] = {1e300, 1e300}, sum[2] = {0, double(floors_last_)};
    for (Id c = 0; c < cx.ent[3].n_owned; ++c)
    {
        if (cx.cell_material[c] == kSolid) continue;
        const double *w = &W_[5 * S(c)];
        sum[0] += U_[5 * S(c)] * geo_.cell_volume[c];
        mn[0] = std::min(mn[0], w[0]); mn[1] = std::min(mn[1], w[4]);
        mx[1] = std::max(mx[1], w[0]);
        mx[2] = std::max(mx[2], std::sqrt(w[1] * w[1] + w[2] * w[2] + w[3] * w[3]));
        mx[3] = std::max(mx[3], norm(Vec3(Btot_[3 * S(c)], Btot_[3 * S(c) + 1], Btot_[3 * S(c) + 2])));
    }
    mx[4] = gmres_res_max_;
    double gmx[5], gmn[2], gs[2];
    MPI_Allreduce(mx, gmx, 5, MPI_DOUBLE, MPI_MAX, comm_);
    MPI_Allreduce(mn, gmn, 2, MPI_DOUBLE, MPI_MIN, comm_);
    MPI_Allreduce(sum, gs, 2, MPI_DOUBLE, MPI_SUM, comm_);
    d.div_b = gmx[0]; d.rho_max = gmx[1]; d.u_max = gmx[2]; d.b_max = gmx[3]; d.gmres_res = gmx[4];
    d.rho_min = gmn[0]; d.p_min = gmn[1]; d.mass = gs[0]; d.n_floor = static_cast<long>(gs[1]);
    if (nstep_ > step_last_) d.gmres_it = double(gmres_total_ - gmres_last_) / double(nstep_ - step_last_);
    gmres_last_ = gmres_total_; step_last_ = nstep_; gmres_res_max_ = 0; floors_last_ = 0;
    return d;
}

void LunarSolver::log_(const Diag &d) const
{
    if (rank_ != 0) return;
    std::printf("step %7ld  t=%.6e (%.2f s)  dt=%.3e  divB=%.2e  rho=[%.3e, %.3e]  min(p)=%.3e  |u|max=%.3e  |B|max=%.3e  mass=%.8e  floored=%ld  gmres_it=%.1f gmres_res=%.1e\n",
                d.step, d.time, d.time * prm_.time_unit_s, d.dt, d.div_b, d.rho_min, d.rho_max, d.p_min, d.u_max, d.b_max, d.mass, d.n_floor, d.gmres_it, d.gmres_res);
    std::fflush(stdout);
}

void LunarSolver::run()
{
    if (!initialized_) initialize();
    make_dir(cfg_.output_dir);
    log_(diagnostics());
    if (cfg_.write_vtk) write_vtk();
    double dt = 0;
    std::size_t next_out = 0; // output_times: the step is shortened to land on them
    while (next_out < prm_.output_times.size() && prm_.output_times[next_out] <= time_ * (1.0 + 1e-12)) ++next_out;
    while (time_ < cfg_.t_end * (1.0 - 1e-12) && nstep_ < cfg_.max_steps)
    {
        double lim = cfg_.t_end - time_;
        if (next_out < prm_.output_times.size()) lim = std::min(lim, prm_.output_times[next_out] - time_);
        dt = step(lim);
        if (next_out < prm_.output_times.size() && time_ >= prm_.output_times[next_out] * (1.0 - 1e-12))
        {
            Diag d = diagnostics(); d.dt = dt; log_(d);
            if (cfg_.write_vtk) write_vtk();
            char fn[64];
            std::snprintf(fn, sizeof fn, "/fields_t%09.3fs.unsb", time_ * prm_.time_unit_s);
            write_global_fields(cfg_.output_dir + fn);
            ++next_out;
        }
        if (cfg_.log_every > 0 && nstep_ % cfg_.log_every == 0) { Diag d = diagnostics(); d.dt = dt; log_(d); }
        if (cfg_.output_every > 0 && nstep_ % cfg_.output_every == 0 && nstep_ >= cfg_.output_start && cfg_.write_vtk) write_vtk();
        if (cfg_.restart_every > 0 && nstep_ % cfg_.restart_every == 0) write_global_fields(cfg_.output_dir + "/fields_final.unsb");
    }
    Diag d = diagnostics();
    d.dt = dt;
    log_(d);
    if (cfg_.write_vtk) write_vtk();
    if (cfg_.write_fields) write_global_fields(cfg_.output_dir + "/fields_final.unsb");
    if (rank_ == 0) std::printf("LunarUns finished normally (%ld steps, t = %.6e)\n", nstep_, time_);
}

void LunarSolver::write_vtk()
{
    prepare();
    const CellComplex &cx = lm_.mesh.cx;
    const Id n = cx.ent[3].n_owned;
    std::vector<io::VtkField> f = {{"rho", 1, {}},       {"p", 1, {}}, {"T_K", 1, {}}, {"u", 3, {}}, {"B_induced", 3, {}}, {"B_total", 3, {}},
                                   {"J", 3, {}},         {"material", 1, {}}, {"sigma_S_m", 1, {}}, {"eta_nd", 1, {}},
                                   {"n_cc", 1, {}},      {"u_kms", 3, {}},     {"B_nT", 3, {}},       {"J_nA_m2", 3, {}}};
    const double n_cc = prm_.n * 1e-6 * cfg_.sc.M_ref / cfg_.sc.M_H, u_kms = prm_.U * 1e-3, b_nT = prm_.B * 1e9, j_nA = prm_.B / (prm_.mu0 * prm_.L) * 1e9;
    for (Id c = 0; c < n; ++c)
    {
        const std::size_t i = S(c);
        const bool solid = cx.cell_material[c] == kSolid;
        const double r = norm(geo_.cell_center[c]);
        f[0].values.push_back(solid ? 0.0 : W_[5 * i]);
        f[1].values.push_back(solid ? 0.0 : W_[5 * i + 4]);
        f[2].values.push_back(solid ? 0.0 : W_[5 * i + 4] / (W_[5 * i] * cfg_.sc.state_coeff_H) * prm_.T);
        for (int a = 0; a < 3; ++a)
        {
            f[3].values.push_back(W_[5 * i + 1 + a]);
            f[4].values.push_back(Bind_[3 * i + a]);
            f[5].values.push_back(Btot_[3 * i + a]);
            f[6].values.push_back(J_[3 * i + a]);
        }
        f[7].values.push_back(cx.cell_material[c]);
        f[8].values.push_back(solid ? prm_.sigma.sigma_at(r) : 0.0);
        f[9].values.push_back(solid ? prm_.sigma.eta_nd(r) : 0.0);
        f[10].values.push_back(solid ? 0.0 : W_[5 * i] * n_cc);
        for (int a = 0; a < 3; ++a)
        {
            f[11].values.push_back(W_[5 * i + 1 + a] * u_kms);
            f[12].values.push_back(Btot_[3 * i + a] * b_nT);
            f[13].values.push_back(J_[3 * i + a] * j_nA);
        }
    }
    char base[64];
    std::snprintf(base, sizeof base, "sol_%07ld", nstep_);
    char piece[512];
    std::snprintf(piece, sizeof piece, "%s/%s_r%05d.vtu", cfg_.output_dir.c_str(), base, rank_);
    make_dir(cfg_.output_dir);
    io::write_vtu(piece, lm_.mesh, n, f);
    MPI_Barrier(comm_);
    if (rank_ == 0)
    {
        std::vector<std::string> pieces;
        for (int r = 0; r < lm_.nranks; ++r)
        {
            char b[96];
            std::snprintf(b, sizeof b, "%s_r%05d.vtu", base, r);
            pieces.push_back(b);
        }
        std::vector<io::VtkField> proto;
        for (const auto &x : f) proto.push_back({x.name, x.ncomp, {}});
        io::write_pvtu(cfg_.output_dir + "/" + base + ".pvtu", pieces, proto);
        pvd_.emplace_back(time_, std::string(base) + ".pvtu");
        io::write_pvd(cfg_.output_dir + "/solution.pvd", pvd_);
    }
}

void LunarSolver::write_global_fields(const std::string &path)
{
    prepare();
    const CellComplex &cx = lm_.mesh.cx;
    const std::size_t nc = cx.n_cells();
    std::vector<double> rho(nc), p(nc);
    for (std::size_t c = 0; c < nc; ++c) { rho[c] = W_[5 * c]; p[c] = W_[5 * c + 4]; }
    struct Item { const char *name; Dim dim; int ncomp; const double *v; };
    const Item items[] = {{"U_H", Dim::Cell, 5, U_.data()}, {"B", Dim::Face, 1, Phi_.data()},      {"rho", Dim::Cell, 1, rho.data()},
                          {"p", Dim::Cell, 1, p.data()},     {"B_cell", Dim::Cell, 3, Btot_.data()}, {"J_cell", Dim::Cell, 3, J_.data()}};
    std::vector<io::FieldRecord> out;
    for (const Item &it : items)
    {
        auto g = gather_entities(comm_, cx.ent[di(it.dim)], it.v, it.ncomp);
        if (rank_ == 0) out.push_back({it.name, it.dim, it.ncomp, std::move(g)});
    }
    if (rank_ == 0)
    {
        out.push_back({"_time", Dim::Node, 1, {time_}});
        io::write_fields(path, 0, out); // 0: the global topology hash is not available on a sub-complex
        std::printf("wrote %s (t = %.6e)\n", path.c_str(), time_);
    }
}
} // namespace lunar
