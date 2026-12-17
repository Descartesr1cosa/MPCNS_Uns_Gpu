#pragma once
// Lunar branch: single-fluid (H+) Hall-MHD around the Moon with a resistive lunar interior, on the signed cell complex.
// Physics of the structured-grid LunarZ3 (MPCNS_Mercury branch Z3_Lunar) plus the interior conductivity profile (see LunarUns/docs/Lunar.md).
//
//   mesh       cubed sphere with a solid core cube (no inner hole): solid r < 1 (lunar interior), fluid r > 1 out to the ellipsoid
//   fluid      one five-equation Euler fluid (H+), Rusanov flux, first order or limited MUSCL; density floor (fraction of the solar wind)
//   sources    Lorentz force  inver_MA2 w (J x B)  and ambipolar force  - w grad p_e   (w = n / n_e,eff, p_e = p), no ion gyration (one ion)
//   surface    absorbing: plasma moving into the Moon leaves the domain (ghost = copy), plasma moving away is reflected (no emission)
//   induction  Phi (induced face flux), B_add = uniform IMF;  E = ideal UCT + ambipolar (explicit) and, implicit in Phi^{n+1} (GMRES, E unknown):
//              Hall (fluid, radial taper r_min..r_max) + interior resistivity eta(r) from the conductivity table (all edges touching a solid cell).
//              The surface edges carry E = eta J (their explicit value is 0, the resistive layer decides it); B -= dt d1(E) only, div B at round-off
//   outer      farfield: inflow = solar wind, E = -u x B_imf;  outflow = zero gradient.  The inflow state may vary in time as a plane wave
//              carried by the flow (physics/UpstreamWave: step / ramp / smooth / sine / table), applied to the inflow ghost state and inflow-edge EMF
//   time       forward Euler fluid + semi-implicit induction (time_order = 1), CFL on the fast magnetosonic speed
#include <mpi.h>

#include <string>
#include <vector>

#include "boundary/BoundaryInfo.h"
#include "config/Config.h"
#include "fluid/FluxRHS.h"
#include "fluid/Reconstruction.h"
#include "induction/EdgeEMF.h"
#include "induction/IdealEMF.h"
#include "induction/ImplicitInduction.h"
#include "physics/Conductivity.h"
#include "physics/CrustalField.h"
#include "physics/UpstreamWave.h"
#include "uns/comm/Exchanger.h"
#include "uns/core/Params.h"
#include "uns/geometry/Geometry.h"
#include "uns/parallel/LocalMesh.h"

namespace lunar
{
using namespace mhd;

struct LunarParams
{
    Config cfg;                     // shared configuration (numerics, run control, Hall taper, boundaries, scales)
    double mu0 = 1.256637061e-6;
    double U = 4e5, L = 1.7374e6, n = 5e6, B = 1e-9, T = 1.5e5;   // reference scales (SI)
    double sw_n_cc = 5, sw_T_K = 1.5e5;
    uns::Vec3 sw_u_kms{-400, 0, 0}, sw_B_nT{0, 0, 2};
    double rho_floor_frac = 1e-3;   // density floor = fraction of the solar-wind density (LunarZ3: 1e-3)
    bool resistive = true;          // resistive interior; 0 = perfectly conducting Moon (surface E = 0)
    bool absorbing = true;          // absorbing surface; 0 = slip wall
    double surface_eta_scale = 1.0; // diagnostic only: scale resistivity on solid/fluid surface edges, without changing the interior profile
    ConductivityProfile sigma;
    // lunar remanent (crustal) field added to the static background: spherical-harmonic model, see physics/CrustalField.h
    bool crustal = false;
    std::string crustal_file;
    int crustal_nmax = 60;
    double crustal_scale = 1.0;                  // multiplies the model (diagnostic; 1 = as published)
    double subsolar_lon_deg = 0.0, subsolar_lat_deg = 0.0;   // Moon-fixed longitude / latitude of the sub-solar point
    UpstreamWave wave;              // time-dependent solar wind as a plane wave (sw_wave = none: steady)
    double time_unit_s = 4.3435;    // L_ref / U_ref
    std::vector<double> output_times; // nondimensional times with a ParaView dump + fields file (output_times_s)
    static LunarParams from_params(const uns::Params &p);
};

class LunarSolver
{
public:
    LunarSolver(MPI_Comm comm, const uns::LocalMesh &lm, const LunarParams &prm);
    void initialize();              // collective: free stream (or init_fields), IMF background, resistivity of the edges
    void run();                     // time loop until max_Time / max_Nstep with logging and output
    double step(double dt_max);     // one step; returns the dt used

    struct Diag
    {
        double time = 0, dt = 0, div_b = 0, mass = 0, rho_min = 0, rho_max = 0, p_min = 0, u_max = 0, b_max = 0, gmres_it = 0, gmres_res = 0;
        long step = 0, n_floor = 0;
    };
    Diag diagnostics();             // collective
    void write_vtk();               // collective
    void write_global_fields(const std::string &path); // collective (rank 0 writes)
    const UpstreamWave &wave() const { return prm_.wave; }

    const std::vector<double> &U() const { return U_; }
    std::vector<double> &U_mutable() { return U_; }
    const std::vector<double> &phi() const { return Phi_; }
    const std::vector<double> &phi_add() const { return PhiAdd_; }
    const std::vector<double> &eta_edge() const { return eta_edge_; }
    const std::vector<double> &B_total_cell() const { return Btot_; }
    const uns::Geometry &geometry() const { return geo_; }
    double time() const { return time_; }
    long steps() const { return nstep_; }
    void prepare();                 // halo exchange + derived fields (collective)

private:
    double local_dt_() const;
    void fluid_rhs_();
    void explicit_emf_(std::vector<double> &E);
    void ambipolar_emf_(double *E) const;
    long floors_();
    void log_(const Diag &d) const;

    MPI_Comm comm_;
    int rank_ = 0;
    const uns::LocalMesh &lm_;
    LunarParams prm_;
    Config cfg_;
    uns::Geometry geo_;
    uns::comm::Exchanger ex_;
    EdgeEMF emf_asm_;
    BoundaryInfo bc_;
    Stencil stencil_;
    ImplicitInduction ind_;
    CellCurrent current_recon_;
    std::vector<char> active_;
    Prim fs_;
    GhostFn ghost_;

    std::vector<double> U_, W_, grad_, rhs_;
    std::vector<double> Phi_, PhiAdd_, PhiTot_, BaddCell_, Bind_, Btot_, J_, ne_eff_, dpe_;
    std::vector<double> eta_edge_;  // nondimensional diffusivity per local edge (0 = no resistive coupling)
    std::vector<std::int64_t> nptr_; // node -> fluid cells (nodal pressure of the ambipolar EMF)
    std::vector<uns::Id> ncell_;
    double time_ = 0, t_bc_ = 0;     // t_bc_: time of the boundary data used by the current stage
    long nstep_ = 0, gmres_total_ = 0, gmres_last_ = 0, step_last_ = 0, floors_last_ = 0;
    double gmres_res_max_ = 0;
    bool initialized_ = false;
    std::vector<std::pair<double, std::string>> pvd_;
};
} // namespace lunar
