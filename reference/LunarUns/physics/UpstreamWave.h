#pragma once
// Time-dependent solar wind as a PLANE WAVE carried by the flow (Lunar branch).
//
// The upstream state is a function of the phase  tau(x, t) = t - t0 - d(x) / |u|,   d(x) = (x - x_ref) . u/|u|
// (distance downstream of a reference plane normal to the solar-wind velocity u).  The plane through x_ref is where the change starts at t0;
// every later plane receives it after the convection time d/|u|, so the front stays planar whatever the shape of the outer boundary.
// The state is imposed only where information enters the domain: the ghost state of the inflow faces and the inflow-edge EMF
// E = -u x B(tau) (edge midpoint).  The background field B_add stays the initial IMF; the new field enters as induced flux through the
// boundary EMF (B -= dt d1 E), so div B is unaffected and the interior of the Moon only sees it through the physics.
// The velocity u is constant (it sets the phase speed); density, temperature and IMF follow
//     S(tau) = S1 + w(tau) (S2 - S1)          (S1 = initial solar wind, S2 = sw2_* keys)
//   step   w = H(tau)                         Heaviside
//   ramp   w = clamp(tau / duration, 0, 1)    linear
//   smooth w = (1 - cos(pi clamp(tau / duration, 0, 1))) / 2
//   sine   w = sin(2 pi tau / period) for tau > 0, else 0   (oscillation of amplitude S2 - S1 about S1)
//   table  S(tau) piecewise linear from a file  "tau_s n_cc T_K Bx_nT By_nT Bz_nT" per line (# comments); S1 before the first row, last row after
// Times in the input are in seconds (t0 from the start of the run, absolute: restarts continue consistently).
#include <string>
#include <vector>

#include "physics/Euler.h"
#include "uns/core/Params.h"
#include "uns/core/Types.h"

namespace lunar
{
struct UpstreamState
{
    double rho = 1, p = 1;
    uns::Vec3 B;
};

class UpstreamWave
{
public:
    enum class Mode { None, Step, Ramp, Smooth, Sine, Table };
    // base: initial solar wind (nondimensional); the conversion factors come from the scales of the run (n [cm^-3] = n_cc_per_rho rho_nd)
    static UpstreamWave from_params(const uns::Params &p, const UpstreamState &base, const uns::Vec3 &u, double time_unit_s, double n_cc_per_rho,
                                    double p_per_rho_T, double b_per_nT);   // p_nd = p_per_rho_T * rho_nd * T_K,  B_nd = b_per_nT * B[nT]
    bool active() const { return mode_ != Mode::None; }
    Mode mode() const { return mode_; }
    // reference plane: x_ref . u_hat = s_ref;  set_reference fixes it (auto: most upstream point of the domain, see LunarSolver)
    bool auto_reference() const { return auto_ref_; }
    void set_reference(double s_ref) { s_ref_ = s_ref; auto_ref_ = false; }
    double reference() const { return s_ref_; }
    double phase(const uns::Vec3 &x, double t) const;                  // tau (nondimensional time)
    UpstreamState state(const uns::Vec3 &x, double t) const;           // upstream state at x, t
    mhd::Prim prim(const uns::Vec3 &x, double t) const;                // as fluid ghost state (velocity = u)
    std::string describe() const;
    // Read-only parameters for the CUDA adapter (gpu/lunar_export.cpp)
    struct Raw
    {
        int mode;
        double t0, dur, period, s_ref, speed;
        uns::Vec3 u, uhat;
        UpstreamState s1, s2;
        const std::vector<double> &tt;
        const std::vector<UpstreamState> &ts;
    };
    Raw raw() const { return {static_cast<int>(mode_), t0_, dur_, period_, s_ref_, speed_, u_, uhat_, s1_, s2_, tt_, ts_}; }
private:
    UpstreamState at_phase_(double tau) const;
    Mode mode_ = Mode::None;
    UpstreamState s1_, s2_;
    uns::Vec3 u_, uhat_;
    double speed_ = 1, t0_ = 0, dur_ = 0, period_ = 1, s_ref_ = 0, tu_ = 1;
    bool auto_ref_ = true;
    std::vector<double> tt_;                 // table: phases (nondimensional)
    std::vector<UpstreamState> ts_;          // table: states
};
} // namespace lunar
