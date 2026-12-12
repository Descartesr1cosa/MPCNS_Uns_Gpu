#pragma once
// Radial electrical conductivity of the lunar interior and the nondimensional magnetic diffusivity used by the induction solve.
//
//   table   (r_i, sigma_i), r in lunar radii, sigma in S/m, r ascending (physics.txt: lunar_sigma_r, lunar_sigma_S_m)
//   sigma(r)  r <= r_0           : sigma_0                       (constant below the deepest point of the table)
//             segment [r_i, r_i+1] with r_i+1 <= log_r_max and both sigma > 0 : linear in log(sigma)   (log-space interpolation)
//             any other segment  : linear in sigma               (e.g. 0.85 -> 0.97 R down to sigma = 0, where log interpolation is undefined)
//             r >= r_last        : sigma_last                    (0 = insulating crust up to the surface)
//   eta_nd(r) = min( eta_cap , 1 / (mu0 sigma(r) U_ref L_ref) )   magnetic diffusivity / (U_ref L_ref); sigma = 0 -> eta_cap
// The cap stands in for the insulator: the diffusion time of the capped layer must stay short against the flow time (see docs/Lunar.md).
#include <string>
#include <vector>

#include "uns/core/Params.h"

namespace lunar
{
struct ConductivityProfile
{
    std::vector<double> r, sigma;
    double log_r_max = 0.85;
    double eta_cap = 1000.0;           // = sigma_floor 1.15e-9 S/m with the default scales (converged to ~3 % in the crust field, docs/Lunar.md)
    double mu0_UL = 1.0;               // mu0 U_ref L_ref  [m^2/s per (S/m)^-1]: eta_nd = 1 / (mu0_UL sigma)

    double sigma_at(double radius) const;
    double eta_nd(double radius) const;
    double sigma_floor() const { return 1.0 / (mu0_UL * eta_cap); } // conductivity at which the cap takes over [S/m]
    static ConductivityProfile from_params(const uns::Params &p, double mu0, double U_ref, double L_ref);
};
} // namespace lunar
