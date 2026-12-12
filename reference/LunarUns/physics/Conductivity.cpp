#include "physics/Conductivity.h"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace lunar
{
double ConductivityProfile::sigma_at(double x) const
{
    if (r.empty()) return 0.0;
    if (x <= r.front()) return sigma.front();
    if (x >= r.back()) return sigma.back();
    const std::size_t i = static_cast<std::size_t>(std::upper_bound(r.begin(), r.end(), x) - r.begin()) - 1;
    const double t = (x - r[i]) / (r[i + 1] - r[i]);
    if (r[i + 1] <= log_r_max * (1.0 + 1e-12) && sigma[i] > 0 && sigma[i + 1] > 0)
        return std::exp((1.0 - t) * std::log(sigma[i]) + t * std::log(sigma[i + 1]));
    return (1.0 - t) * sigma[i] + t * sigma[i + 1];
}

double ConductivityProfile::eta_nd(double x) const
{
    const double s = sigma_at(x);
    if (!(s > 0)) return eta_cap;
    return std::min(eta_cap, 1.0 / (mu0_UL * s));
}

ConductivityProfile ConductivityProfile::from_params(const uns::Params &p, double mu0, double U, double L)
{
    ConductivityProfile c;
    c.r = p.get_doubles("lunar_sigma_r");
    c.sigma = p.get_doubles("lunar_sigma_S_m");
    if (c.r.empty() || c.r.size() != c.sigma.size())
        throw std::runtime_error("lunar_sigma_r and lunar_sigma_S_m must be lists of the same (non-zero) length");
    for (std::size_t i = 0; i < c.r.size(); ++i)
    {
        if (!(c.sigma[i] >= 0) || !std::isfinite(c.sigma[i])) throw std::runtime_error("lunar_sigma_S_m: values must be finite and >= 0 (write 0 for an insulator)");
        if (i > 0 && !(c.r[i] > c.r[i - 1])) throw std::runtime_error("lunar_sigma_r must be strictly ascending");
    }
    c.log_r_max = p.get_double("lunar_sigma_log_r_max", c.log_r_max);
    c.eta_cap = p.get_double("lunar_eta_cap", c.eta_cap);
    if (!(c.eta_cap > 0)) throw std::runtime_error("lunar_eta_cap must be > 0");
    c.mu0_UL = mu0 * U * L;
    return c;
}
} // namespace lunar
