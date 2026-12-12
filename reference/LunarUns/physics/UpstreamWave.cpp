#include "physics/UpstreamWave.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace lunar
{
using uns::Vec3;

UpstreamWave UpstreamWave::from_params(const uns::Params &p, const UpstreamState &base, const Vec3 &u, double tu, double n_per_rho, double p_per_rho_T, double bn)
{
    UpstreamWave w;
    w.s1_ = base;
    w.u_ = u;
    w.speed_ = norm(u);
    if (!(w.speed_ > 0)) throw std::runtime_error("upstream wave: the solar-wind speed must be > 0");
    w.uhat_ = (1.0 / w.speed_) * u;
    w.tu_ = tu;
    const std::string m = p.get_string("sw_wave", "none");
    if (m == "none") return w;
    else if (m == "step") w.mode_ = Mode::Step;
    else if (m == "ramp") w.mode_ = Mode::Ramp;
    else if (m == "smooth") w.mode_ = Mode::Smooth;
    else if (m == "sine") w.mode_ = Mode::Sine;
    else if (m == "table") w.mode_ = Mode::Table;
    else throw std::runtime_error("sw_wave: unknown form '" + m + "' (none | step | ramp | smooth | sine | table)");
    w.t0_ = p.get_double("sw_wave_t0_s", 0.0) / tu;
    w.dur_ = p.get_double("sw_wave_duration_s", 0.0) / tu;
    w.period_ = p.get_double("sw_wave_period_s", 60.0) / tu;
    if ((w.mode_ == Mode::Ramp || w.mode_ == Mode::Smooth) && !(w.dur_ > 0)) throw std::runtime_error("sw_wave ramp/smooth needs sw_wave_duration_s > 0");
    if (w.mode_ == Mode::Sine && !(w.period_ > 0)) throw std::runtime_error("sw_wave sine needs sw_wave_period_s > 0");
    // reference plane: through the point x0 on the line along u through the origin (sw_wave_x0 = position along -u_hat, i.e. the sunward x for
    // u = -|u| x),  or "auto" = the most upstream point of the domain
    const std::string x0 = p.get_string("sw_wave_x0", "auto");
    if (x0 != "auto") { w.s_ref_ = -std::stod(x0); w.auto_ref_ = false; }
    // target state S2: unspecified quantities keep the initial value
    w.s2_ = base;
    if (p.has("sw2_n_cc")) w.s2_.rho = p.get_double("sw2_n_cc", 0) / n_per_rho;
    const double T1 = base.p / (p_per_rho_T * base.rho);
    const double T2 = p.get_double("sw2_T_K", T1);
    w.s2_.p = p_per_rho_T * w.s2_.rho * T2;
    const auto b = p.get_doubles("sw2_B_nT");
    if (b.size() == 3) w.s2_.B = bn * Vec3(b[0], b[1], b[2]);
    if (w.mode_ == Mode::Table)
    {
        const std::string fn = p.get_string("sw_wave_table", "");
        std::ifstream in(fn);
        if (!in) throw std::runtime_error("sw_wave table: cannot open '" + fn + "' (sw_wave_table)");
        for (std::string line; std::getline(in, line);)
        {
            const auto h = line.find('#');
            if (h != std::string::npos) line.erase(h);
            std::istringstream is(line);
            double v[6];
            int k = 0;
            while (k < 6 && is >> v[k]) ++k;
            if (k == 0) continue;
            if (k != 6) throw std::runtime_error("sw_wave table '" + fn + "': expected 'tau_s n_cc T_K Bx_nT By_nT Bz_nT' per line");
            UpstreamState s;
            s.rho = v[1] / n_per_rho;
            s.p = p_per_rho_T * s.rho * v[2];
            s.B = bn * Vec3(v[3], v[4], v[5]);
            if (!w.tt_.empty() && !(v[0] / tu > w.tt_.back())) throw std::runtime_error("sw_wave table: tau must be strictly increasing");
            w.tt_.push_back(v[0] / tu);
            w.ts_.push_back(s);
        }
        if (w.tt_.empty()) throw std::runtime_error("sw_wave table '" + fn + "' is empty");
    }
    return w;
}

double UpstreamWave::phase(const Vec3 &x, double t) const
{
    const double d = dot(x, uhat_) - s_ref_; // distance downstream of the reference plane
    return t - t0_ - d / speed_;
}

UpstreamState UpstreamWave::at_phase_(double tau) const
{
    auto mix = [&](double w) {
        UpstreamState s;
        s.rho = std::max(s1_.rho + w * (s2_.rho - s1_.rho), 1e-12);
        s.p = std::max(s1_.p + w * (s2_.p - s1_.p), 1e-14);
        s.B = s1_.B + w * (s2_.B - s1_.B);
        return s;
    };
    const double pi = 3.14159265358979323846;
    switch (mode_)
    {
    case Mode::None: return s1_;
    case Mode::Step: return tau >= 0 ? s2_ : s1_;
    case Mode::Ramp: return mix(std::clamp(tau / dur_, 0.0, 1.0));
    case Mode::Smooth: return mix(0.5 * (1.0 - std::cos(pi * std::clamp(tau / dur_, 0.0, 1.0))));
    case Mode::Sine: return mix(tau > 0 ? std::sin(2.0 * pi * tau / period_) : 0.0);
    case Mode::Table:
    {
        if (tau < tt_.front()) return tau < 0 ? s1_ : ts_.front();
        if (tau >= tt_.back()) return ts_.back();
        const std::size_t i = static_cast<std::size_t>(std::upper_bound(tt_.begin(), tt_.end(), tau) - tt_.begin()) - 1;
        const double a = (tau - tt_[i]) / (tt_[i + 1] - tt_[i]);
        UpstreamState s;
        s.rho = (1 - a) * ts_[i].rho + a * ts_[i + 1].rho;
        s.p = (1 - a) * ts_[i].p + a * ts_[i + 1].p;
        s.B = (1 - a) * ts_[i].B + a * ts_[i + 1].B;
        return s;
    }
    }
    return s1_;
}

UpstreamState UpstreamWave::state(const Vec3 &x, double t) const { return mode_ == Mode::None ? s1_ : at_phase_(phase(x, t)); }

mhd::Prim UpstreamWave::prim(const Vec3 &x, double t) const
{
    const UpstreamState s = state(x, t);
    return mhd::Prim{s.rho, u_.x, u_.y, u_.z, s.p};
}

std::string UpstreamWave::describe() const
{
    static const char *names[] = {"none", "step", "ramp", "smooth", "sine", "table"};
    char b[512];
    std::snprintf(b, sizeof b, "%s, starts at t0=%.4g (%.4g s) on the plane x.u_hat=%.4g (x0=%.4g), phase speed %.4g; S1: rho=%.4g p=%.4g B=(%.3g %.3g %.3g) -> S2: rho=%.4g p=%.4g B=(%.3g %.3g %.3g)%s",
                  names[static_cast<int>(mode_)], t0_, t0_ * tu_, s_ref_, -s_ref_, speed_, s1_.rho, s1_.p, s1_.B.x, s1_.B.y, s1_.B.z, s2_.rho, s2_.p, s2_.B.x, s2_.B.y,
                  s2_.B.z, mode_ == Mode::Table ? " (table rows replace S2)" : "");
    return b;
}
} // namespace lunar
