#include "physics/CrustalField.h"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <stdexcept>

namespace lunar
{
namespace
{
constexpr double kPi = 3.14159265358979323846;
inline std::size_t idx(int n, int m) { return static_cast<std::size_t>(n) * (n + 1) / 2 + m; }
} // namespace

void CrustalField::read(std::istream &in, int nmax, double L_ref_m, const std::string &source)
{
    if (nmax < 1) throw std::runtime_error(source + ": degree must be >= 1");
    double R_km = 1737.4;
    std::vector<std::array<double, 4>> rows;
    int file_max = 0;
    for (std::string line; std::getline(in, line);)
    {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        const auto eq = line.find("R =");
        if (eq != std::string::npos && line.find("km") != std::string::npos) { R_km = std::stod(line.substr(eq + 3)); continue; }
        std::istringstream is(line);
        int n, m;
        double g, h;
        if (!(is >> n >> m >> g >> h)) continue; // header text
        if (n < 1 || m < 0 || m > n) throw std::runtime_error(source + ": bad degree/order in line '" + line + "'");
        file_max = std::max(file_max, n);
        rows.push_back({double(n), double(m), g, h});
    }
    if (rows.empty()) throw std::runtime_error(source + ": no coefficients found");
    nmax_ = std::min(nmax, file_max);
    g_.assign(idx(nmax_ + 1, 0), 0.0);
    h_.assign(g_.size(), 0.0);
    for (const auto &r : rows)
        if (static_cast<int>(r[0]) <= nmax_) { g_[idx(int(r[0]), int(r[1]))] = r[2]; h_[idx(int(r[0]), int(r[1]))] = r[3]; }
    R_ = R_km * 1e3 / L_ref_m;
}

void CrustalField::set_orientation(double lon_deg, double lat_deg)
{
    const double lo = lon_deg * kPi / 180, la = lat_deg * kPi / 180;
    const Vec ex{std::cos(la) * std::cos(lo), std::cos(la) * std::sin(lo), std::sin(la)};
    Vec ez{-ex[2] * ex[0], -ex[2] * ex[1], 1.0 - ex[2] * ex[2]}; // north pole minus its component along e_x
    const double n = std::sqrt(ez[0] * ez[0] + ez[1] * ez[1] + ez[2] * ez[2]);
    if (!(n > 1e-6)) throw std::runtime_error("crustal field: the sub-solar point cannot be at a pole");
    for (double &v : ez) v /= n;
    const Vec ey{ez[1] * ex[2] - ez[2] * ex[1], ez[2] * ex[0] - ez[0] * ex[2], ez[0] * ex[1] - ez[1] * ex[0]}; // e_z x e_x
    axes_ = {ex, ey, ez};
}

CrustalField::Eval CrustalField::evaluate(const Vec &xs, bool want_A, bool want_B) const
{
    // simulation frame -> Moon-fixed frame
    const Vec x{xs[0] * axes_[0][0] + xs[1] * axes_[1][0] + xs[2] * axes_[2][0], xs[0] * axes_[0][1] + xs[1] * axes_[1][1] + xs[2] * axes_[2][1],
                xs[0] * axes_[0][2] + xs[1] * axes_[1][2] + xs[2] * axes_[2][2]};
    const double r_true = std::sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]);
    const double r = std::max(r_true, R_);
    const double ct = std::clamp(x[2] / std::max(r_true, 1e-300), -1.0, 1.0);
    double st = std::sqrt(std::max(0.0, 1.0 - ct * ct));
    // the angular formulas divide by sin(theta): a point exactly on the axis is moved by 1e-7 rad (the field is smooth there)
    double c = ct, s = st, phi = std::atan2(x[1], x[0]);
    if (s < 1e-7) { s = 1e-7; c = ct >= 0 ? std::sqrt(1 - s * s) : -std::sqrt(1 - s * s); phi = 0.0; }
    const int N = nmax_;
    // Schmidt semi-normalised P_n^m and dP/dtheta
    std::vector<double> P(idx(N + 1, 0), 0.0), dP(P.size(), 0.0);
    P[idx(0, 0)] = 1.0;
    for (int n = 1; n <= N; ++n)
        for (int m = 0; m <= n; ++m)
        {
            double v;
            if (m == n) v = (n == 1 ? 1.0 : std::sqrt(1.0 - 0.5 / n)) * s * P[idx(n - 1, n - 1)];
            else if (m == n - 1) v = std::sqrt(2.0 * n - 1.0) * c * P[idx(n - 1, m)];
            else v = ((2.0 * n - 1.0) * c * P[idx(n - 1, m)] - std::sqrt(double((n - 1) * (n - 1) - m * m)) * P[idx(n - 2, m)]) / std::sqrt(double(n * n - m * m));
            P[idx(n, m)] = v;
        }
    for (int n = 1; n <= N; ++n)
        for (int m = 0; m <= n; ++m)
            dP[idx(n, m)] = (n * c * P[idx(n, m)] - (m < n ? std::sqrt(double(n * n - m * m)) * P[idx(n - 1, m)] : 0.0)) / s;
    std::vector<double> cm(N + 1), sm(N + 1);
    for (int m = 0; m <= N; ++m) { cm[m] = std::cos(m * phi); sm[m] = std::sin(m * phi); }

    double dpsi_dth = 0, dpsi_dph = 0, Br = 0, Bth = 0, Bph = 0;
    double rad = R_ / r; // (R/r)^(n+1) is built up incrementally
    double pw = rad;     // (R/r)^1
    for (int n = 1; n <= N; ++n)
    {
        pw *= rad;       // (R/r)^(n+1)
        double a = 0, b = 0, d = 0;
        for (int m = 0; m <= n; ++m)
        {
            const double g = g_[idx(n, m)], h = h_[idx(n, m)];
            const double ang = g * cm[m] + h * sm[m], dang = m * (-g * sm[m] + h * cm[m]);
            a += ang * P[idx(n, m)];
            b += ang * dP[idx(n, m)];
            d += dang * P[idx(n, m)];
        }
        if (want_A)
        {
            dpsi_dth += -R_ / n * pw * b; // psi = -(1/n) V_n,  V_n = R (R/r)^(n+1) a
            dpsi_dph += -R_ / n * pw * d;
        }
        if (want_B)
        {
            const double q = pw * rad;    // (R/r)^(n+2)
            Br += (n + 1) * q * a;
            Bth += -q * b;
            Bph += -q * d / s;
        }
    }
    Eval out{};
    // unit vectors of the spherical coordinates at the (possibly nudged) point, in the Moon-fixed frame
    const double cp = std::cos(phi), sp = std::sin(phi);
    const Vec th{c * cp, c * sp, -s}, ph{-sp, cp, 0.0}, rh{s * cp, s * sp, c};
    auto to_sim = [&](const Vec &v) { return Vec{v[0] * axes_[0][0] + v[1] * axes_[0][1] + v[2] * axes_[0][2], v[0] * axes_[1][0] + v[1] * axes_[1][1] + v[2] * axes_[1][2],
                                                  v[0] * axes_[2][0] + v[1] * axes_[2][1] + v[2] * axes_[2][2]}; };
    // A = (d psi/d theta) phi_hat - (1/sin theta)(d psi/d phi) theta_hat
    Vec Am, Bm;
    for (int k = 0; k < 3; ++k)
    {
        Am[k] = scale_ * (dpsi_dth * ph[k] - dpsi_dph / s * th[k]);
        Bm[k] = scale_ * (Br * rh[k] + Bth * th[k] + Bph * ph[k]);
    }
    out.A = to_sim(Am);
    out.B = to_sim(Bm);
    return out;
}

CrustalField::Vec CrustalField::vector_potential(const Vec &x) const { return evaluate(x, true, false).A; }
CrustalField::Vec CrustalField::field(const Vec &x) const { return evaluate(x, false, true).B; }

double CrustalField::edge_integral(const Vec &a, const Vec &b) const
{
    static const double xg[5] = {0.0, 0.5384693101056831, -0.5384693101056831, 0.9061798459386640, -0.9061798459386640};
    static const double wg[5] = {0.5688888888888889, 0.4786286704993665, 0.4786286704993665, 0.2369268850561891, 0.2369268850561891};
    const Vec d{b[0] - a[0], b[1] - a[1], b[2] - a[2]};
    double sum = 0;
    for (int i = 0; i < 5; ++i)
    {
        const double t = 0.5 * (xg[i] + 1.0);
        const Vec A = vector_potential({a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]});
        sum += 0.5 * wg[i] * (A[0] * d[0] + A[1] * d[1] + A[2] * d[2]);
    }
    return sum;
}
} // namespace lunar
