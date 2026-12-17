#pragma once
// Lunar crustal (remanent) magnetic field from a spherical-harmonic model, used as part of the static background field.
//
//   file      text, columns  n  m  g[nT]  h[nT]   (Gauss coefficients, internal sources), reference radius R in the header line "R = ... km"
//   potential V = R sum_n sum_m (R/r)^(n+1) [g cos(m phi) + h sin(m phi)] P_n^m(cos theta),   B = -grad V   (r >= R)
//             P_n^m Schmidt quasi-normalised (geomagnetic convention), theta = colatitude from the +z axis, phi = east longitude
//   vector potential  A = r x grad(psi),  psi = -sum_n V_n / n  (V_n: the degree-n part of V).  For harmonic V this gives curl A = B exactly,
//             and A needs angular derivatives only.  The solver integrates A.dl along every edge and takes the discrete curl,
//             so the background flux has div B = 0 to round-off.
//   inside r < R the field is continued with the radius clamped to R (any divergence-free continuation will do:
//             the background field is static and the resistive interior only acts on the induced field).
//   frame     the model lives in the Moon-fixed frame (x to 0 deg longitude, z to the north pole).  The simulation frame has x towards the Sun:
//             e_x = sub-solar point (lon, lat), e_z = north pole projected normal to e_x, e_y = e_z x e_x.
// Units: coordinates in L_ref, field returned/integrated in nT (the caller scales to B_ref).
#include <array>
#include <istream>
#include <string>
#include <vector>

namespace lunar
{
class CrustalField
{
public:
    using Vec = std::array<double, 3>;
    // nmax: highest degree used (<= degree of the file).  L_ref in metres converts the file radius R into grid units.
    void read(std::istream &input, int nmax, double L_ref_m, const std::string &source = "crustal field");
    void set_orientation(double subsolar_lon_deg, double subsolar_lat_deg);
    void set_scale(double s) { scale_ = s; }
    Vec vector_potential(const Vec &x) const;                       // A [nT L_ref] at x (simulation frame, grid units)
    Vec field(const Vec &x) const;                                  // B = -grad V [nT]  (r >= R; r < R: clamped radius)
    double edge_integral(const Vec &a, const Vec &b) const;         // int A.dl along the straight edge a -> b, 5-point Gauss-Legendre
    int nmax() const { return nmax_; }
    double radius() const { return R_; }
private:
    struct Eval { Vec A, B; };
    Eval evaluate(const Vec &x, bool want_A, bool want_B) const;
    std::vector<double> g_, h_;       // index n(n+1)/2 + m
    int nmax_ = 0;
    double R_ = 1.0;                  // reference radius in grid units
    double scale_ = 1.0;
    std::array<Vec, 3> axes_{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};   // simulation axes expressed in the Moon-fixed frame
};
} // namespace lunar
