#pragma once
// Ideal MHD with a stationary, potential background B0; mu0 = 1 in code units.
// E1 = p/(gamma-1) + rho*u^2/2 + b^2/2, B = B0+b. Only b is evolved.
// Subtract the analytically force-free background stress before discretisation.
#include <algorithm>
#include <array>
#include <cmath>
#include "uns/core/Types.h"

namespace earth
{
using uns::Vec3;
using uns::dot;
using uns::norm;
using uns::cross;
struct Primitive
{
    double rho = 1;
    Vec3 u;
    double p = 1;
    Vec3 b;
};
using Conserved = std::array<double, 5>;
inline Conserved conservative(const Primitive &w, double gamma)
{
    return {w.rho, w.rho*w.u.x, w.rho*w.u.y, w.rho*w.u.z,
            w.p/(gamma-1) + 0.5*w.rho*dot(w.u,w.u) + 0.5*dot(w.b,w.b)};
}
inline Primitive primitive(const double *q, const Vec3 &b, double gamma)
{
    Primitive w;
    w.rho = q[0];
    w.u = Vec3(q[1],q[2],q[3]) * (1.0 / w.rho);
    w.p = (gamma-1)*(q[4]-0.5*w.rho*dot(w.u,w.u)-0.5*dot(b,b));
    w.b = b;
    return w;
}
inline double fast_speed(const Primitive &w, const Vec3 &B0, const Vec3 &n, double gamma)
{
    const Vec3 B = B0 + w.b;
    const double a2 = gamma*w.p/w.rho, v2 = dot(B,B)/w.rho, bn = dot(B,n);
    const double s = a2+v2;
    return std::sqrt(0.5*(s + std::sqrt(std::max(0.0,s*s-4*a2*bn*bn/w.rho))));
}
struct Flux
{
    Conserved fluid{};
    Vec3 induction; // (u.n) B - (B.n) u
    double speed = 0;
};
inline Flux physical_flux(const Primitive &w, const Vec3 &B0, const Vec3 &n, double gamma)
{
    const Vec3 B = B0+w.b;
    const double un = dot(w.u,n), bn = dot(w.b,n), Bn = dot(B,n);
    const double pm = 0.5*dot(w.b,w.b)+dot(w.b,B0);
    const Vec3 fm = w.rho*un*w.u + (w.p+pm)*n - Bn*w.b - bn*B0;
    const auto q = conservative(w,gamma);
    Flux f;
    f.fluid = {w.rho*un,fm.x,fm.y,fm.z,(q[4]+w.p+pm)*un-dot(w.u,w.b)*Bn};
    f.induction = un*B-Bn*w.u;
    return f;
}
// Both states use the SAME normal perturbation field supplied by CT. The
// background is also common at a face: never diffuse a stationary dipole.
inline Flux rusanov(Primitive l, Primitive r, const Vec3 &B0, const Vec3 &n, double bn, double gamma)
{
    l.b += (bn-dot(l.b,n))*n;
    r.b += (bn-dot(r.b,n))*n;
    const auto ul = conservative(l,gamma), ur = conservative(r,gamma);
    const auto fl = physical_flux(l,B0,n,gamma), fr = physical_flux(r,B0,n,gamma);
    Flux f;
    f.speed = std::max(std::abs(dot(l.u,n))+fast_speed(l,B0,n,gamma),
                       std::abs(dot(r.u,n))+fast_speed(r,B0,n,gamma));
    for (int m=0; m<5; ++m) f.fluid[m] = 0.5*(fl.fluid[m]+fr.fluid[m])-0.5*f.speed*(ur[m]-ul[m]);
    f.induction = 0.5*(fl.induction+fr.induction)-0.5*f.speed*(r.b-l.b);
    return f;
}
// Moment measured in B_ref * R_E^3. GSM: negative z moment gives northward
// equatorial field. No softening: the singularity must lie in the inner hole.
inline Vec3 dipole_field(const Vec3 &r, const Vec3 &moment)
{
    const double r2 = dot(r,r);
    if (dot(moment,moment)==0) return {};
    return (3.0*dot(moment,r)/r2*r-moment)*(1.0/(r2*std::sqrt(r2)));
}
inline Vec3 dipole_potential(const Vec3 &r, const Vec3 &moment)
{
    const double r2 = dot(r,r);
    if (dot(moment,moment)==0) return {};
    return cross(moment,r)*(1.0/(r2*std::sqrt(r2)));
}
} // namespace earth
