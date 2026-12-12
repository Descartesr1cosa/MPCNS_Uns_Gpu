#!/usr/bin/env python3
# usage: induction_1d.py [eta_cap_nd=1000]   (prints the equatorial field inside the Moon after the 2 -> 12 nT step; see docs/Lunar.md)
# 1D estimate: response of a radially layered conducting Moon to a step of a uniform external field (l=1 poloidal mode, insulating outside).
# A_phi = a(r) sin(theta);  da/dt = eta(r) (a'' + 2a'/r - 2a/r^2);  surface (insulator outside): a' + 2a/R = 3 B0/2;  a(0) = 0.
# Equatorial field (XOY plane for B along z): Bz = a/r + a'.   SI units, sigma table and interpolation as in LunarUns.
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
R = 1.7374e6; mu0 = 1.256637061e-6
rt = np.array([0.02,0.10,0.20,0.30,0.40,0.50,0.60,0.70,0.80,0.85,0.97])
st = np.array([5.12869e-01,3.27821e-01,1.81145e-01,8.46475e-02,3.05182e-02,1.15148e-02,4.27800e-03,1.12251e-03,7.95163e-05,7.95775e-08,0.0])
def sigma(x):
    if x <= rt[0]: return st[0]
    if x >= rt[-1]: return st[-1]
    i = np.searchsorted(rt, x) - 1; t = (x - rt[i]) / (rt[i+1] - rt[i])
    if rt[i+1] <= 0.85 + 1e-12 and st[i] > 0 and st[i+1] > 0: return np.exp((1-t)*np.log(st[i]) + t*np.log(st[i+1]))
    return (1-t)*st[i] + t*st[i+1]
import sys
cap_nd = float(sys.argv[1]) if len(sys.argv) > 1 else 1000.0
UL = 4e5 * R
N = 3000; x = np.linspace(0, 1, N + 1); r = x * R; h = r[1] - r[0]
eta = np.array([min(cap_nd * UL, 1/(mu0*sigma(xx)) if sigma(xx) > 0 else 1e300) for xx in x])
B0, B1 = 2e-9, 12e-9
a = B0 * r / 2
# operator L a = eta (a'' + 2a'/r - 2a/r^2) on interior nodes 1..N-1; node N: Robin BC (ghost) a'(R) + 2a/R = 3B1/2
n = N + 1
lo = np.zeros(n); di = np.zeros(n); up = np.zeros(n)
for i in range(1, N):
    lo[i] = eta[i] * (1/h**2 - 1/(r[i]*h)); di[i] = eta[i] * (-2/h**2 - 2/r[i]**2); up[i] = eta[i] * (1/h**2 + 1/(r[i]*h))
# node N with ghost a_{N+1} = a_{N-1} + 2h (3B1/2 - 2a_N/R)
i = N
cl = eta[i] * (1/h**2 - 1/(r[i]*h)); cu = eta[i] * (1/h**2 + 1/(r[i]*h)); cd = eta[i] * (-2/h**2 - 2/r[i]**2)
lo[i] = cl + cu; di[i] = cd - cu * 4*h/R; rhsN = cu * 2*h * 1.5*B1
def Bz(a):
    ap = np.gradient(a, r); out = np.where(r > 0, a/np.maximum(r, 1e-30) + ap, 2*ap); return out
times = [8, 30, 120, 240, 600]
t = 0.0; dt = 1e-3; out = {}
k = 0
while t < times[-1] - 1e-9:
    dtn = min(dt, times[k] - t)
    A = diags([lo[1:], 1 - dtn*di, -dtn*up[:-1]], [-1, 0, 1], format='csr')
    A = diags([-dtn*lo[1:], 1 - dtn*di, -dtn*up[:-1]], [-1, 0, 1], format='lil')
    A[0, :] = 0; A[0, 0] = 1
    b = a.copy(); b[0] = 0; b[N] += dtn * rhsN
    a = spsolve(A.tocsr(), b); t += dtn; dt = min(dt * 1.05, 0.5)
    if abs(t - times[k]) < 1e-9:
        out[times[k]] = Bz(a) * 1e9; k += 1
print("eta cap (nondim) = %g ; equatorial Bz [nT] after the 2 -> 12 nT step (insulating outside, no plasma)" % cap_nd)
print("%6s" % "r/R" + "".join("%9s" % ("%gs" % tt) for tt in times))
for xx in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 1.0]:
    j = int(round(xx * N)); print("%6.2f" % xx + "".join("%9.2f" % out[tt][j] for tt in times))
print("radius where Bz < 7 nT (shielded core):", "  ".join("%gs: %.2f" % (tt, x[np.where(out[tt] < 7)[0].max()] if (out[tt] < 7).any() else 0) for tt in times))
