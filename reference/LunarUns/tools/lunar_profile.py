#!/usr/bin/env python3
"""Quick look at a LunarUns result (no ParaView needed).
usage: lunar_profile.py <geometry_dir with global.unsb> <fields_final.unsb> [axis_radius=0.2]
prints (1) rho, |u|, B_x, B_z of the cells near the Sun-Moon line (|y|,|z| < axis_radius), sorted by x;
       (2) inside the Moon, per radial bin: mean |B_total - B_imf| / |B_imf| (induced field from the interior currents) and max |J|."""
import struct, sys, numpy as np

def unsb(path):
    d = open(path, 'rb').read(); assert d[:6] == b'UNSBIN'; n, = struct.unpack('<Q', d[8:16]); o = 16; R = {}
    dt = {0: 'i1', 1: '<i4', 2: '<i8', 3: '<f4', 4: '<f8'}
    for _ in range(n):
        nl, = struct.unpack('<I', d[o:o + 4]); o += 4; name = d[o:o + nl].decode(); o += nl
        t = d[o]; o += 4; cols, = struct.unpack('<I', d[o:o + 4]); o += 4; rows, = struct.unpack('<Q', d[o:o + 8]); o += 8
        a = np.frombuffer(d, dtype=dt[t], count=rows * cols, offset=o).copy(); o += rows * cols * a.itemsize; o += (8 - (rows * cols * a.itemsize) % 8) % 8
        R[name] = a.reshape(rows, cols) if cols > 1 else a
    return R

G = unsb(sys.argv[1] + '/global.unsb'); F = unsb(sys.argv[2]); ra = float(sys.argv[3]) if len(sys.argv) > 3 else 0.2
x = G['x']; e2n = G['e2n.idx'].reshape(-1, 2); f2e_p, f2e_i = G['f2e.ptr'], G['f2e.idx']; c2f_p, c2f_i = G['c2f.ptr'], G['c2f.idx']
nc = len(c2f_p) - 1
cen = np.zeros((nc, 3))
for c in range(nc):  # cell centre = mean of its nodes (good enough for sampling)
    nodes = set()
    for f in c2f_i[c2f_p[c]:c2f_p[c + 1]]:
        for e in f2e_i[f2e_p[f]:f2e_p[f + 1]]: nodes.update(e2n[e])
    cen[c] = x[list(nodes)].mean(0)
mat = G['cell_material']; U = F['f.U_H'].reshape(-1, 5); B = F['f.B_cell'].reshape(-1, 3); J = F['f.J_cell'].reshape(-1, 3)
t = F['f._time'][0] if 'f._time' in F else float('nan')
r = np.linalg.norm(cen, axis=1)
print("t = %.4f   cells %d (solid %d)" % (t, nc, (mat == 1).sum()))
sel = np.where((mat == 0) & (np.abs(cen[:, 1]) < ra) & (np.abs(cen[:, 2]) < ra))[0]
sel = sel[np.argsort(cen[sel, 0])]
print("%8s %10s %10s %10s %10s" % ("x", "rho", "|u|", "B_x", "B_z"))
for c in sel:
    rho = U[c, 0]; u = np.linalg.norm(U[c, 1:4]) / rho
    print("%8.3f %10.4e %10.4f %10.4f %10.4f" % (cen[c, 0], rho, u, B[c, 0], B[c, 2]))
Bimf = B[(mat == 0) & (cen[:, 0] > 3.0)].mean(0)  # upstream field
print("upstream B = (%.4f %.4f %.4f)" % tuple(Bimf))
print("%12s %8s %16s %10s" % ("r bin", "cells", "<|B-Bimf|>/|Bimf|", "max|J|"))
for a, b in [(0, 0.4), (0.4, 0.6), (0.6, 0.8), (0.8, 0.85), (0.85, 0.9), (0.9, 0.95), (0.95, 1.0)]:
    m = (mat == 1) & (r >= a) & (r < b)
    if m.any():
        print("%5.2f-%5.2f %8d %16.4e %10.4e" % (a, b, m.sum(), np.linalg.norm(B[m] - Bimf, axis=1).mean() / np.linalg.norm(Bimf), np.linalg.norm(J[m], axis=1).max()))
