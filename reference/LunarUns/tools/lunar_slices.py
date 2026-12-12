#!/usr/bin/env python3
"""Figure in the layout of the reference lunar-induction figure from LunarUns field files (no ParaView needed).
usage: lunar_slices.py <geometry_dir with global.unsb> <out.png> [shift=<seconds>] <fields_*.unsb> [more files...]
(shift is added to the time in the titles, e.g. shift=-20 when the change was started 20 s later than in the reference)
rows: (a) |B| [nT] in the XOY plane with the in-plane current (arrows, nA/m^2) incl. the lunar interior; (b) |B| on the plane x = -2 R;
      (c) number density [cm^-3] on x = -2 R.  One column per file, titled with the time (t * L_ref/U_ref).
Scales: B_ref = 1 nT, n = 5 rho (n_ref = 5 cm^-3), J [nA/m^2] = J_nd * B_ref/(mu0 L_ref) * 1e9 = 0.458 J_nd, time unit 4.3435 s (case_template/Lunar defaults)."""
import struct, sys, numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.interpolate import griddata

TU, NCC, JNA = 1.7374e6 / 4.0e5, 5.0, 1e-9 / (1.256637061e-6 * 1.7374e6) * 1e9

def unsb(path):
    d = open(path, 'rb').read(); assert d[:6] == b'UNSBIN'; n, = struct.unpack('<Q', d[8:16]); o = 16; R = {}
    dt = {0: 'i1', 1: '<i4', 2: '<i8', 3: '<f4', 4: '<f8'}
    for _ in range(n):
        nl, = struct.unpack('<I', d[o:o + 4]); o += 4; name = d[o:o + nl].decode(); o += nl
        t = d[o]; o += 4; cols, = struct.unpack('<I', d[o:o + 4]); o += 4; rows, = struct.unpack('<Q', d[o:o + 8]); o += 8
        a = np.frombuffer(d, dtype=dt[t], count=rows * cols, offset=o).copy(); o += rows * cols * a.itemsize; o += (8 - (rows * cols * a.itemsize) % 8) % 8
        R[name] = a.reshape(rows, cols) if cols > 1 else a
    return R

def cell_boxes(G):
    """cell centre (mean of nodes) and node bounding box of every cell"""
    x = G['x']; e2n = G['e2n.idx'].reshape(-1, 2); fp, fi = G['f2e.ptr'], G['f2e.idx']; cp, ci = G['c2f.ptr'], G['c2f.idx']
    nc = len(cp) - 1
    # face -> nodes (via edges), then cell -> nodes
    fn = [np.unique(e2n[fi[fp[f]:fp[f + 1]]]) for f in range(len(fp) - 1)]
    cen = np.zeros((nc, 3)); lo = np.zeros((nc, 3)); hi = np.zeros((nc, 3))
    for c in range(nc):
        nodes = np.unique(np.concatenate([fn[f] for f in ci[cp[c]:cp[c + 1]]]))
        p = x[nodes]; cen[c] = p.mean(0); lo[c] = p.min(0); hi[c] = p.max(0)
    return cen, lo, hi

def label(t_s):
    m, s = divmod(int(round(t_s)), 60)
    return "t=%d min" % m + (" %d sec" % s if s else "") if m else "t=%d sec" % s

def main():
    gdir, out, files = sys.argv[1], sys.argv[2], sys.argv[3:]
    shift = 0.0
    if files and files[0].startswith('shift='): shift = float(files[0][6:]); files = files[1:]
    G = unsb(gdir + '/global.unsb'); mat = G['cell_material']
    cen, lo, hi = cell_boxes(G)
    zcut = (lo[:, 2] <= 0) & (hi[:, 2] >= 0)                 # cells cut by z = 0
    xcut = (lo[:, 0] <= -2) & (hi[:, 0] >= -2) & (mat == 0)  # cells cut by x = -2 (plasma)
    gx, gy = np.meshgrid(np.linspace(-3.8, 1.2, 300), np.linspace(-2.5, 2.5, 300))
    yy, zz = np.meshgrid(np.linspace(-2.5, 2.5, 250), np.linspace(-2.5, 2.5, 250))
    ax_, ay_ = np.meshgrid(np.linspace(-3.6, 1.0, 24), np.linspace(-2.3, 2.3, 24))
    nf = len(files)
    fig, axs = plt.subplots(3, nf, figsize=(3.3 * nf, 9.6), squeeze=False)
    for k, fnm in enumerate(files):
        F = unsb(fnm); t = F['f._time'][0] * TU + shift
        U = F['f.U_H'].reshape(-1, 5); B = F['f.B_cell'].reshape(-1, 3); J = F['f.J_cell'].reshape(-1, 3) * JNA
        Bm = np.linalg.norm(B, axis=1)
        a, b, c = axs[0, k], axs[1, k], axs[2, k]
        v = griddata(cen[zcut][:, :2], Bm[zcut], (gx, gy), method='linear')
        im0 = a.pcolormesh(gx, gy, v, cmap='jet', vmin=0, vmax=16, shading='auto')
        jx = griddata(cen[zcut][:, :2], J[zcut][:, 0], (ax_, ay_), method='linear'); jy = griddata(cen[zcut][:, :2], J[zcut][:, 1], (ax_, ay_), method='linear')
        a.quiver(ax_, ay_, jx, jy, scale=600, width=0.003, color='k')
        a.add_patch(plt.Circle((0, 0), 1, fill=False, color='w', lw=0.8))
        a.set_title(label(t)); a.set_aspect('equal'); a.set_xlabel('X [R]'); a.set_ylabel('Y [R]')
        v = griddata(cen[xcut][:, 1:], Bm[xcut], (yy, zz), method='linear')
        im1 = b.pcolormesh(yy, zz, v, cmap='jet', vmin=0, vmax=16, shading='auto'); b.set_aspect('equal'); b.set_xlabel('Y [R]'); b.set_ylabel('Z [R]'); b.text(-2.3, 2.1, 'x=-2R')
        v = griddata(cen[xcut][:, 1:], U[xcut][:, 0] * NCC, (yy, zz), method='linear')
        im2 = c.pcolormesh(yy, zz, v, cmap='jet', vmin=0, vmax=6.5, shading='auto'); c.set_aspect('equal'); c.set_xlabel('Y [R]'); c.set_ylabel('Z [R]'); c.text(-2.3, 2.1, 'x=-2R', color='w')
    fig.colorbar(im0, ax=axs[0, :].tolist(), label='|B| [nT]  (arrows: J, scale 600 nA/m^2 per plot width)', shrink=0.9)
    fig.colorbar(im1, ax=axs[1, :].tolist(), label='|B| [nT]', shrink=0.9)
    fig.colorbar(im2, ax=axs[2, :].tolist(), label='N [cm^-3]', shrink=0.9)
    fig.savefig(out, dpi=110)
    print("wrote", out)

if __name__ == '__main__':
    main()
