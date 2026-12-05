# -*- coding: utf-8 -*-
"""floor_2d.py — T1: numerical test of the TM floor law (graded mesh, mode-free limit).
 For each (w, p, Delta, theta_i): odd / even parts of the error vector, amplitude projections and norms.
 Also the edge coefficient K_e^A(phi) of A (the strip) (from A alone; from the current near the edge).
 Output: results/t1_tm.json (written after each case).
Usage: python drivers/floor_2d.py [TM|TE]
"""
import os, sys, json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import numpy as np
import em2d as e
import closed_form_2d as cf2d
POL = sys.argv[1] if len(sys.argv) > 1 else 'TM'
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results')
os.makedirs(OUT, exist_ok=True)
M = 80
phi, Fm = e.farfield_matrix(M, 1440)
E, O = e.parity_embeddings(M)
PA, PE = (E, O) if POL == 'TM' else (O, E)        # PA: pattern space of A, PE: its orthogonal complement
ANG = [0.0, 30.0, 60.0]
Body = e.BodyTM if POL == 'TM' else e.BodyTE
t0 = time.time()
fn = os.path.join(OUT, 't1_%s.json' % POL.lower())
res = dict(pol=POL, M=M, cases=[], strip={})


def l2(F):                       # L2 norm over phi (midpoint rule)
    return float(np.sqrt(np.sum(np.abs(F) ** 2) * (2 * np.pi / len(phi))))


def proj(F, g):
    c_ = np.vdot(g, F) / np.vdot(g, g)
    return complex(c_), float(np.linalg.norm(F - c_ * g) / max(np.linalg.norm(F), 1e-300))


def strip_info(w, hmax=1 / 200, hmin=1e-7, r=1.2):
    """A (strip) : ||F_A|| (at three angles), edge coefficient K^A(phi_i) on the whole phi grid (edge x = +a)."""
    a = w / 2
    mesh = e.Mesh([(-a, 0), (a, 0)], hmax, hmin, r)
    A = Body(mesh, M)
    AL = np.stack([e.alpha_plane(p_, M) for p_ in phi], axis=1)            # (2M+1, nphi)
    if POL == 'TM':
        I = A.solve(A.S.conj().T @ AL / np.sqrt(e.K0 * e.ETA / 4.0))      # V = S^H alpha / c
        # J = (K/(j eta)) (k rho)^{-1/2}; average over the cell [r0, r1]: K = j eta J (r1 - r0) sqrt(k) / (2 (sqrt r1 - sqrt r0))
        r1 = a - mesh.P0[:, 0]; r0 = a - mesh.P1[:, 0]
        sel = np.nonzero((r1 < 3e-4) & (r0 > 3e-6))[0]
        Kc = 1j * e.ETA * I[sel, :] * ((r1[sel] - r0[sel]) * np.sqrt(e.K0) / (2 * (np.sqrt(r1[sel]) - np.sqrt(r0[sel]))))[:, None]
    else:
        I = A.solve((e.ETA / (1j * e.K0)) * (A.U.conj().T @ AL))
        # TE: jump of H_z = current; near the edge H_z ~ a1 (k rho)^{1/2} cos(phi_H/2) -> difference of the two faces 2 a1 (k rho)^{1/2}
        # node value I_b (rooftop peak) = J_t(node). The sign is fixed by the engine test; here |.| and the phase are reported separately.
        xn = np.array([mesh.nodes[mesh.n1[cL], 0] for (cL, cR) in A.roofs])
        rr = a - xn
        sel = np.nonzero((rr < 3e-4) & (rr > 3e-6))[0]
        Kc = I[sel, :] / (2 * np.sqrt(e.K0 * rr[sel]))[:, None]
    K = Kc.mean(axis=0)
    spread = float(np.abs(Kc - K[None, :]).max() / np.abs(K).max())
    FA = {}
    for th in ANG:
        al = e.alpha_plane(np.pi / 2 - np.deg2rad(th), M)
        FA[th] = l2(Fm @ A.T_apply(al))
    return dict(w=w, N=A.N, K_re=[float(x) for x in K.real], K_im=[float(x) for x in K.imag], K_spread=spread, n_cell_K=int(sel.size),
                FA_norm={str(k_): v for k_, v in FA.items()}, FA_norm_PO={str(th): float(np.sqrt(np.pi * e.K0 * w * np.cos(np.deg2rad(th)))) for th in ANG})


def case(w, p, D, hmax=1 / 200, hminf=1e-4, r=1.2):
    a = w / 2
    verts = [(-a, 0), (a, 0), (a + D * np.cos(np.pi * p), D * np.sin(np.pi * p))]
    mesh = e.Mesh(verts, hmax, hminf * D, r)
    B = Body(mesh, M)
    row = dict(w=w, p=p, D=D, N=B.N, hmax=hmax, hmin=hminf * D, r=r, angles=[])
    for th in ANG:
        phi_i = np.pi / 2 - np.deg2rad(th)
        al = e.alpha_plane(phi_i, M)
        b = B.T_apply(al)
        bA = PA @ (PA.T @ B.T_apply(PA @ (PA.T @ al)))                    # Pi T_B Pi alpha
        err = b - bA
        e_out = PE @ (PE.T @ b)                                           # pattern outside the space of A (TM: odd; TE: even)
        e_in = PA @ (PA.T @ B.T_apply(PE @ (PE.T @ al)))                  # inside the space of A, produced by the incidence of opposite parity
        e_oo = PE @ (PE.T @ B.T_apply(PE @ (PE.T @ al)))                  # outer pattern, outer incidence (second order)
        e_oe = e_out - e_oo
        Fo = Fm @ e_out; Fi = Fm @ e_in; Foo = Fm @ e_oo; Foe = Fm @ e_oe
        ka = e.K0 * a
        if POL == 'TM':
            g_out = np.sin(phi) * np.exp(1j * ka * np.cos(phi)); g_in = np.cos(phi / 2) * np.exp(1j * ka * np.cos(phi))
        else:
            g_out = np.cos(phi) * np.exp(1j * ka * np.cos(phi)); g_in = np.sin(phi / 2) * np.exp(1j * ka * np.cos(phi))
        c_out, r_out = proj(Fo, g_out); c_oe, r_oe = proj(Foe, g_out); c_oo, r_oo = proj(Foo, g_out); c_in, r_in = proj(Fi, g_in)
        row['angles'].append(dict(theta=th, floor=float(np.linalg.norm(err) / np.linalg.norm(b)), F_norm=l2(Fm @ b),
                                  outer_norm=l2(Fo), inner_norm=l2(Fi), dd_norm=l2(Foo), dc_norm=l2(Foe),
                                  c_outer=[c_out.real, c_out.imag], r_outer=r_out, c_dc=[c_oe.real, c_oe.imag], r_dc=r_oe,
                                  c_dd=[c_oo.real, c_oo.imag], r_dd=r_oo, c_inner=[c_in.real, c_in.imag], r_inner=r_in,
                                  Fi_re=[float(x) for x in Fi.real[::8]], Fi_im=[float(x) for x in Fi.imag[::8]]))
    return row


for w in (2.0, 1.0, 4.0):
    res['strip'][str(w)] = strip_info(w)
    s = res['strip'][str(w)]
    print("A w=%g N=%d  ||F_A|| = %s  PO = %s  K spread=%.1e (%d cell) [%.0f s]" % (w, s['N'], ' '.join('%.5f' % s['FA_norm'][str(t)] for t in ANG),
          ' '.join('%.5f' % s['FA_norm_PO'][str(t)] for t in ANG), s['K_spread'], s['n_cell_K'], time.time() - t0), flush=True)
    json.dump(res, open(fn, 'w'))

FP = [1e-5, 1e-4, 2e-4, 5e-4, 1e-3, 2.5e-3, 5e-3, 1e-2, 2e-2, 5e-2, 0.1, 0.2]
plan = [(2.0, 0.5, D) for D in FP]
plan += [(2.0, p, D) for p in (0.25, 0.75, 1 / 3, 0.42, 2 / 3, -0.5) for D in (1e-4, 1e-3, 1e-2, 5e-2)]
plan += [(w, 0.5, D) for w in (1.0, 4.0) for D in (1e-4, 1e-3, 1e-2, 5e-2)]
for (w, p, D) in plan:
    row = case(w, p, D)
    res['cases'].append(row)
    kD = e.K0 * D
    print("%s w=%g p=%+.3f D=%.0e N=%d floor=%s  C=%s [%.0f s]" % (POL, w, p, D, row['N'], ' '.join('%.5e' % x['floor'] for x in row['angles']),
          ' '.join('%.4f' % (x['floor'] * np.sqrt(e.K0 * w) / kD ** 1.5) for x in row['angles']), time.time() - t0), flush=True)
    json.dump(res, open(fn, 'w'))
# mesh convergence (two extra meshes) — selected cases
res['mesh'] = []
for (w, p, D) in ((2.0, 0.5, 1e-4), (2.0, 0.5, 1e-2), (2.0, 0.25, 1e-3), (2.0, 0.75, 1e-3)):
    for (hmax, hminf, r) in ((1 / 100, 1e-3, 1.4), (1 / 200, 1e-4, 1.2), (1 / 400, 1e-5, 1.15)):
        row = case(w, p, D, hmax, hminf, r)
        res['mesh'].append(dict(w=w, p=p, D=D, hmax=hmax, hminf=hminf, r=r, N=row['N'], floor=[x['floor'] for x in row['angles']]))
        print("mesh %s w=%g p=%.2f D=%.0e hmax=1/%d hmin=%.0e D r=%.2f N=%d floor=%s" % (POL, w, p, D, round(1 / hmax), hminf, r, row['N'], ' '.join('%.6e' % x['floor'] for x in row['angles'])), flush=True)
        json.dump(res, open(fn, 'w'))
print("done %.0f s" % (time.time() - t0))
