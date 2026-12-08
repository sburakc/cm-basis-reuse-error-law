# -*- coding: utf-8 -*-
"""polygon_cost.py — Task 7: cost of a sweep with many excitations / many geometries (wall-clock time, measured on this machine).
Sweep: K changes (flap on the full edge, list of Delta) x M plane-wave excitations (random directions on the upper half sphere, two polarizations).
Paths (for each B_k, Z_B is filled and factorized; this is COMMON to both paths):
  FULL   : for each excitation V_B, forward-backward substitution, far field S_B I.
  REUSE  : a single time U = Re(S_B^H G_N), P = U^T Z_B^{-1} U (N substitutions); for each excitation a = I_N^T V_A, f = P a, pattern G_N f.
  MODES OF B (comparison): for each B_k the CM are recomputed (ex3d.cm_compute).
Usage: python drivers/polygon_cost.py level [D1,D2,...]   ->  results/polygon/cost_d<level>.json"""
import sys, time, os, platform
import numpy as np, scipy.linalg as sla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
import polygon_engine as bm                                   # noqa: E402
from polygon_engine import rw, ex3d, geo

DEL = [0.015, 0.02, 0.025, 0.03, 0.035, 0.04, 0.05, 0.06, 0.07, 0.08, 0.1]
ML = [1, 6, 20, 51, 100, 300, 1000, 3000]
PART = 500


def elapsed(fn, repeat=1):
    best = np.inf; out = None
    for _ in range(repeat):
        t = time.perf_counter(); out = fn(); best = min(best, time.perf_counter() - t)
    return best, out


def excitations(M, rng):
    u = rng.uniform(0.2, 1.0, M); ph = rng.uniform(0, 2 * np.pi, M); st = np.sqrt(1 - u ** 2)
    rh = np.stack([st * np.cos(ph), st * np.sin(ph), u], 1)
    thh = np.stack([u * np.cos(ph), u * np.sin(ph), -st], 1); phh = np.stack([-np.sin(ph), np.cos(ph), 0 * ph], 1)
    pol = rng.integers(0, 2, M)[:, None]
    return rh, np.where(pol == 0, thh, phh)


def V_part(mesh, rh, eh):
    return np.concatenate([rw.V_plane(mesh, rh[i:i + PART], eh[i:i + PART]) for i in range(0, len(rh), PART)], 1)


def run(level):
    rng = np.random.default_rng(7)
    frm = geo.Frame()
    rhi, ehi = ex3d.excitation_list()
    out = dict(level=level, date=time.strftime("%F %T"), machine=platform.platform(), cpu=os.cpu_count(), NPROC=bm.NPROC, Delta=DEL, M=ML, case={},
               load_start=list(os.getloadavg()), blas_threads=os.environ.get("VECLIB_MAXIMUM_THREADS"))
    # A: fill from scratch (no cache) + CM
    m = geo.mesh_A(frm, level, ports=tuple(bm.ports(1.0).values()))
    kq = bm.sphere_sec(np.linalg.norm(frm.A, axis=1).max() + 0.2)
    t0 = time.perf_counter(); Ay = bm.build(m["V"], m["T"], kq, cache=None, log=lambda *a: None); tA = time.perf_counter() - t0
    A = bm.build_A(frm, level)                                    # from the cache (for fields such as the ports)
    tcm, cm = elapsed(lambda: bm.cm_A(A, rhi, ehi))
    tluA, luA = elapsed(lambda: sla.lu_factor(A["Z"]))
    Na = cm["N_a"]
    out["A"] = dict(RWG=A["mesh"].N, triangle=len(A["mesh"].T), fill_build_s=tA, cm_s=tcm, lu_s=tluA, N_a=Na, N_max=cm["N_max"])
    print("A: RWG %d | fill+set-up %.1f s | CM %.1f s | LU %.2f s | N_a %d" % (A["mesh"].N, tA, tcm, tluA, Na), flush=True)
    G = np.ascontiguousarray(cm["Gc"][:, :Na]); Ic = np.ascontiguousarray(cm["Icm"][:, :Na])
    rhM, ehM = excitations(max(ML), rng)
    tVA_M, VA_all = elapsed(lambda: V_part(A["mesh"], rhM, ehM))
    out["A"]["V_A_s_Mmax"] = tVA_M
    for D in DEL:
        nt = max(2, int(round(D / geo.H_E[level]))) if D <= 0.03 + 1e-12 else None
        t0 = time.perf_counter(); B = bm.flapped(A, D, np.pi / 2, n_uniform=nt, log=lambda *a: None); tB = time.perf_counter() - t0
        NB = B["mesh"].N
        tlu, lu = elapsed(lambda: sla.lu_factor(B["Z"]))
        tVB_M, VB_all = elapsed(lambda: V_part(B["mesh"], rhM, ehM))
        # set-up of the reuse
        tU, U = elapsed(lambda: (B["S"].conj().T @ G).real)
        tP, P = elapsed(lambda: U.T @ sla.lu_solve(lu, U.astype(complex)))
        # the modes of B itself (comparison)
        tcmB, _ = elapsed(lambda: ex3d.cm_compute(B["Z"], B["S"]))
        rec = dict(RWG_B=NB, build_inner_ice_s=tB, lu_s=tlu, V_B_s_Mmax=tVB_M, U_s=tU, P_s=tP, cmB_s=tcmB, M={})
        for M in ML:
            VB = np.ascontiguousarray(VB_all[:, :M]); VA = np.ascontiguousarray(VA_all[:, :M])
            odd = 3 if M <= 300 else 1
            ts, I = elapsed(lambda: sla.lu_solve(lu, VB), odd)
            tf, F = elapsed(lambda: B["S"] @ I, odd)
            ta, a = elapsed(lambda: Ic.T @ VA, odd)
            tp, f = elapsed(lambda: P @ a, odd)
            tg, Fr = elapsed(lambda: G @ f, odd)
            error = np.linalg.norm(Fr - F, axis=0) / np.linalg.norm(F, axis=0)
            rec["M"]["%d" % M] = dict(substitution_s=ts, far_field_s=tf, a_s=ta, Pa_s=tp, pattern_s=tg, V_B_s=tVB_M * M / max(ML), V_A_s=tVA_M * M / max(ML),
                                      error_median=float(np.median(error)), error_max=float(error.max()))
        # break-even: N substitutions + U  =  M (substitution + far field - a - Pa - pattern)
        r = rec["M"]["%d" % max(ML)]
        unit_full = (r["substitution_s"] + r["far_field_s"]) / max(ML); unit_yk = (r["a_s"] + r["Pa_s"] + r["pattern_s"]) / max(ML)
        rec["breakeven_M_batch"] = (tU + tP) / (unit_full - unit_yk)
        r1 = rec["M"]["1"]
        rec["breakeven_M_onebyone"] = (tU + tP) / (r1["substitution_s"] + r1["far_field_s"] - r1["a_s"] - r1["Pa_s"] - r1["pattern_s"])
        rec["unit_full_ms"] = 1e3 * unit_full; rec["unit_reuse_ms"] = 1e3 * unit_yk
        out["case"]["D%g" % D] = rec
        bm.jsave("cost_d%d.json" % level, out)
        print("D=%g: RWG %d | set-up (nested) %.1f s, LU %.2f s | U %.3f s, P %.3f s, CM(B) %.1f s | M=%d: substitution %.3f s + far field %.3f s  <->  a %.4f + Pa %.4f + pattern %.4f s | break-even M* batch %.0f, one by one %.0f | median error %.3e"
              % (D, NB, tB, tlu, tU, tP, tcmB, max(ML), r["substitution_s"], r["far_field_s"], r["a_s"], r["Pa_s"], r["pattern_s"], rec["breakeven_M_batch"], rec["breakeven_M_onebyone"], r["error_median"]), flush=True)
        del B, lu, VB_all
    # totals: K = len(DEL) geometries x M excitations
    top = {}
    for M in ML:
        avg = sum(out["case"]["D%g" % D]["build_inner_ice_s"] + out["case"]["D%g" % D]["lu_s"] for D in DEL)
        full = avg + sum(out["case"]["D%g" % D]["M"]["%d" % M][k] for D in DEL for k in ("substitution_s", "far_field_s", "V_B_s"))
        yk = avg + sum(out["case"]["D%g" % D]["U_s"] + out["case"]["D%g" % D]["P_s"] for D in DEL) + sum(out["case"]["D%g" % D]["M"]["%d" % M][k] for D in DEL for k in ("a_s", "Pa_s", "pattern_s")) + out["A"]["V_A_s_Mmax"] * M / max(ML)
        solution_full = full - avg; solution_yk = yk - avg
        top["%d" % M] = dict(shared_fill_lu_s=avg, full_s=full, reuse_s=yk, ratio=full / yk, solution_full_s=solution_full, solution_reuse_s=solution_yk, solution_ratio=solution_full / solution_yk,
                             modesB_s=avg + sum(out["case"]["D%g" % D]["cmB_s"] for D in DEL))
        print("K=%d, M=%d: common %.1f s | FULL %.1f s, REUSE %.1f s (ratio %.2f) | solution stage %.2f <-> %.2f s (ratio %.1f)" % (len(DEL), M, avg, full, yk, full / yk, solution_full, solution_yk, solution_full / solution_yk), flush=True)
    out["total"] = top; out["load_end"] = list(os.getloadavg())
    bm.jsave("cost_d%d.json" % level, out)


if __name__ == "__main__":
    if len(sys.argv) > 2:
        DEL[:] = [float(x) for x in sys.argv[2].split(",")]
    run(int(sys.argv[1]))
