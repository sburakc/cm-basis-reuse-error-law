# -*- coding: utf-8 -*-
"""run_ngsolve.py — run of the second solver (NGSolve): EFIE solution for the given mesh files, six excitations (+ mirrored incidence),
two-component complex far field on the sphere (rwg3d.py convention), mode-free floor tau, optical theorem.
This script does NOT read the results of the first code; the comparison is done separately.
Usage: python drivers/run_ngsolve.py bonus order mesh_name1 [mesh_name2 ...]      (mesh: mesh/<name>.npz -> V, T)
Output: results/ng_<name>_o<order>_b<bonus>.json (+ .npz)
"""
import json, os, sys, time, resource
import numpy as np
THIS = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(THIS, "..", "src"))
os.makedirs(os.path.join(THIS, "..", "results"), exist_ok=True)
import ngsolve_efie as ne

bonus = int(sys.argv[1]); order = int(sys.argv[2])
kq = ne.sphere(28, 56)
rhi, ehi = ne.excitation_list()
NAME = [u[0] for u in ne.EXCITATIONS]
for name in sys.argv[3:]:
    t0 = time.time()
    z = np.load(os.path.join(THIS, "..", "mesh", name + ".npz"))
    ng_mesh = ne.ngmesh_from(z["V"], z["T"])
    Y = ne.matrix(ng_mesh, order, bonus)
    r = ne.solution_full(Y, kq, rhi, ehi)
    gs = [abs(ne.backscatter(Y, rhi[i], ehi[i], r["I"][:, i])) for i in range(len(NAME))]
    out = dict(mesh=name, order=order, bonus=bonus, date=time.strftime("%F %T"), excitation=NAME, triangle=int(len(z["T"])), node=int(len(z["V"])),
               free=int(len(Y["free"])), asym=Y["asym"], tau=list(r["tau"]), normF=list(r["normF"]), optical=list(r["optical"]),
               optical_dev_max=float(np.abs(r["optical"] - 1).max()), residual=r["residual"], field=r["field"], backscatter_abs=gs,
               elapsed_s=time.time() - t0, memory_max_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9)
    outbase = os.path.join(THIS, "..", "results", "ng_%s_o%d_b%d" % (name, order, bonus))
    json.dump(out, open(outbase + ".json", "w"), indent=1, default=float)
    np.savez(outbase + ".npz", Ft=r["Ft"], Fp=r["Fp"], Ft_mirror=r["Ft_mirror"], Fp_mirror=r["Fp_mirror"], tau=r["tau"], w=kq["w"])
    print("%s: free %d, tau %s, optical dev %.1e, elapsed %.1f s, memory %.2f GB" % (name, len(Y["free"]), " ".join("%.4e" % v for v in r["tau"]), out["optical_dev_max"], out["elapsed_s"], out["memory_max_GB"]), flush=True)
    del Y, r, ng_mesh
