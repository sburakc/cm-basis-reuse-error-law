# -*- coding: utf-8 -*-
"""make_tables.py -- the numbers quoted in the text (out/numbers.tex, LaTeX macros) and the table bodies (out/tab_*.tex), all from the json data.

NO new computation: this script only reads the existing json files, formats them and evaluates the closed forms.
Data folder (read only):  data/
Rounding rule:  bounds given with "<=" are rounded UP, those given with ">=" are rounded DOWN (upper(), lower());
                other numbers to the nearest.  Next to each macro its source (json file, key) is written as a comment.
Run:  python tables/make_tables.py      (output: tables/out/numbers.tex, tables/out/tab_*.tex, tables/out/make_tables_log.txt)
"""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = os.path.normpath(os.path.join(HERE, "out"))                # generated LaTeX files
os.makedirs(TEX, exist_ok=True)
PILOT = os.path.normpath(os.path.join(HERE, "..", "data"))      # the published json data

MACROS = []          # (name, value_tex, source)
LOG = []


def J(*route):
    return json.load(open(os.path.join(PILOT, *route)))


def upper(x, nd):
    """Round UP to nd decimal places."""
    f = 10 ** nd
    return math.ceil(x * f - 1e-12) / f


def lower(x, nd):
    f = 10 ** nd
    return math.floor(x * f + 1e-12) / f


def fix(x, nd):
    return ("%." + str(nd) + "f") % x


def sci(x, nd=1, round_=None):
    """Scientific notation (math mode): a\\times10^{b}.  rounding = 'upper' / 'lower' / None."""
    if x == 0:
        return "0"
    b = int(math.floor(math.log10(abs(x))))
    a = x / 10 ** b
    if round_ == "upper":
        a = upper(a, nd)
    elif round_ == "lower":
        a = lower(a, nd)
    else:
        a = round(a, nd)
    if a >= 10:
        a /= 10; b += 1
    return ("%." + str(nd) + "f\\times10^{%d}") % (a, b)


def macro(name, value, source):
    MACROS.append((name, value, source))


def D_p(p):
    return (1 - p) ** (1 - p) * (1 + p) ** (1 + p)


def Qp(p):
    return (2 * p / 3) * (1 - p) ** ((3 * p - 1) / 2) * (1 + p) ** (-(3 * p + 1) / 2)


def q2p(p):
    return math.pi * p * p * (1 - p * p) / D_p(p) ** 2


def C_TM(p, th):
    ph0 = math.pi / 2 + math.radians(th)
    return math.sqrt(2 * math.pi) * Qp(p) * math.sqrt((math.sin(ph0 / 2) ** 2 + math.sin(ph0) ** 2) / math.sin(ph0))


def C_TE0(p, th):
    ph0 = math.pi / 2 + math.radians(th)
    return math.sqrt(2 * math.pi) * Qp(p) * math.sqrt((math.cos(ph0 / 2) ** 2 + math.cos(ph0) ** 2) / math.sin(ph0))


def writeout(file, lines):
    with open(os.path.join(TEX, file), "w") as f:
        f.write("\n".join(lines) + "\n")
    LOG.append("written: out/%s (%d lines)" % (file, len(lines)))


# =====================================================================================================================
# 1. Theory (Section 4, Appendix A)
# =====================================================================================================================
def theory2d():
    tm = J("theory2d", "results", "t1_tm_comparison.json")
    sj = J("theory2d", "results", "figure_theory_numbers.json")
    te0 = J("theory2d", "results", "te_pred.json")
    kk = [r for r in tm["edge_coef"] if r["w"] == 2.0]
    v = max(abs(complex(r["ratio_re"], r["ratio_im"]) - 1) for r in kk)
    macro("KAratioTM", fix(upper(v, 3), 3), "theory2d/results/t1_tm_comparison.json edge_coef (w = 2): max |ratio - 1| = %.5f, rounded up" % v)
    macro("QQuarter", fix(Qp(0.25), 4), "closed form Q(1/4) = %.6f" % Qp(0.25))
    macro("QHalf", fix(Qp(0.5), 4), "closed form Q(1/2) = %.6f" % Qp(0.5))
    macro("QTwoThird", fix(Qp(2 / 3), 4), "closed form Q(2/3) = %.6f" % Qp(2 / 3))
    macro("QThreeQuarter", fix(Qp(0.75), 4), "closed form Q(3/4) = %.6f" % Qp(0.75))
    for name, th in (("CTMzero", 0), ("CTMthirty", 30), ("CTMsixty", 60)):
        c = C_TM(0.5, th)
        cj = [r["C_leading"] for r in tm["floor"] if r["w"] == 2.0 and r["p"] == 0.5 and r["theta"] == th][0]
        assert abs(c / cj - 1) < 1e-12
        macro(name, fix(c, 4), "closed form C_TM(p = 1/2, theta_i = %d) = %.6f; json C_leading matches" % (th, c))
    for name, th in (("CTEPzeroA", 0), ("CTEPzeroB", 30), ("CTEPzeroC", 60)):
        c = C_TE0(0.5, th)
        cj = [r["C0"] for r in te0["w2_p0.50"] if r["theta"] == th][0]
        assert abs(c / cj - 1) < 1e-12
        macro(name, fix(c, 4), "closed form C_TE^(0)(p = 1/2, theta_i = %d) = %.6f; same as C0 in theory2d/results/te_pred.json" % (th, c))
    qe = sj["Q_max"]
    macro("QmaxVal", fix(qe["Q"], 4), "theory2d/results/figure_theory_numbers.json Q_max.Q = %.6f" % qe["Q"])
    macro("QmaxP", fix(qe["p"], 3), "same source, p = %.5f" % qe["p"])
    macro("QmaxDeg", fix(qe["angle_deg"], 1), "same source, angle_deg = %.3f" % qe["angle_deg"])
    macro("Ipsi", fix(te0["w2_p0.50"][0]["I_psi_over_pi"], 4), "theory2d/results/te_pred.json w2_p0.50[0].I_psi_over_pi = %.6f" % te0["w2_p0.50"][0]["I_psi_over_pi"])


# =====================================================================================================================
# 2. Two-dimensional validation (Section 5)
# =====================================================================================================================
def _nmin(eps, tol):
    for n, e in enumerate(eps):
        if e <= tol:
            return n + 1
    return None


def two_dim():
    K0 = 2 * math.pi
    mp = J("results", "mp_summary.json")
    hk = J("results", "verdict.json")
    bA = J("results", "info_A.json")
    summ = J("results", "summary.json")
    tm = J("theory2d", "results", "t1_tm_comparison.json")
    te = J("theory2d", "results", "t1_te_comparison.json")
    teh = J("theory2d", "results", "te_verdict.json")
    teo = J("theory2d", "results", "te_pred.json")
    tecm = J("theory2d", "results", "te_cm.json")
    stm = J("theory2d", "results", "test_engine_tm.json")
    ste = J("theory2d", "results", "test_engine_te.json")
    t3 = J("theory2d", "results", "t3_curve.json")
    sj = J("theory2d", "results", "figure_theory_numbers.json")

    # --- 5.1 discretization and checks
    macro("HinvPilot", "%d" % bA["hinv"], "results/info_A.json hinv")
    macro("NcellA", "%d" % bA["N_h_A"], "results/info_A.json N_h_A")
    macro("MFourier", "%d" % bA["M"], "results/info_A.json M (|m| <= M cylindrical harmonics)")
    macro("NallA", "%d" % bA["N_all"], "results/info_A.json N_all (number of modes solved in double precision)")
    for name, src, et in (("CylTM", stm, "theory2d/results/test_engine_tm.json"), ("CylTE", ste, "theory2d/results/test_engine_te.json")):
        for h, r in zip("ABC", src["cylinder"]):
            macro(name + h, sci(r["error"], 1), "%s cylinder N = %d: error = %.3e" % (et, r["N"], r["error"]))
    fine = [r for r in stm["grading"] if abs(r["r"] - 1.15) < 1e-9]
    v = max(abs(t / p - 1) for r in fine for t, p in zip(r["floor"], r["pilot_richardson"]))
    macro("GradedVsUniform", sci(v, 1, "upper"), "theory2d/results/test_engine_tm.json grading (r = 1.15, three Delta, three angles): max |floor/pilot_richardson - 1| = %.3e, rounded up" % v)
    macro("SubsetAllModes", sci(hk["G1_max"], 1, "upper"), "results/verdict.json G1_max = %.3e (shortened B, all modes), rounded up" % hk["G1_max"])
    v7 = [a["eps"][6] for c in summ if c["family"] == "iii" for a in c["angles"][:3]]
    macro("SubsetNsevenMin", sci(min(v7), 1, "lower"), "results/summary.json family iii, angles[0:3], eps[6] (N = 7): min = %.3e, rounded down" % min(v7))
    macro("SubsetNsevenMax", sci(max(v7), 1, "upper"), "same source: max = %.3e, rounded up" % max(v7))

    # --- 5.2 decay and floor (mp_summary: modes with 220 digits)
    def getcase(name):
        return [c for c in mp if c["name"] == name][0]
    a = getcase("i_D0.50")["angles"][0]
    assert a["theta"] == 0.0 and not a["below"]
    for N, name in ((7, "InplaneNseven"), (11, "InplaneNeleven"), (15, "InplaneNfifteen"), (21, "InplaneNtwentyone")):
        e = a["eps"][N - 1]
        macro(name, (fix(e, 3) if e > 0.05 else sci(e, 1)), "results/mp_summary.json i_D0.50 angles[0] (theta = 0) eps[%d] = %.4e" % (N - 1, e))
    v = max(x["eps"][59] for c in mp if c["family"] in ("i", "iii", "A") for x in c["angles"])
    macro("InplaneNsixty", sci(v, 1, "upper"), "results/mp_summary.json family A, i, iii: max eps[59] (N = 60, eight incidences) = %.3e, rounded up" % v)
    kan = [c for c in mp if c["family"] in ("ii90", "ii45")]
    v = max(abs(x["eps"][59] / x["eps_limit"] - 1) for c in kan for x in c["angles"])
    macro("FloorTailMax", sci(v, 1, "upper"), "results/mp_summary.json family ii90, ii45 (12 cases x 8 incidences): max |eps[59]/eps_limit - 1| = %.3e, rounded up" % v)
    v = max(abs(x["eps"][6] / x["eps_limit"] - 1) for c in kan if c["family"] == "ii90" and c["D"] in (0.05, 0.1, 0.2) for x in c["angles"][:3])
    macro("FloorNsevenDev", fix(upper(100 * v, 1), 1), "results/mp_summary.json ii90, Delta = 0.05, 0.1, 0.2, theta = 0, 30, 60: max |eps[6]/eps_limit - 1| = %.4f (percent, rounded up)" % v)
    # Table: floor and mode numbers
    body = []
    for D in (0.01, 0.02, 0.05, 0.1, 0.2, 0.5):
        c = getcase("ii90_D%.2f" % D); u = getcase("i_D%.2f" % D)
        tau = [x["eps_limit"] for x in c["angles"][:3]]
        assert [x["theta"] for x in c["angles"][:3]] == [0.0, 30.0, 60.0]
        n1 = max(next(n + 1 for n in range(60) if all(abs(x["eps"][m] / x["eps_limit"] - 1) <= 0.01 for m in range(n, 60))) for x in c["angles"][:3])
        n2 = max(_nmin(x["eps"], 1e-2) for x in u["angles"][:3]); n4 = max(_nmin(x["eps"], 1e-4) for x in u["angles"][:3])
        body.append("    $%g$ & $%s$ & $%s$ & $%s$ & $%d$ & $%d$ & $%d$ \\\\" % (D, sci(tau[0], 2), sci(tau[1], 2), sci(tau[2], 2), n1, n2, n4)
                   + "  %% SOURCE: mp_summary ii90_D%.2f eps_limit = %.4e / %.4e / %.4e; i_D%.2f eps" % (D, tau[0], tau[1], tau[2], D))
    writeout("tab_floor2d.tex", [
        "% out/tab_floor2d.tex -- GENERATED by tables/make_tables.py two_dim().  Source: data/results/mp_summary.json (w = 2 lambda, TM, h = lambda/400).",
        "\\begin{table}[t]", "  \\centering",
        "  \\caption{Strip of width $w=2\\lambda$, TM case. Floor $\\tau$ of the reused basis for the perpendicular flap, and numbers of modes. "
        "$N_{1\\%}$ is the number of modes from which $\\varepsilon(N)$ stays within $1\\%$ of $\\tau$. "
        "$N_{-2}$ and $N_{-4}$ are the numbers of modes for which the error of the in-plane extension falls below $10^{-2}$ and $10^{-4}$. "
        "The numbers of modes are the largest values over the three angles of incidence.}",
        "  \\label{tab:floor2d}", "  \\small",
        "  \\begin{tabular}{@{}lcccccc@{}}", "    \\toprule",
        "    & \\multicolumn{4}{c}{Perpendicular flap} & \\multicolumn{2}{c}{In-plane extension} \\\\",
        "    \\cmidrule(lr){2-5}\\cmidrule(l){6-7}",
        "    $\\Delta/\\lambda$ & $\\tau$, $\\theta_i=0^\\circ$ & $\\tau$, $30^\\circ$ & $\\tau$, $60^\\circ$ & $N_{1\\%}$ & $N_{-2}$ & $N_{-4}$ \\\\", "    \\midrule"]
        + body + ["    \\bottomrule", "  \\end{tabular}", "\\end{table}"])
    aA = getcase("A_own")
    macro("NminAtwo", "%d" % max(_nmin(x["eps"], 1e-2) for x in aA["angles"][:3]), "results/mp_summary.json A_own: N for eps <= 1e-2 (three angles, max)")
    macro("NminAfour", "%d" % max(_nmin(x["eps"], 1e-4) for x in aA["angles"][:3]), "results/mp_summary.json A_own: N for eps <= 1e-4 (three angles, max)")

    # --- 5.3 TM closed form
    def tab(d, w, p):
        return sorted([t for t in d["floor"] if t["w"] == w and abs(t["p"] - p) < 1e-9], key=lambda t: (t["D"], t["theta"]))
    r2 = tab(tm, 2.0, 0.5)
    body = []
    for D in (1e-5, 1e-4, 1e-3, 1e-2, 2e-2, 5e-2, 0.1):
        rr = [t for t in r2 if abs(t["D"] - D) < 1e-12]
        assert [t["theta"] for t in rr] == [0.0, 30.0, 60.0]
        Ds = {1e-5: "10^{-5}", 1e-4: "10^{-4}", 1e-3: "10^{-3}"}.get(D, "%g" % D)
        body.append("    $%s$ & " % Ds + " & ".join("$%.4f$" % t["C_mom"] for t in rr) + " & " + " & ".join("$%.4f$" % (t["leading"] / t["mom"]) for t in rr)
                   + " & " + " & ".join("$%.4f$" % (t["second"] / t["mom"]) for t in rr) + " \\\\"
                   + "  %% SOURCE: t1_tm_comparison floor (w = 2, p = 0.5, D = %g): C_mom; leading/mom; second/mom" % D)
    writeout("tab_tm.tex", [
        "% out/tab_tm.tex -- GENERATED by tables/make_tables.py two_dim().  Source: data/theory2d/results/t1_tm_comparison.json \"floor\".",
        "\\begin{table}[t]", "  \\centering",
        "  \\caption{TM case, $w=2\\lambda$, perpendicular flap. Constant $C$ of the computed floor and ratios of the closed forms to the "
        "computed floor. The leading-order form is \\eqref{eq:law} and the second-order form is the two-term form \\eqref{eq:twoterm}. "
        "The three columns of each group are for $\\theta_i=0^\\circ$, $30^\\circ$ and $60^\\circ$.}",
        "  \\label{tab:tm}", "  \\small", "  \\setlength{\\tabcolsep}{4.5pt}",
        "  \\begin{tabular}{@{}lccccccccc@{}}", "    \\toprule",
        "    & \\multicolumn{3}{c}{$C$, method of moments} & \\multicolumn{3}{c}{Leading order / MoM} & \\multicolumn{3}{c}{Second order / MoM} \\\\",
        "    \\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(l){8-10}",
        "    $\\Delta/\\lambda$ & $0^\\circ$ & $30^\\circ$ & $60^\\circ$ & $0^\\circ$ & $30^\\circ$ & $60^\\circ$ & $0^\\circ$ & $30^\\circ$ & $60^\\circ$ \\\\", "    \\midrule"]
        + body + ["    \\bottomrule", "  \\end{tabular}", "\\end{table}"])
    def dev(rows, column, Dset):
        return max(abs(t[column] / t["mom"] - 1) for t in rows if any(abs(t["D"] - D) < 1e-12 for D in Dset))
    v = dev(r2, "leading", (1e-5,))
    macro("TMleadDev", fix(upper(100 * v, 2), 2), "t1_tm_comparison floor (w = 2, p = 0.5, D = 1e-5): max |leading/mom - 1| = %.5f (percent, rounded up)" % v)
    for name, Ds in (("TMsecDevA", (1e-5, 1e-4, 2e-4, 5e-4, 1e-3, 2.5e-3)), ("TMsecDevB", (1e-2,)), ("TMsecDevC", (2e-2,)), ("TMsecDevD", (5e-2,)), ("TMsecDevE", (0.1,))):
        v = dev(r2, "second", Ds)
        macro(name, fix(upper(100 * v, 2), 2) if name.endswith("A") else fix(upper(100 * v, 1), 1), "t1_tm_comparison floor (w = 2, p = 0.5, D in %s): max |second/mom - 1| = %.5f (percent, rounded up)" % (str(Ds), v))
    v = dev(r2, "semi_analytic", (1e-5, 1e-4, 2e-4, 5e-4, 1e-3))
    macro("TMsemiDev", fix(upper(100 * v, 2), 2), "t1_tm_comparison floor (w = 2, p = 0.5, D <= 1e-3): max |semi_analytic/mom - 1| = %.5f (percent, rounded up)" % v)
    u0 = [u for u in tm["exponent"] if abs(u["D0"] - 1e-5) < 1e-12][0]
    macro("TMexpLocal", fix(max(u0["mom"]), 2), "t1_tm_comparison exponent (D0 = 1e-5, D1 = 1e-4) mom = %s; two decimal" % str(["%.4f" % x for x in u0["mom"]]))
    u1 = [u for u in tm["exponent"] if abs(u["D0"] - 1e-2) < 1e-12][0]
    macro("TMexpLocalB", "%s" % fix(max(u1["mom"]), 2), "t1_tm_comparison exponent (D0 = 0.01, D1 = 0.02) mom = %s; max, two decimal" % str(["%.4f" % x for x in u1["mom"]]))
    for name, w in (("TMwOneDev", 1.0), ("TMwFourDev", 4.0)):
        v = dev(tab(tm, w, 0.5), "second", (1e-4,))
        macro(name, fix(upper(100 * v, 1), 1), "t1_tm_comparison floor (w = %g, p = 0.5, D = 1e-4): max |second/mom - 1| = %.5f (percent, rounded up)" % (w, v))
    v = max(dev(tab(tm, w, 0.5), "semi_analytic", (1e-4, 1e-3)) for w in (1.0, 2.0, 4.0))
    macro("TMsemiDevW", fix(upper(100 * v, 2), 2), "t1_tm_comparison floor (w = 1, 2, 4; p = 0.5; D = 1e-4, 1e-3): max |semi_analytic/mom - 1| = %.5f (percent, rounded up)" % v)
    kk = [r for r in tm["edge_coef"]]
    for name, w in (("KAratioTMwOne", 1.0), ("KAratioTMwFour", 4.0)):
        v = max(abs(complex(r["ratio_re"], r["ratio_im"]) - 1) for r in kk if r["w"] == w)
        macro(name, fix(upper(v, 3), 3), "t1_tm_comparison edge_coef (w = %g): max |K^A/K_e - 1| = %.5f, rounded up" % (w, v))

    g0 = [g for g in tm["amplitude"] if abs(g["p"] - 0.5) < 1e-12 and abs(g["D"] - 1e-5) < 1e-15 and g["theta"] == 0.0][0]
    share = g0["outer_norm"] ** 2 / (g0["outer_norm"] ** 2 + g0["inner_norm"] ** 2)
    macro("OddShare", fix(share, 3), "t1_tm_comparison amplitude (p = 0.5, D = 1e-5, theta = 0): outer_norm^2/(outer_norm^2 + inner_norm^2) = %.4f (theory 1/3)" % share)
    # --- 5.4 flap angle
    for name, key in (("QdevTM", "Q_mom_TM"), ("QdevTE", "Q_mom_TE")):
        v = max(abs(q / qk - 1) for q, qk in zip(sj[key]["Q"], sj[key]["Q_closed"]))
        macro(name, fix(upper(100 * v, 2), 2), "theory2d/results/figure_theory_numbers.json %s: max |Q/Q_closed - 1| = %.5f (six angles; percent, rounded up)" % (key, v))
    neg = [t for t in tab(tm, 2.0, -0.5) if t["theta"] == 0.0]
    pos = [t for t in r2 if t["theta"] == 0.0]
    for name, D in (("CnegA", 1e-4), ("CnegB", 1e-2)):
        macro(name, fix([t for t in neg if abs(t["D"] - D) < 1e-12][0]["C_mom"], 4), "t1_tm_comparison floor (w = 2, p = -0.5, theta = 0, D = %g) C_mom" % D)
        macro(name.replace("neg", "pos"), fix([t for t in pos if abs(t["D"] - D) < 1e-12][0]["C_mom"], 4), "t1_tm_comparison floor (w = 2, p = 0.5, theta = 0, D = %g) C_mom" % D)

    # --- 5.5 TE (prediction fixed before the runs)
    body = []
    sep = {r["theta"]: r for r in teh["posthoc_decomposition"] if r["w"] == 2.0}
    for m in teh["meas"]:
        th = m["theta"]; a = sep[th]
        c1 = [r for r in teo["w2_p0.50"] if r["theta"] == th][0]["C1"]
        assert abs(c1 - m["C_P1"]) < 6e-5
        tk = [t for t in te["floor"] if t["w"] == 2.0 and abs(t["p"] - 0.5) < 1e-12 and abs(t["D"] - 1e-4) < 1e-15 and t["theta"] == th][0]
        assert abs(tk["C_mom"] / m["C"] - 1) < 1e-6
        body.append("    $%d^\\circ$ & $%.2f$ & $%.4f$ & $%.4f$ & $%.3f$ & $%.4f$ & $%.3f$ & $%.3f$ \\\\" % (
            th, m["exponent"], c1, m["C"], m["C"] / c1, tk["mom"] / tk["semi_analytic"], a["norm_ratio"], a["C_mom"] / a["C_P1_normMoM"])
            + "  %% SOURCE: te_verdict meas (exponent = %.4f, C = %.5f), te_pred C1 = %.5f; t1_te_comparison floor (D = 1e-4) mom/semi_analytic = %.5f; te_verdict posthoc_decomposition (norm_ratio = %.5f, C_P1_normMoM = %.5f)" % (
                m["exponent"], m["C"], c1, tk["mom"] / tk["semi_analytic"], a["norm_ratio"], a["C_P1_normMoM"]))
    writeout("tab_te.tex", [
        "% out/tab_te.tex -- GENERATED by tables/make_tables.py two_dim().  Source: data/theory2d/results/te_verdict.json, te_pred.json.",
        "\\begin{table}[t]", "  \\centering",
        "  \\caption{TE case, $w=2\\lambda$, perpendicular flap. The exponent is the least-squares slope over seven values of $\\Delta$ between "
        "$10^{-4}\\lambda$ and $10^{-2}\\lambda$. The constants are evaluated at $\\Delta=10^{-4}\\lambda$. The constant $C_{\\mathrm{TE}}^{(1)}$ of "
        "\\eqref{eq:lawTE1} was fixed before the runs. $R_{1}$ is the ratio of the computed constant to $C_{\\mathrm{TE}}^{(1)}$, and $R_{\\mathrm{sa}}$ is its ratio "
        "to the semi-analytic form. The last two columns were evaluated after the runs. $R_{\\mathrm{n}}$ is the ratio of the computed norm "
        "of the reference pattern to the estimate \\eqref{eq:fAnorm}, and $R_{1}'=R_{1}R_{\\mathrm{n}}$ is the ratio $R_{1}$ when the computed norm is used.}",
        "  \\label{tab:te}", "  \\small",
        "  \\begin{tabular}{@{}lccccccc@{}}", "    \\toprule",
        "    $\\theta_i$ & Exponent & $C_{\\mathrm{TE}}^{(1)}$ & $C$, MoM & $R_{1}$ & $R_{\\mathrm{sa}}$ & $R_{\\mathrm{n}}$ & $R_{1}'$ \\\\", "    \\midrule"]
        + body + ["    \\bottomrule", "  \\end{tabular}", "\\end{table}"])
    e1 = teh["extra"]["EXTRA1"]
    v = max(abs(e1["min"] - 1), abs(e1["max"] - 1))
    _exponent = [o["exponent"] for o in teh["meas"]]
    macro("TEexpMin", fix(lower(min(_exponent), 2), 2), "te_verdict.json meas.exponent (three angles): %s; min (rounded down)" % ", ".join("%.4f" % u for u in _exponent))
    macro("TEexpMax", fix(upper(max(_exponent), 2), 2), "same source: max (rounded up)")
    macro("TEsemiDev", fix(upper(100 * v, 2), 2), "te_verdict extra.EXTRA1 (MoM/semi-analytic, Delta in [1e-4, 1e-3], three angles): min = %.5f, max = %.5f; |.-1| max (percent, rounded up)" % (e1["min"], e1["max"]))
    extra7 = [r for r in teh["extra"]["EXTRA7"] if r["w"] == 1.0 and r["theta"] == 60.0][0]
    macro("TEwOneSixty", fix(extra7["ratio"], 2), "te_verdict extra.EXTRA7 (w = 1, theta = 60): ratio = %.4f" % extra7["ratio"])
    macro("TEslopeSixty", fix(teh["extra"]["EXTRA5"]["slope"][2], 2), "te_verdict extra.EXTRA5 slope[2] (60 degrees) = %.4f; below the predicted 3/2" % teh["extra"]["EXTRA5"]["slope"][2])
    v = max(abs(e / a["modefree"] - 1) for c in tecm["flap"] if abs(c["p"] - 0.5) < 1e-9 for a in c["angles"] for N, e in zip(tecm["NL"], a["eps"]) if N >= 10)
    macro("TEcmFloorDev", sci(v, 1, "upper"), "theory2d/results/te_cm.json flap (p = 0.5; Delta = 0.01..0.2; three angles), N >= 10: max |eps/mode_free - 1| = %.3e, rounded up" % v)
    v = [a["eps"][-1] for c in tecm["extension"] for a in c["angles"]]
    macro("TEcmInplaneMax", sci(max(v), 1, "upper"), "theory2d/results/te_cm.json extension (Delta = 0.01..0.5), N = %d: max eps = %.3e, rounded up" % (tecm["NL"][-1], max(v)))
    macro("TEcmNmodes", "%d" % tecm["NL"][-1], "theory2d/results/te_cm.json NL[-1]")

    # --- 5.6 curved reference
    smp = [a["ratio"] for r in t3["cases"] for a in r["angles"]]
    assert len(smp) == 72
    macro("CurvedRatioMin", fix(lower(min(smp), 3), 3), "theory2d/results/t3_curve.json cases (72 cases) ratio: min = %.4f, rounded down" % min(smp))
    macro("CurvedRatioMax", fix(upper(max(smp), 3), 3), "same source: max = %.4f, rounded up" % max(smp))
    smp2 = [a["ratio"] for r in t3["cases"] if r["D"] <= 0.05 + 1e-12 for a in r["angles"]]
    macro("CurvedRatioMinS", fix(lower(min(smp2), 3), 3), "t3_curve cases (Delta <= 0.05) ratio: min = %.4f, rounded down" % min(smp2))
    macro("CurvedRatioMaxS", fix(upper(max(smp2), 3), 3), "same source: max = %.4f, rounded up" % max(smp2))
    slope = []
    for rc in (2.0, 4.0, 8.0, 16.0):
        rows = sorted([r for r in t3["cases"] if r["rc"] == rc and r["D"] <= 0.05 + 1e-12], key=lambda r: r["D"])
        for j in range(3):
            x = np.log([r["D"] for r in rows]); y = np.log([r["angles"][j]["dF_norm"] for r in rows])
            slope.append(float(np.polyfit(x, y, 1)[0]))
    macro("CurvedExpMin", fix(lower(min(slope), 2), 2), "t3_curve: least-squares slope of ln dF_norm - ln Delta (Delta <= 0.05; 4 radii x 3 angles): min = %.4f (computed in this script), rounded down" % min(slope))
    macro("CurvedExpMax", fix(upper(max(slope), 2), 2), "same: max = %.4f, rounded up" % max(slope))
    r = [x for x in t3["cases"] if x["rc"] == 2.0 and x["D"] == 0.1][0]["angles"][0]
    RL = [6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30]
    macro("CurvedPlateauPred", sci(r["plateau_pred"], 1), "t3_curve rc = 2, D = 0.1, theta = 0: plateau_pred = %.3e" % r["plateau_pred"])
    for name, rr in (("CurvedShoulderA", 12), ("CurvedShoulderB", 16), ("CurvedAfterA", 22), ("CurvedAfterB", 30)):
        macro(name, sci(r["eps_tangent"][RL.index(rr)], 1), "t3_curve rc = 2, D = 0.1, theta = 0: eps_tangent (r = %d) = %.3e" % (rr, r["eps_tangent"][RL.index(rr)]))
    macro("CurvedCircleB", sci(r["eps_circle"][RL.index(16)], 1), "t3_curve rc = 2, D = 0.1, theta = 0: eps_circle (r = 16) = %.3e" % r["eps_circle"][RL.index(16)])
    sv = t3["A"]["2.0"]["sv"]
    macro("CurvedSvA", sci(sv[17], 1), "t3_curve A[2.0].sv[17] (r = 18, s_r/s_1) = %.3e" % sv[17])

    # --- rule of thumb (used in Section 7): w = 2 lambda, 90 degree flap, -20 dB
    for name, th in (("RuleDmaxZero", 0), ("RuleDmaxSixty", 60)):
        C = C_TM(0.5, th)
        d = (0.1 * math.sqrt(K0 * 2.0) / C) ** (2 / 3) / K0
        macro(name, fix(d, 3), "paper eq. (rule): eps_tol = 0.1, w = 2 lambda, C_TM(1/2, %d) = %.4f -> Delta_max/lambda = %.4f (evaluation of the closed form)" % (th, C, d))


# =====================================================================================================================
# 3. Three dimensions (Section 6, Appendix B)
# =====================================================================================================================
UB = ("plate3d", "results")
SG = ("crosscheck3d", "results")
EJ = ("supplement", "results")
FP3 = [0.02, 0.035, 0.05, 0.07, 0.1, 0.2]
UR = ["E1", "E2", "E3", "E4", "E5", "E6"]


def run(L, d, g, D):
    return J(*UB, "run_L%s_d%d_g%d_D%g.json" % (L, d, g, D))


def s6(v, nd=3, carp=1.0):
    return " & ".join(fix(x * carp, nd) for x in v)


def slope(xs, ys):
    """Least-squares slope of ln y - ln x (formula evaluated on the stored values)."""
    return float(np.polyfit(np.log(np.array(xs, float)), np.log(np.array(ys, float)), 1)[0])


def _plateau(records):
    """From the run records (eps_Na, eps_Nb, tau): range of the ratio, max |eps_Nb/tau - 1|, range of tau."""
    r, t, tt = [], [], []
    for k in records:
        for a, b, c in zip(k["eps_Na"], k["eps_Nb"], k["tau"]):
            r.append(b / a); t.append(abs(b / c - 1)); tt.append(c)
    return min(r), max(r), max(t), min(tt), max(tt)


def three_dim():
    dg = J(*UB, "evaluation.json")
    sg = J(*SG, "evaluation.json")
    extra = J(*SG, "extra_analysis.json")
    ob = J(*EJ, "taskB_summary.json")
    mie = J(*UB, "test_mie.json")
    A1 = J(*UB, "flat_plate_1_1_d1.json")
    sa = J(*UB, "prereg_sa.json")

    # ---------------------------------------------------------------- solver and checks
    k2, k3 = mie["sphere"]["2"], mie["sphere"]["3"]
    macro("MieTriA", str(k2["nt"]), "plate3d/results/test_mie.json sphere.2.nt")
    macro("MieTriB", str(k3["nt"]), "test_mie.json sphere.3.nt")
    v = max(k2["E_complex_L2"], k2["H_complex_L2"])
    macro("MieErrA", sci(v, 1, "upper"), "test_mie.json sphere.2 max(E_complex_L2, H_complex_L2) = %.3e, rounded up" % v)
    v = max(k3["E_complex_L2"], k3["H_complex_L2"])
    macro("MieErrB", sci(v, 1, "upper"), "test_mie.json sphere.3 max(E_complex_L2, H_complex_L2) = %.3e, rounded up" % v)
    v = dg["check"]["dReZ_max"]
    macro("PowerBalThree", sci(v, 1, "upper"), "plate3d/results/evaluation.json check.dReZ_max = %.3e (worst of 44 cases), rounded up" % v)
    v = A1["reciprocity_max"]
    macro("RecipThree", sci(v, 1, "upper"), "flat_plate_1_1_d1.json reciprocity_max = %.3e, rounded up" % v)
    macro("TriOne", str(A1["nt"]), "flat_plate_1_1_d1.json nt")
    macro("RWGOne", str(A1["N"]), "flat_plate_1_1_d1.json N")
    cm = A1["cm"]
    Na, Nmax = cm["N_a"], cm["N_max"]
    Nb = min(2 * Na, Nmax)
    macro("NmaxOne", str(Nmax), "flat_plate_1_1_d1.json cm.N_max (|lambda_n| <= 1e8)")
    macro("NaOne", str(Na), "flat_plate_1_1_d1.json cm.N_a (smallest N for which the truncation error of A itself is <= 1e-4)")
    macro("NbOne", str(Nb), "N_b = min(2 N_a, N_max); run_L1x1_d1_g90_D0.02.json N_b = %d" % run("1x1", 1, 90, 0.02)["N_b"])
    assert Nb == run("1x1", 1, 90, 0.02)["N_b"]
    v = cm["diagn"]["orthonorm"]
    macro("OrthoOne", sci(v, 1, "upper"), "flat_plate_1_1_d1.json cm.diagn.orthonorm = %.3e, rounded up" % v)
    res = cm["eigval_residual"]
    last = 0
    for i, x in enumerate(res):
        if x <= 1e-8:
            last = i + 1
        else:
            break
    macro("ResidLastOne", str(last), "flat_plate_1_1_d1.json cm.eigval_residual: number of leading consecutive modes with residual <= 1e-8")
    macro("ResidHighOne", sci(max(res), 1, "upper"), "flat_plate_1_1_d1.json cm.eigval_residual max = %.3e, rounded up" % max(res))
    v = cm["epsA_worst"][Nmax - 1]
    macro("TruncAOne", sci(v, 1, "upper"), "flat_plate_1_1_d1.json cm.epsA_worst[N_max] = %.3e, rounded up" % v)
    kn = A1["edge"]
    mid = 0.5 * (kn["absJJ"][19][0] + kn["absJJ"][20][0])
    macro("EdgeJmid", fix(mid, 2), "flat_plate_1_1_d1.json edge.absJJ (E1), edge middle (cell 20, 21 mean) = %.4f" % mid)
    macro("EdgeJcorner", fix(kn["absJJ"][0][0], 2), "flat_plate_1_1_d1.json edge.absJJ[0] (E1, corner cell) = %.4f" % kn["absJJ"][0][0])
    macro("EdgeJhp", fix(kn["hp_absJJ"][0], 2), "flat_plate_1_1_d1.json edge.hp_absJJ[0] (E1, half plane) = %.4f" % kn["hp_absJJ"][0])
    qq = [r[1] for r in kn["absQQ"]]
    macro("EdgeQmin", fix(min(qq), 1), "flat_plate_1_1_d1.json edge.absQQ (E2) min = %.3f" % min(qq))
    macro("EdgeQmax", fix(max(qq), 1), "flat_plate_1_1_d1.json edge.absQQ (E2) max = %.3f" % max(qq))
    macro("EdgeQhp", fix(kn["hp_absQQ"][1], 2), "flat_plate_1_1_d1.json edge.hp_absQQ[1] (E2, half plane) = %.4f" % kn["hp_absQQ"][1])

    # ---------------------------------------------------------------- plateau table (tab:plateau)
    def read(list_):
        return [J(*y) for y in list_]
    family = [
        ("$1\\lambda\\times1\\lambda$, flap, $90^{\\circ}$", "0.02--0.2", [UB + ("run_L1x1_d1_g90_D%g.json" % D,) for D in FP3]),
        ("$1\\lambda\\times1\\lambda$, flap, $45^{\\circ}$", "0.02--0.2", [UB + ("run_L1x1_d1_g45_D%g.json" % D,) for D in FP3]),
        ("$2\\lambda\\times1\\lambda$, flap, $90^{\\circ}$", "0.02--0.2", [UB + ("run_L2x1_d1_g90_D%g.json" % D,) for D in FP3]),
        ("$1\\lambda\\times2\\lambda$, flap, $90^{\\circ}$", "0.02--0.1", [UB + ("run_L1x2_d1_g90_D%g.json" % D,) for D in (0.02, 0.05, 0.1)]),
        ("$2\\lambda\\times2\\lambda$, flap, $90^{\\circ}$", "0.02--0.1", [EJ + ("taskB_L2x2_d%d_D%g.json" % (d, D),) for d in (1, 11) for D in (0.02, 0.05, 0.1)]),
        ("$1\\lambda\\times1\\lambda$, local flap", "0.02--0.1", [SG + ("local_L1x1_d1_g90_ell0.5_D%g.json" % D,) for D in (0.02, 0.05, 0.1)]),
        ("$1\\lambda\\times1\\lambda$, in-plane", "0.02--0.2", [UB + ("run_L1x1_d1_g0_D%g.json" % D,) for D in FP3]),
        ("$2\\lambda\\times1\\lambda$, in-plane", "0.02, 0.1", [UB + ("run_L2x1_d1_g0_D%g.json" % D,) for D in (0.02, 0.1)]),
    ]
    body = ["% out/tab_plateau.tex -- GENERATED by tables/make_tables.py three_dim().  Source: data/plate3d/results/run_*.json, data/supplement/results/taskB_L2x2_*.json,",
           "%   and data/crosscheck3d/results/local_*.json (fields eps_Na, eps_Nb, tau, N_a, N_b); worst over the six excitations and all values of Delta.",
           "\\begin{table}[t]", "\\centering",
           "\\caption{Dependence of the error on the number of modes in three dimensions. The ratio $\\varepsilon(N_{b})/\\varepsilon(N_{a})$ is given as "
           "its range over the six excitations and over the listed flap lengths. Here $N_{a}$ is the smallest number of modes which represents the "
           "reference plate itself with an error below $10^{-4}$, and $N_{b}$ is the largest number of modes which was used. The local flap has the length $\\ell=0.5\\lambda$.}",
           "\\label{tab:plateau}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
           "\\begin{tabular}{@{}llccccc@{}}", "\\toprule",
           "Structure & $\\Delta/\\lambda$ & $N_{a}$ & $N_{b}$ & $\\varepsilon(N_{b})/\\varepsilon(N_{a})$ & $\\max|\\varepsilon(N_{b})/\\tau-1|$ & $\\max\\tau$ \\\\",
           "\\midrule"]
    PL = {}
    for name, dl, routes in family:
        ks = read(routes)
        r0, r1, t, tmin, tmax = _plateau(ks)
        na = sorted(set(k["N_a"] for k in ks)); nb = sorted(set(k["N_b"] for k in ks))
        assert len(na) == 1 and len(nb) == 1, (name, na, nb)
        PL[name] = (r0, r1, t, tmin, tmax, na[0], nb[0])
        plane = "in-plane" in name
        if plane:
            body.append("%s & %s & %d & %d & %s--%s & --- & $%s$ \\\\" % (name, dl, na[0], nb[0], fix(lower(r0, 3), 3), fix(upper(r1, 3), 3), sci(tmax, 1, "upper")))
        else:
            body.append("%s & %s & %d & %d & %s--%s & $%s$ & $%s$ \\\\" % (name, dl, na[0], nb[0], fix(lower(r0, 3), 3), fix(upper(r1, 3), 3),
                                                                      sci(t, 1, "upper"), sci(tmax, 1)))
        if "local" in name:
            body.append("\\midrule")
    body += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    writeout("tab_plateau.tex", body)

    k1 = "$1\\lambda\\times1\\lambda$, flap, $90^{\\circ}$"
    r0, r1, t, _, _, _, _ = PL[k1]
    v = max(abs(r0 - 1), abs(r1 - 1))
    assert abs(v - dg["O1"]["P1"]["flap_max_abs_epsNb_over_epsNa_minus_1"]) < 1e-9
    macro("PlatOneNa", fix(upper(100 * v, 1), 1), "evaluation.json O1.P1.flap_max_abs_epsNb_over_epsNa_minus_1 = %.5f (6 Delta x 6 excitations), percent, rounded up" % v)
    macro("PlatOneTau", sci(t, 1, "upper"), "evaluation.json O1.P1.flap_max_abs_epsNb_over_tau_minus_1 = %.3e, rounded up" % t)
    k2a = "$2\\lambda\\times1\\lambda$, flap, $90^{\\circ}$"
    r0, r1, t, _, _, na21, nb21 = PL[k2a]
    v = max(abs(r0 - 1), abs(r1 - 1))
    macro("PlatTwoOneNa", fix(upper(100 * v, 1), 1), "run_L2x1_d1_g90_D*.json: max |eps_Nb/eps_Na - 1| = %.5f, percent, rounded up" % v)
    macro("PlatTwoOneTau", sci(t, 1, "upper"), "run_L2x1_d1_g90_D*.json: max |eps_Nb/tau - 1| = %.3e, rounded up" % t)
    macro("NaTwoOne", str(na21), "run_L2x1_d1_g90_*.json N_a"); macro("NbTwoOne", str(nb21), "run_L2x1_d1_g90_*.json N_b")
    k22 = "$2\\lambda\\times2\\lambda$, flap, $90^{\\circ}$"
    r0, r1, t, _, _, na22, nb22 = PL[k22]
    v = max(abs(r0 - 1), abs(r1 - 1))
    macro("PlatTwoTwoNa", fix(upper(100 * v, 1), 1), "taskB_L2x2_d{1,11}_D{0.02,0.05,0.1}.json: max |eps_Nb/eps_Na - 1| = %.5f (six excitations), percent, rounded up" % v)
    macro("PlatTwoTwoTau", sci(t, 1, "upper"), "taskB_L2x2_*.json: max |eps_Nb/tau - 1| = %.3e, rounded up" % t)
    macro("NaTwoTwo", str(na22), "taskB_L2x2_*.json N_a"); macro("NbTwoTwo", str(nb22), "taskB_L2x2_*.json N_b = N_max")
    bk1 = ob["criterion"]["BK1"]["value"]
    v = max(abs(x) for D in ("0.02", "0.05") for x in bk1[D]["eps_Nb_over_eps_Na_minus_1"])
    macro("PlatTwoTwoBind", fix(upper(100 * v, 1), 1), "taskB_summary.json criterion.BK1 (E1, E4; 0.02 and 0.05): max |eps_Nb/eps_Na - 1| = %.5f, percent, rounded up" % v)
    kl = "$1\\lambda\\times1\\lambda$, local flap"
    r0, r1, t, _, _, _, _ = PL[kl]
    v = max(abs(r0 - 1), abs(r1 - 1))
    macro("PlatLocalNa", fix(upper(100 * v, 1), 1), "local_L1x1_d1_g90_ell0.5_D*.json: max |eps_Nb/eps_Na - 1| = %.5f, percent, rounded up" % v)
    macro("PlatLocalTau", sci(t, 1, "upper"), "local_*.json: max |eps_Nb/tau - 1| = %.3e, rounded up" % t)
    ki = "$1\\lambda\\times1\\lambda$, in-plane"
    r0, r1, _, _, tmax, _, _ = PL[ki]
    macro("InplaneThreeMin", fix(r0, 3), "run_L1x1_d1_g0_D*.json: eps_Nb/eps_Na min = %.4f" % r0)
    macro("InplaneThreeMax", fix(upper(r1, 3), 3), "run_L1x1_d1_g0_D*.json: eps_Nb/eps_Na max = %.4f (Delta = 0.2), rounded up" % r1)
    macro("InplaneThreeTau", sci(tmax, 1, "upper"), "run_L1x1_d1_g0_D*.json: tau max = %.3e, rounded up" % tmax)
    assert abs(tmax - dg["O1"]["P1"]["plane_inner_tau_max"]) < 1e-20

    # ---------------------------------------------------------------- amplitude table (tab:3damp)
    K1 = {D: run("1x1", 1, 90, D) for D in FP3}
    K2 = {D: run("1x1", 2, 90, D) for D in [0.01] + FP3}
    sa_p1 = sa["plates"]["P1_1x1_d1"]["90"]
    tau_sa2 = {D: sa_p1["%g" % D]["tau_SA2"] for D in FP3}
    for D in FP3:
        assert max(abs(a / b - 1) for a, b in zip(tau_sa2[D], K1[D]["tau_SA2"])) < 1e-12
    ki1 = J(*UB, "flapthin_L1x1_d2_g90_D0.02.json")
    ki2 = J(*UB, "flapthin2_L1x1_d2_g90_D0.02.json")
    seq = [K1[0.02], K2[0.02], ki1, ki2]
    three = [min(np.diff(k["flap_node"])) for k in seq]
    assert [round(float(u), 6) for u in three] == [0.005, 0.0025, 0.00125, 0.000625], three
    T = [k["tau"] for k in seq]
    ext = [2 * a - b for a, b in zip(T[3], T[2])]
    R = {
        "l1": [a / b for a, b in zip(T[0], tau_sa2[0.02])], "l2": [a / b for a, b in zip(T[1], tau_sa2[0.02])],
        "fin": [a / b for a, b in zip(T[3], tau_sa2[0.02])], "ext": [a / b for a, b in zip(ext, tau_sa2[0.02])],
    }
    assert max(abs(a - b) for a, b in zip(R["l1"], dg["O3"]["level1"]["ratio_SA2"])) < 1e-3
    assert max(abs(a - b) for a, b in zip(R["l2"], dg["O3"]["level2"]["ratio_SA2"])) < 1e-3
    R05 = [a / b for a, b in zip(K1[0.05]["tau"], tau_sa2[0.05])]
    R10 = [a / b for a, b in zip(K1[0.1]["tau"], tau_sa2[0.1])]
    R45 = run("1x1", 1, 45, 0.02)["ratio_tau_SA2"]
    P2 = run("2x1", 1, 90, 0.02)
    RP2 = P2["ratio_tau_SA2"]
    assert max(abs(a - b) for a, b in zip(RP2, dg["O4"]["a_ratio_SA2"])) < 1e-3
    P3 = run("1x2", 1, 90, 0.02)
    RP3 = [a / b for a, b in zip(P3["tau"], P3["tau_SA2"])]
    bk3 = ob["criterion"]["BK3"]["value"]
    yr = sg["B"]
    body = ["% out/tab_3damp.tex -- GENERATED by tables/make_tables.py three_dim().  Sources row by row:",
           "%   tau_sa: plate3d/results/prereg_sa.json plates.P1_1x1_d1.90.<Delta>.tau_SA2 (written before the first run with a flap)",
           "%   tau: run_L1x1_d{1,2}_g90_D0.02.json, flapthin2_L1x1_d2_g90_D0.02.json (tau);  extrapolation: 2 tau(0.000625) - tau(0.00125)",
           "%   2x1, 1x2: run_L2x1_d1_g90_D0.02.json, run_L1x2_d1_g90_D0.02.json;  2x2: supplement/results/taskB_summary.json criterion.BK3.value",
           "%   local flap: crosscheck3d/results/evaluation.json B.<Delta>.ratio",
           "\\begin{table}[t]", "\\centering",
           "\\caption{Floor of the error in three dimensions against the semi-analytic form $\\tau_{\\mathrm{sa}}$ of the first stage. "
           "The flap is perpendicular unless stated otherwise. Level~1 and level~2 are the two meshes of "
           "Section~\\ref{sec:3d:solver}. The extrapolated value assumes first-order convergence in the size of the cell at the tip of the flap.}",
           "\\label{tab:3damp}", "\\footnotesize",
           "\\begin{tabular}{@{}lcccccc@{}}", "\\toprule",
           " & E1 & E2 & E3 & E4 & E5 & E6 \\\\", "\\midrule",
           "\\multicolumn{7}{@{}l}{$1\\lambda\\times1\\lambda$ plate, $\\Delta=0.02\\lambda$} \\\\",
           "$10^{2}\\,\\tau_{\\mathrm{sa}}$ & %s \\\\" % s6(tau_sa2[0.02], 4, 100),
           "$10^{2}\\,\\tau$, level 1 & %s \\\\" % s6(T[0], 4, 100),
           "$10^{2}\\,\\tau$, level 2 & %s \\\\" % s6(T[1], 4, 100),
           "$10^{2}\\,\\tau$, finest flap mesh & %s \\\\" % s6(T[3], 4, 100),
           "$\\tau/\\tau_{\\mathrm{sa}}$, level 1 & %s \\\\" % s6(R["l1"]),
           "$\\tau/\\tau_{\\mathrm{sa}}$, level 2 & %s \\\\" % s6(R["l2"]),
           "$\\tau/\\tau_{\\mathrm{sa}}$, finest flap mesh & %s \\\\" % s6(R["fin"]),
           "$\\tau/\\tau_{\\mathrm{sa}}$, extrapolated & %s \\\\" % s6(R["ext"]),
           "\\midrule",
           "\\multicolumn{7}{@{}l}{$1\\lambda\\times1\\lambda$ plate, level 1, $\\tau/\\tau_{\\mathrm{sa}}$} \\\\",
           "$\\Delta=0.05\\lambda$ & %s \\\\" % s6(R05),
           "$\\Delta=0.1\\lambda$ & %s \\\\" % s6(R10),
           "$45^{\\circ}$ flap, $\\Delta=0.02\\lambda$ & %s \\\\" % s6(R45),
           "\\midrule",
           "\\multicolumn{7}{@{}l}{Other plates, $\\Delta=0.02\\lambda$, $\\tau/\\tau_{\\mathrm{sa}}$} \\\\",
           "$2\\lambda\\times1\\lambda$, level 1 & %s \\\\" % s6(RP2),
           "$1\\lambda\\times2\\lambda$, level 1 & %s \\\\" % s6(RP3),
           "$2\\lambda\\times2\\lambda$, level 1 & %s \\\\" % s6(bk3["L1_0.02"]),
           "$2\\lambda\\times2\\lambda$, level 2 & %s \\\\" % s6(bk3["L2_0.02"]),
           "\\midrule",
           "\\multicolumn{7}{@{}l}{$1\\lambda\\times1\\lambda$ plate, local flap with $\\ell=0.5\\lambda$, level 1, $\\tau/\\tau_{\\mathrm{sa}}$} \\\\",
           "$\\Delta=0.02\\lambda$ & %s \\\\" % s6(yr["0.02"]["ratio"]),
           "$\\Delta=0.05\\lambda$ & %s \\\\" % s6(yr["0.05"]["ratio"]),
           "$\\Delta=0.1\\lambda$ & %s \\\\" % s6(yr["0.1"]["ratio"]),
           "\\bottomrule", "\\end{tabular}", "\\end{table}"]
    writeout("tab_3damp.tex", body)

    def interval(name_min, name_max, v, source, nd=3):
        macro(name_min, fix(min(v), nd), source + ": min = %.4f" % min(v))
        macro(name_max, fix(max(v), nd), source + ": max = %.4f" % max(v))
    interval("RatioLoneMin", "RatioLoneMax", R["l1"], "tau/tau_SA2, P1, level 1, Delta = 0.02 (evaluation.json O3.level1.ratio_SA2)")
    interval("RatioLtwoMin", "RatioLtwoMax", R["l2"], "tau/tau_SA2, P1, level 2, Delta = 0.02 (evaluation.json O3.level2.ratio_SA2)")
    interval("RatioFinMin", "RatioFinMax", R["fin"], "flapthin2_L1x1_d2_g90_D0.02.json tau / preregistered tau_SA2 (tip cell 0.000625)")
    interval("RatioExtMin", "RatioExtMax", R["ext"], "extrapolation (2 tau(0.000625) - tau(0.00125)) / preregistered tau_SA2 [first order assumption]")
    interval("RatioFiveMin", "RatioFiveMax", R05, "tau/tau_SA2, P1, level 1, Delta = 0.05 (run_L1x1_d1_g90_D0.05.json)")
    interval("RatioTenMin", "RatioTenMax", R10, "tau/tau_SA2, P1, level 1, Delta = 0.1 (run_L1x1_d1_g90_D0.1.json)")
    interval("RatioFortyfiveMin", "RatioFortyfiveMax", R45, "run_L1x1_d1_g45_D0.02.json ratio_tau_SA2 (45 deg flap)")
    interval("RatioPtwoMin", "RatioPtwoMax", RP2, "run_L2x1_d1_g90_D0.02.json ratio_tau_SA2 (evaluation.json O4.a_ratio_SA2)")
    interval("RatioPthreeMin", "RatioPthreeMax", RP3, "run_L1x2_d1_g90_D0.02.json tau / tau_SA2")
    interval("RatioTwoTwoLoneMin", "RatioTwoTwoLoneMax", bk3["L1_0.02"], "taskB_summary.json criterion.BK3.value.L1_0.02 (2x2, L1)")
    interval("RatioTwoTwoLtwoMin", "RatioTwoTwoLtwoMax", bk3["L2_0.02"], "taskB_summary.json criterion.BK3.value.L2_0.02 (2x2, L2)")
    interval("RatioTwoTwoFiveMin", "RatioTwoTwoFiveMax", bk3["L2_0.05"], "taskB_summary.json criterion.BK3.value.L2_0.05 (2x2, L2, Delta = 0.05)")
    interval("RatioTwoTwoTenMin", "RatioTwoTwoTenMax", bk3["L2_0.1"], "taskB_summary.json criterion.BK3.value.L2_0.1 (2x2, L2, Delta = 0.1)")
    interval("RatioLocalTwoMin", "RatioLocalTwoMax", yr["0.02"]["ratio"], "crosscheck3d evaluation.json B.0.02.ratio (local flap)")
    interval("RatioLocalFiveMin", "RatioLocalFiveMax", yr["0.05"]["ratio"], "crosscheck3d evaluation.json B.0.05.ratio (local flap)")
    interval("RatioLocalTenMin", "RatioLocalTenMax", yr["0.1"]["ratio"], "crosscheck3d evaluation.json B.0.1.ratio (local flap)")
    v = dg["O3"]["level1"]["ratio_CF2"]
    macro("RatioKBworst", fix(v[1], 3), "evaluation.json O3.level1.ratio_CF2[E2] = %.4f (weak criterion O3-CF, failed)" % v[1])
    cf = [x for i, x in enumerate(v) if i != 1]
    macro("RatioKBotherMin", fix(min(cf), 2), "evaluation.json O3.level1.ratio_CF2, excluding E2 min = %.4f" % min(cf))
    macro("RatioKBotherMax", fix(max(cf), 2), "evaluation.json O3.level1.ratio_CF2, excluding E2 max = %.4f" % max(cf))
    # share of the mesh: level 2 / level 1, flap tip cell array
    v = max(abs(a / b - 1) for a, b in zip(T[1], T[0]))
    macro("MeshLtwoLone", fix(upper(100 * v, 1), 1), "tau(level 2)/tau(level 1) - 1, Delta = 0.02: max = %.4f (evaluation.json O2.P1_max_abs_d2/d1_minus_1 = %.4f), percent, rounded up"
          % (v, dg["O2"]["P1_max_abs_d2/d1_minus_1"]))
    art = [[b / a - 1 for a, b in zip(T[i], T[i + 1])] for i in range(3)]
    ratio = [x / y for x, y in zip(art[1], art[2])]
    macro("TipRatioMin", fix(min(ratio), 2), "flap tip cell array: growth ratio (2.->3.)/(3.->4.) min = %.3f" % min(ratio))
    macro("TipRatioMax", fix(max(ratio), 2), "flap tip cell array: growth ratio max = %.3f" % max(ratio))
    macro("TipIncLast", fix(upper(100 * max(art[2]), 2), 2), "tip cell 0.00125 -> 0.000625: tau increase max = %.4f, percent, rounded up" % max(art[2]))
    # the other mesh levels (0, 3, 4, 6, 7) relative to level 1, Delta = 0.02
    other = [run("1x1", 0, 90, 0.02), run("1x1", 3, 90, 0.02)] + [J(*UB, "meshsep_L1x1_d%d_g90_D0.02.json" % d) for d in (4, 6, 7)]
    v = max(abs(a / b - 1) for k in other for a, b in zip(k["tau"], T[0]))
    macro("MeshOtherMax", fix(upper(100 * v, 1), 1), "level 0, 3, 4, 6, 7 / level 1 - 1 (flap cell same), Delta = 0.02: max = %.4f, percent, rounded up" % v)

    # ---------------------------------------------------------------- exponent table (tab:3dexp)
    D5 = [0.02, 0.035, 0.05, 0.07, 0.1]
    e1 = [slope(D5, [K1[D]["tau"][i] for D in D5]) for i in range(6)]
    e2 = [slope(D5, [K2[D]["tau"][i] for D in D5]) for i in range(6)]
    assert max(abs(a - b) for a, b in zip(e1, dg["O2"]["P1_level1_slope_5point"])) < 1e-9
    assert max(abs(a - b) for a, b in zip(e2, dg["O2"]["P1_level2_slope_5point"])) < 1e-9
    esa = [slope(D5, [tau_sa2[D][i] for D in D5]) for i in range(6)]
    ep2 = dg["O2"]["P2_level1_slope_5point"]
    e45 = dg["extra_45"]["slope_5point"]
    a1, a2, ba = sg["AA_d1"], sg["AA_d2"], sg["BA"]
    ik = a1["extra_two_point_slope_0.02_0.1"]
    U1_01 = J(*SG, "ng_U1_D0.1_o0_b4.json"); U1_002 = J(*SG, "ng_U1_D0.02_o0_b4.json")
    ikU = [math.log(a / b) / math.log(5.0) for a, b in zip(U1_01["tau"], U1_002["tau"])]
    s22 = ob["criterion"]["BK2"]["value"]["L2"]["s_002_005"]
    body = ["% out/tab_3dexp.tex -- GENERATED by tables/make_tables.py three_dim().  Sources:",
           "%   Fit: plate3d/results/evaluation.json O2.P1_level{1,2}_slope_5point, O2.P2_level1_slope_5point, extra_45.slope_5point (recomputed from the run json files, identical)",
           "%   tau_sa slope: prereg_sa.json tau_SA2 values min squares (this script)",
           "%   in the two-point fit: crosscheck3d/results/evaluation.json AA_d1.extra_two_point_slope_0.02_0.1 (RWG, NG); U1: ng_U1_D{0.02,0.1}_o0_b4.json tau",
           "%   local: AA_d2.local_exponent (s_a_RWG, s_b_RWG), BA.local_exponent (s_a_U2, s_b_U2); 2x2: supplement/results/taskB_summary.json criterion.BK2.value.L2.s_002_005",
           "\\begin{table}[t]", "\\centering",
           "\\caption{Exponent of the floor with respect to the flap length in three dimensions. The fitted exponent is the least-squares slope of "
           "$\\ln\\tau$ against $\\ln\\Delta$ over $\\Delta/\\lambda=0.02$, $0.035$, $0.05$, $0.07$ and $0.1$. The plate is $1\\lambda\\times1\\lambda$ and "
           "the flap is perpendicular unless stated otherwise.}",
           "\\label{tab:3dexp}", "\\small",
           "\\begin{tabular}{@{}lcccccc@{}}", "\\toprule",
           " & E1 & E2 & E3 & E4 & E5 & E6 \\\\", "\\midrule",
           "\\multicolumn{7}{@{}l}{Fitted, $0.02\\lambda$ to $0.1\\lambda$} \\\\",
           "first code, level 1 & %s \\\\" % s6(e1, 2),
           "first code, level 2 & %s \\\\" % s6(e2, 2),
           "form $\\tau_{\\mathrm{sa}}$ & %s \\\\" % s6(esa, 2),
           "$2\\lambda\\times1\\lambda$ plate, level 1 & %s \\\\" % s6(ep2, 2),
           "$45^{\\circ}$ flap, level 1 & %s \\\\" % s6(e45, 2),
           "\\midrule",
           "\\multicolumn{7}{@{}l}{Two points, $0.02\\lambda$ and $0.1\\lambda$} \\\\",
           "first code, level 1 & %s \\\\" % s6(ik["RWG"], 2),
           "second code, same mesh & %s \\\\" % s6(ik["NG"], 2),
           "second code, independent mesh & %s \\\\" % s6(ikU, 2),
           "\\midrule",
           "\\multicolumn{7}{@{}l}{Local, $0.01\\lambda$ to $0.02\\lambda$} \\\\",
           "first code, level 2 & %s \\\\" % s6(a2["local_exponent"]["s_a_RWG"], 2),
           "second code, independent mesh & %s \\\\" % s6(ba["local_exponent"]["s_a_U2"], 2),
           "\\midrule",
           "\\multicolumn{7}{@{}l}{Local, $0.02\\lambda$ to $0.05\\lambda$} \\\\",
           "first code, level 2 & %s \\\\" % s6(a2["local_exponent"]["s_b_RWG"], 2),
           "second code, independent mesh & %s \\\\" % s6(ba["local_exponent"]["s_b_U2"], 2),
           "$2\\lambda\\times2\\lambda$ plate, level 2 & %s \\\\" % s6(s22, 2),
           "\\bottomrule", "\\end{tabular}", "\\end{table}"]
    writeout("tab_3dexp.tex", body)
    bes = [x for i, x in enumerate(e1 + e2) if i % 6 != 3]
    macro("ExpFitMin", fix(min(bes), 2), "fit slope, P1, level 1 and 2, excluding E4: min = %.4f" % min(bes))
    macro("ExpFitMax", fix(max(bes), 2), "fit slope, P1, level 1 and 2, excluding E4: max = %.4f" % max(bes))
    macro("ExpFitEfour", fix(e1[3], 2), "evaluation.json O2.P1_level1_slope_5point[E4] = %.4f (level 2: %.4f)" % (e1[3], e2[3]))
    macro("ExpFitEfourB", fix(e2[3], 2), "evaluation.json O2.P1_level2_slope_5point[E4] = %.4f" % e2[3])
    macro("ExpTwoPtA", fix(ik["RWG"][3], 2), "AA_d1.extra_two_point_slope_0.02_0.1.RWG[E4] = %.4f" % ik["RWG"][3])
    macro("ExpTwoPtB", fix(ik["NG"][3], 2), "AA_d1.extra_two_point_slope_0.02_0.1.NG[E4] = %.4f" % ik["NG"][3])
    macro("ExpTwoPtC", fix(ikU[3], 2), "ng_U1_D{0.02,0.1}: two point slope[E4] = %.4f" % ikU[3])
    yer = (a1["local_exponent"]["s_a_RWG"] + a1["local_exponent"]["s_b_RWG"] + a2["local_exponent"]["s_a_RWG"] + a2["local_exponent"]["s_b_RWG"]
           + ba["local_exponent"]["s_a_U1"] + ba["local_exponent"]["s_b_U1"] + ba["local_exponent"]["s_a_U2"] + ba["local_exponent"]["s_b_U2"])
    macro("ExpLocalMin", fix(min(yer), 2), "local exponent (0.01->0.02, 0.02->0.05), four mesh solutions, six excitations: min = %.4f" % min(yer))
    macro("ExpLocalMax", fix(max(yer), 2), "local exponent, four mesh solutions, six excitations: max = %.4f" % max(yer))
    sa_slopes = a2["local_exponent"]["s_a_RWG"]
    macro("ExpSmallMin", fix(min(sa_slopes), 2), "AA_d2.local_exponent.s_a_RWG (0.01->0.02, level 2): min = %.4f" % min(sa_slopes))
    macro("ExpSmallMax", fix(max(sa_slopes), 2), "AA_d2.local_exponent.s_a_RWG: max = %.4f" % max(sa_slopes))
    macro("ExpTwoTwoMin", fix(min(s22), 2), "taskB_summary.json BK2.value.L2.s_002_005: min = %.4f" % min(s22))
    macro("ExpTwoTwoMax", fix(max(s22), 2), "taskB_summary.json BK2.value.L2.s_002_005: max = %.4f" % max(s22))
    # sensitivity to the mesh family: the same exponent in four solutions (E1 s_a, E4 s_b)
    def arc(i, keyname):
        v = [a1["local_exponent"][keyname + "_RWG"][i], a2["local_exponent"][keyname + "_RWG"][i], ba["local_exponent"][keyname + "_U1"][i], ba["local_exponent"][keyname + "_U2"][i]]
        return max(v) - min(v)
    v = max(arc(i, a) for i in range(6) for a in ("s_a", "s_b"))
    macro("ExpMeshSpread", fix(upper(v / 2, 2), 2), "spread (max - min)/2 of the same local exponent over the four mesh solutions, six excitations, two intervals: max = %.4f, rounded up" % (v / 2))

    # ---------------------------------------------------------------- size scaling
    b4 = ob["info"]["BK4"]["0.02"]
    interval("RhoTwoTwoMin", "RhoTwoTwoMax", b4["rho_L1"], "taskB_summary.json info.BK4.0.02.rho_L1 (tau(2x2)/tau(1x1))")
    interval("QeffMin", "QeffMax", b4["q_L1"], "taskB_summary.json info.BK4.0.02.q_L1 (q = -ln rho / ln 2)", 2)
    v = max(abs(x) for x in b4["rho_over_rhoYA2_minus_1"])
    macro("RhoSaDev", fix(upper(100 * v, 1), 1), "taskB_summary.json info.BK4.0.02.rho_over_rhoYA2_minus_1: max = %.4f, percent, rounded up" % v)
    v = ob["criterion"]["BK4b_weak"]["value"][1]
    macro("RhoHalfDevEfour", fix(abs(100 * v), 1), "taskB_summary.json criterion.BK4b_weak.value[E4] = %.4f (weak criterion, failed), percent" % v)
    v = dg["O4"]["c_rho_over_0707"][3]
    macro("RhoPtwoEfour", fix(v, 3), "evaluation.json O4.c_rho_over_0707[E4] = %.4f (2x1 plate; weak criterion O4-c, failed)" % v)
    v = dg["O4"]["b_rho_over_rhoYA"]
    macro("RhoPtwoSaMin", fix(min(v), 3), "evaluation.json O4.b_rho_over_rhoYA: min"); macro("RhoPtwoSaMax", fix(max(v), 3), "evaluation.json O4.b_rho_over_rhoYA: max")
    v = dg["extra_45"]
    macro("FortyfiveDev", fix(upper(max(abs(x) for x in v["diff"]), 2), 2), "evaluation.json extra_45.diff: max absolute = %.4f, rounded up" % max(abs(x) for x in v["diff"]))

    # ---------------------------------------------------------------- two codes (tab:code) and RCS (tab:rcs)
    def max_(block, keyname, DD):
        return max(abs(x) for D in DD for x in block[D][keyname])
    d1F = max_(a1, "d_F", ("0.01", "0.02", "0.05", "0.1")); d1T = max_(a1, "tau_diff", ("0.01", "0.02", "0.05", "0.1"))
    d2F = max_(a2, "d_F", ("0.01", "0.02", "0.05")); d2T = max_(a2, "tau_diff", ("0.01", "0.02", "0.05"))
    uF = {u: max(abs(x) for D in ("0.01", "0.02", "0.05") for x in ba["%s|%s" % (u, D)]["d_F"]) for u in ("U1", "U2")}
    uT = {u: max(abs(x) for D in ("0.01", "0.02", "0.05") for x in ba["%s|%s" % (u, D)]["tau_diff"]) for u in ("U1", "U2")}
    exponent = {u: max(max(abs(a - b) for a, b in zip(ba["local_exponent"]["s_%s_%s" % (ab, u)], ba["local_exponent"]["s_%s_RWG_d2" % ab])) for ab in ("a", "b")) for u in ("U1", "U2")}
    assert abs(exponent["U2"] - ba["summary"]["exponent_diff_max"]) < 1e-9 or exponent["U2"] >= ba["summary"]["exponent_diff_max"]
    free_rng = {u: "%d--%d" % (min(ba["%s|%s" % (u, D)]["free"] for D in ("0.01", "0.02", "0.05")), max(ba["%s|%s" % (u, D)]["free"] for D in ("0.01", "0.02", "0.05"))) for u in ("U1", "U2")}
    s1 = "%d--%d" % (min(a1[D]["free"] for D in ("0.01", "0.02", "0.05", "0.1")), max(a1[D]["free"] for D in ("0.01", "0.02", "0.05", "0.1")))
    s2 = "%d--%d" % (min(a2[D]["free"] for D in ("0.01", "0.02", "0.05")), max(a2[D]["free"] for D in ("0.01", "0.02", "0.05")))
    body = ["% out/tab_code.tex -- GENERATED by tables/make_tables.py three_dim().  Source: data/crosscheck3d/results/evaluation.json",
           "%   AA_d1, AA_d2 (same mesh: d_F, tau_diff, local_exponent), BA (independent mesh U1, U2 <-> first code level 2 solution).  worst over the six excitations.",
           "\\begin{table}[t]", "\\centering",
           "\\caption{Comparison of the two codes for the $1\\lambda\\times1\\lambda$ plate with a perpendicular flap. The entries are the largest values over "
           "the six excitations and over the listed flap lengths. The pattern difference is the relative difference of the complex pattern in the norm "
           "\\eqref{eq:norm}. The independent meshes are compared with the level-2 solution of the first code.}",
           "\\label{tab:code}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
           "\\begin{tabular}{@{}llcccc@{}}", "\\toprule",
           "Mesh of the second code & $\\Delta/\\lambda$ & Unknowns & Pattern & $|\\tau_{2}/\\tau_{1}-1|$ & Exponent \\\\", "\\midrule",
           "same as first code, level 1 & 0.01--0.1 & %s & $%s$ & $%s$ & $%s$ \\\\" % (s1, sci(d1F, 1, "upper"), sci(d1T, 1, "upper"), sci(a1["summary"]["exponent_diff_max"], 1, "upper")),
           "same as first code, level 2 & 0.01--0.05 & %s & $%s$ & $%s$ & $%s$ \\\\" % (s2, sci(d2F, 1, "upper"), sci(d2T, 1, "upper"), sci(a2["summary"]["exponent_diff_max"], 1, "upper")),
           "independent, coarse & 0.01--0.05 & %s & $%s$ & $%s$ & %s \\\\" % (free_rng["U1"], sci(uF["U1"], 1, "upper"), sci(uT["U1"], 1, "upper"), fix(upper(exponent["U1"], 3), 3)),
           "independent, fine & 0.01--0.05 & %s & $%s$ & $%s$ & %s \\\\" % (free_rng["U2"], sci(uF["U2"], 1, "upper"), sci(uT["U2"], 1, "upper"), fix(upper(exponent["U2"], 3), 3)),
           "\\bottomrule", "\\end{tabular}", "\\end{table}"]
    writeout("tab_code.tex", body)
    macro("SamePatLone", sci(d1F, 1, "upper"), "AA_d1 d_F max = %.3e (six excitations, 0.01-0.1), rounded up" % d1F)
    macro("SamePatLtwo", sci(d2F, 1, "upper"), "AA_d2 d_F max = %.3e, rounded up" % d2F)
    macro("SameTau", sci(max(d1T, d2T), 1, "upper"), "AA_d1, AA_d2 tau_diff max = %.3e, rounded up" % max(d1T, d2T))
    macro("SameExp", sci(max(a1["summary"]["exponent_diff_max"], a2["summary"]["exponent_diff_max"]), 1, "upper"), "AA_d1.summary.exponent_diff_max = %.3e, rounded up" % a1["summary"]["exponent_diff_max"])
    macro("IndepTau", fix(upper(100 * uT["U2"], 1), 1), "BA U2 tau_diff max (six excitations) = %.4f; BA.summary.tau_diff_U2_max = %.4f, percent, rounded up" % (uT["U2"], ba["summary"]["tau_diff_U2_max"]))
    macro("IndepTauCoarse", fix(upper(100 * uT["U1"], 1), 1), "BA U1 tau_diff max = %.4f, percent, rounded up" % uT["U1"])
    macro("IndepSelf", fix(upper(100 * ba["summary"]["tau_U2_U1_max"], 1), 1), "BA.summary.tau_U2_U1_max = %.4f, percent, rounded up" % ba["summary"]["tau_U2_U1_max"])
    macro("IndepExp", fix(upper(exponent["U2"], 3), 3), "BA local exponent difference (U2 <-> level 2), six excitations: max = %.4f; BA.summary.exponent_diff_max = %.4f, rounded up" % (exponent["U2"], ba["summary"]["exponent_diff_max"]))
    macro("IndepPat", sci(uF["U2"], 1, "upper"), "BA U2 d_F max (six excitations) = %.3e (binding E1, E4: %.3e), rounded up" % (uF["U2"], ba["summary"]["d_F_U2_max"]))
    uFmin = min(abs(x) for u in ("U1", "U2") for D in ("0.01", "0.02", "0.05") for x in ba["%s|%s" % (u, D)]["d_F"])
    macro("IndepPatMin", sci(uFmin, 1, "lower"), "BA U1, U2 d_F min = %.3e, rounded down" % uFmin)
    macro("AfourDecreased", str(ba["summary"]["A4_decreasing_case"]), "BA.summary.A4_decreasing_case (number of the 6 binding cases that decrease)")
    # tab_rcs and the RCS* macros were removed (the published RCS comparison is in the supplement, S6, with the \GRcs* macros)
    # local flap: effect of the tip refinement (UR mesh)
    bn = sg["B_extra_NG"]
    v = max(abs(x) for D in ("0.02", "0.05", "0.1") for x in bn[D]["UR"]["tau_diff"])
    macro("LocalEndMesh", fix(upper(100 * v, 1), 1), "crosscheck3d evaluation.json B_extra_NG.<D>.UR.tau_diff: max = %.4f, percent, rounded up" % v)
    v = max(abs(x - 1) for D in ("0.02",) for x in yr[D]["rho_over_rho_SA"])
    macro("LocalRhoDevTwo", fix(upper(100 * v, 1), 1), "B.0.02.rho_over_rho_SA - 1: max = %.4f, percent, rounded up" % v)
    v = max(abs(x - 1) for x in yr["0.1"]["rho_over_rho_SA"])
    macro("LocalRhoDevTen", fix(upper(100 * v, 1), 1), "B.0.1.rho_over_rho_SA - 1: max = %.4f, percent, rounded up" % v)
    # Delta = 0.01: convergence in the flap cell is not established
    v = max(abs(a / b - 1) for a, b in zip(J(*SG, "ng_U2_D0.01_o0_b4.json")["tau"], J(*SG, "ng_U1_D0.01_o0_b4.json")["tau"]))
    macro("TipSmallJump", fix(100 * v, 1), "ng_U2_D0.01 / ng_U1_D0.01 - 1 (2 -> 4 cells along the flap): max = %.4f, percent" % v)

    # ---------------------------------------------------------------- tables of Appendix B
    body = ["% out/tab_meshA.tex -- GENERATED by tables/make_tables.py three_dim().  Source: data/plate3d/results/flat_plate_*.json (nt, N, backscatter, dReZ_SHS,",
           "%   (continued) reciprocity_max, cm.N_max, cm.N_a, cm.diagn.orthonorm, cm.eigval_residual); 2x2: data/supplement/results/taskB_A_L2x2_d{1,11}.json.",
           "\\begin{table}[t]", "\\centering",
           "\\caption{Meshes and checks of the flat reference plates. The backscattered amplitude is normalized by its physical-optics value. "
           "The power balance is the largest entry of $\\operatorname{Re}\\mZ-\\mS^{H}\\mS$ relative to the largest entry of $\\operatorname{Re}\\mZ$. "
           "The last column, $N_{r}$, is the number of leading modes whose residual in \\eqref{eq:cm} is below $10^{-8}$. The sizes of the plates are given in wavelengths.}",
           "\\label{tab:meshA}", "\\footnotesize", "\\setlength{\\tabcolsep}{2.6pt}",
           "\\begin{tabular}{@{}lccccccccc@{}}", "\\toprule",
           "Plate, level & Triangles & Unknowns & E1 & E2 & Power & Reciprocity & $N_{\\max}$ & $N_{a}$ & $N_{r}$ \\\\", "\\midrule"]
    for L, d, name in (("1_1", 0, "$1\\times1$, 0"), ("1_1", 1, "$1\\times1$, 1"), ("1_1", 2, "$1\\times1$, 2"),
                     ("1_1", 3, "$1\\times1$, 3"), ("2_1", 1, "$2\\times1$, 1")):
        a = J(*UB, "flat_plate_%s_d%d.json" % (L, d))
        g = a["backscatter"]; c = a["cm"]
        last = 0
        for x in c["eigval_residual"]:
            if x <= 1e-8:
                last += 1
            else:
                break
        body.append("%s & %d & %d & %s & %s & $%s$ & $%s$ & %d & %d & %d \\\\" % (
            name, a["nt"], a["N"], fix(g["E1_|F_y|"] / g["PO"], 4), fix(g["E2_|F_x|"] / g["PO"], 4), sci(a["dReZ_SHS"], 1), sci(a["reciprocity_max"], 1),
            c["N_max"], c["N_a"], last))
    for d, name in ((1, "$2\\times2$, 1"), (11, "$2\\times2$, 2")):
        a = J(*EJ, "taskB_A_L2x2_d%d.json" % d)
        body.append("%s & %d & %d & --- & --- & $%s$ & --- & %d & %d & --- \\\\" % (name, a["triangle"], a["RWG"], sci(a["dReZ"], 1), a["N_max"], a["N_a"]))
    body += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    writeout("tab_meshA.tex", body)

    body = ["% out/tab_meshB.tex -- GENERATED by tables/make_tables.py three_dim().  Source: data/plate3d/results/run_L1x1_d{1,2}_g90_D0.02.json,",
           "%   flapthin_L1x1_d2_g90_D0.02.json, flapthin2_L1x1_d2_g90_D0.02.json (flap_node, RWG_B, tau); prereg_sa.json (tau_SA2).",
           "\\begin{table}[t]", "\\centering",
           "\\caption{Convergence of the floor with the size of the cell at the tip of the flap for the $1\\lambda\\times1\\lambda$ plate with a "
           "perpendicular flap of length $0.02\\lambda$. The entries are $10^{2}\\,\\tau$. The last rows give the increase of $\\tau$ between successive "
           "meshes in percent.}",
           "\\label{tab:meshB}", "\\footnotesize",
           "\\begin{tabular}{@{}lccccccc@{}}", "\\toprule",
           "Tip cell ($\\lambda$) & Unknowns & E1 & E2 & E3 & E4 & E5 & E6 \\\\", "\\midrule"]
    for u, k, t in zip(three, seq, T):
        body.append("%g & %d & %s \\\\" % (float(u), k["RWG_B"], s6(t, 4, 100)))
    body.append("extrapolated & --- & %s \\\\" % s6(ext, 4, 100))
    body.append("\\midrule")
    for i, name in enumerate(("$0.005\\to0.0025$", "$0.0025\\to0.00125$", "$0.00125\\to0.000625$")):
        body.append("%s & & %s \\\\" % (name, s6(art[i], 2, 100)))
    body += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    writeout("tab_meshB.tex", body)
    LOG.append("three_dim: tau/tau_sa P1 d1 %s; d2 %s; finest %s; extrapolated %s" % (s6(R["l1"]), s6(R["l2"]), s6(R["fin"]), s6(R["ext"])))
    LOG.append("three_dim: slope d1 %s; d2 %s; tau_sa %s" % (s6(e1), s6(e2), s6(esa)))


# =====================================================================================================================
# 3b. Three dimensions, extra: sensitivity of the semi-analytic prediction itself (Section 6)
def three_dim_extra():
    hp = J(*UB, "sa_sensitivity.json")["options"]
    L, Q = hp["P1_d1_L26"], hp["P1_d1_Q26"]
    rule = [abs(a / b - 1) for a, b in zip(L, Q)]
    macro("SaRuleSens", fix(upper(max(rule[i] for i in range(6) if i != 3) * 100, 1), 1),
          "sa_sensitivity.json options: |P1_d1_L26 / P1_d1_Q26 - 1| (linear <-> second deg fit), excluding E4 max = %.4f, percent, rounded up" % max(rule[i] for i in range(6) if i != 3))
    macro("SaRuleSensEfour", fix(upper(rule[3] * 100, 1), 1), "sa_sensitivity.json: |P1_d1_L26 / P1_d1_Q26 - 1| [E4] = %.4f, percent, rounded up" % rule[3])
    sa = J(*UB, "prereg_sa.json")["plates"]["P1_1x1_d1"]["90"]
    f = []
    for D in FP3:
        a = run("1x1", 2, 90, D)["tau_SA2"]; b = sa["%g" % D]["tau_SA2"]
        f.append([abs(x / y - 1) for x, y in zip(a, b)])
    f = np.array(f)
    macro("SaMeshSens", fix(upper(np.delete(f, 3, axis=1).max() * 100, 1), 1),
          "run_L1x1_d2_g90_D*.json tau_SA2 (level 2 flat plate edge coefs) / preregistered tau_SA2 (level 1) - 1, excluding E4 max = %.4f, percent, rounded up" % np.delete(f, 3, axis=1).max())
    macro("SaMeshSensEfour", fix(upper(f[:, 3].max() * 100, 1), 1), "same, E4: max = %.4f, percent, rounded up" % f[:, 3].max())
    dl = J(*UB, "flat_plate_1_1_d1.json")["edge"]
    JJ = np.array(dl["absJJ"])[:, 0]; QQ = np.array(dl["absQQ"])[:, 1]          # E1 current coefficient, E2 charge coefficient (40 cells)
    jm = 0.5 * (JJ[19] + JJ[20]); jh = dl["hp_absJJ"][0]; qh = dl["hp_absQQ"][1]
    assert abs(jm - 0.832) < 1e-3 and len(JJ) == 40, jm
    macro("EdgeJmidRel", fix(jm / jh, 2), "flat_plate_1_1_d1.json edge.absJJ (E1, edge middle) / edge.hp_absJJ[0] (half plane) = %.3f" % (jm / jh))
    macro("EdgeJcornerRel", fix(JJ[0] / jh, 2), "flat_plate_1_1_d1.json edge.absJJ[0] (E1, corner cell) / hp_absJJ[0] = %.3f" % (JJ[0] / jh))
    macro("EdgeQminRel", fix(QQ.min() / qh, 2), "flat_plate_1_1_d1.json edge.absQQ (E2) min / hp_absQQ[1] = %.3f" % (QQ.min() / qh))
    macro("EdgeQmaxRel", fix(QQ.max() / qh, 2), "flat_plate_1_1_d1.json edge.absQQ (E2) max / hp_absQQ[1] = %.3f" % (QQ.max() / qh))
    r45 = np.array(run("1x1", 1, 45, 0.02)["eps_Nb"]) / np.array(run("1x1", 1, 45, 0.02)["eps_Na"])
    en45 = min(float((np.array(run("1x1", 1, 45, D)["eps_Nb"]) / np.array(run("1x1", 1, 45, D)["eps_Na"])).min()) for D in FP3)
    assert abs(en45 - float(r45.min())) < 1e-12                                   # largest change at Delta = 0.02
    macro("PlatFortyfive", fix(upper((1 - en45) * 100, 1), 1), "run_L1x1_d1_g45_D0.02.json: 1 - min(eps_Nb/eps_Na) = %.4f, percent, rounded up (max over six values of Delta)" % (1 - en45))
    LOG.append("three_dim_extra: tau_sa sensitivity: rule %.4f (E4 %.4f); mesh level 1->2 %.4f (E4 %.4f)" % (max(rule[i] for i in range(6) if i != 3), rule[3], np.delete(f, 3, axis=1).max(), f[:, 3].max()))


# =====================================================================================================================
# 4. Cost / accuracy (Section 7)
def cost():
    K = {D: J(*EJ, "taskA_3d_D%s.json" % D) for D in ("0.02", "0.05")}
    summ = J(*EJ, "taskA_summary.json")
    AK5 = summ["info"]["AK5"]
    BG = (0, 3)                                   # binding excitations: E1, E4
    for D in K:
        assert K[D]["excitation"][0] == "E1" and K[D]["excitation"][3] == "E4" and K[D]["N_a"] == 35 and K[D]["N_b"] == 70
    tau = {D: np.array(K[D]["tau"]) for D in K}

    def o2(D, v):                                 # eps/tau, E1 and E4
        v = np.array(v) / tau[D]
        return [float(v[i]) for i in BG]

    def even(v, mode="auto"):
        out = []
        for x in v:
            if mode == "fix" or (mode == "auto" and x >= 0.095):
                out.append(fix(x, 2))
            else:
                out.append("$" + sci(x, 1) + "$")
        return ", ".join(out)

    body = []                                      # (route, setting, [0.02 pair], [0.05 pair], size, matrix, solution stage / full)
    e0 = {D: o2(D, K[D]["e0_noupdate"]) for D in K}
    ei = {D: {N: o2(D, K[D]["eps_i"][N - 1]) for N in (10, 35, 70)} for D in K}
    eii = {D: {N: o2(D, K[D]["eps_ii"][N - 1]) for N in (35, 70)} for D in K}
    iva = {}
    for D in K:
        a = K[D]["iva"]["35"]
        iva[D] = {r: o2(D, a["eps"][a["r"].index(r)]) for r in a["r"]}
        iva[D]["full"] = (a["r_full"], o2(D, a["eps"][a["r"].index(a["r_full"])]))
    ivb = {D: {t: dict(e=o2(D, v["eps"]), n=v["size"], b=v["depth"]) for t, v in K[D]["ivb"]["35"].items()} for D in K}
    for t in ("0", "4", "6"):
        assert abs(ivb["0.02"][t]["b"] - ivb["0.05"][t]["b"]) < 1e-12
    NA = K["0.02"]["RWG_A"]; NB = {D: K[D]["RWG_B"] for D in K}

    def ratio(keyname, inv=False, lower_keyname=None):
        v = []
        for D in ("0.02", "0.05"):
            x = AK5[D][keyname] if lower_keyname is None else AK5[D][keyname][lower_keyname]
            v.append(1 / x if inv else x)
        return v

    lu = [AK5[D]["LU_B_s"] for D in ("0.02", "0.05")]
    r_i = ratio("a_route_i_over_full"); r_ii = ratio("b_route_ii_over_full")
    r_sch = [AK5[D]["schur_s"] / AK5[D]["LU_B_s"] for D in ("0.02", "0.05")]
    r_iva = [AK5[D]["route_iva_s"] / AK5[D]["LU_B_s"] for D in ("0.02", "0.05")]
    r_ivb = {t: ratio("c_full_over_ivb", inv=True, lower_keyname=t) for t in ("0", "4", "6")}

    def ar(v, nd=2):
        a, b = min(v), max(v)
        return fix(a, nd) if fix(a, nd) == fix(b, nd) else "%s--%s" % (fix(a, nd), fix(b, nd))

    def length(t):
        return "%d, %d" % (ivb["0.02"][t]["n"], ivb["0.05"][t]["n"])

    T = ["% out/tab_cost.tex -- GENERATED by tables/make_tables.py cost().  Source: data/supplement/results/taskA_3d_D{0.02,0.05}.json",
         "%   (tau, e0_noupdate, eps_i, eps_ii, iva.35, ivb.35) and taskA_summary.json info.AK5 (time ratios).  Excitations E1, E4 (binding).",
         "%   Times from one machine and one implementation: only RATIOS enter the table.",
         "\\begin{table}[t]", "\\centering",
         "\\caption{Accuracy and cost of the routes of Section~\\ref{sec:cost:routes} for the $1\\lambda\\times1\\lambda$ plate with a perpendicular flap. "
         "The errors are divided by the floor $\\tau$. The reference plate has $%d$ unknowns. The last column is the time of the solution stage "
         "relative to the factorization of $\\mZ^{B}$, without the matrix fill. Route (i) gives the same entries with $N=70$.}" % NA,
         "\\label{tab:cost}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{@{}llcccc@{}}", "\\toprule",
         "Route & Setting & $\\varepsilon/\\tau$, E1 & $\\varepsilon/\\tau$, E4 & Dimension & Solution \\\\"]

    def cell(x, mode):
        return fix(x, 2) if (mode == "fix" or (mode == "auto" and x >= 0.095)) else "$" + sci(x, 1) + "$"

    for n, D in enumerate(("0.02", "0.05")):
        T += ["\\midrule", "\\multicolumn{6}{@{}l}{$\\Delta=%s\\lambda$, $%d$ unknowns} \\\\" % (D, NB[D])]

        def line(route, setting, v, size, solve, mode="auto"):
            T.append("%s & %s & %s & %s & %s & %s \\\\" % (route, setting, cell(v[0], mode), cell(v[1], mode), size, solve))
        line("(0) no update", "---", e0[D], "---", "---", "fix")
        line("(i) reuse", "$N=35$", ei[D][35], "35", fix(r_i[n], 2), "fix")
        assert all(abs(x - 1) < 5e-3 for x in ei[D][70])                       # the N = 70 row equals the N = 35 row (1.00): not written to the table
        line("(ii) modes of $B$", "$N=35$", eii[D][35], "35", fix(r_ii[n], 1))
        line("(ii) modes of $B$", "$N=70$", eii[D][70], "70", fix(r_ii[n], 1))
        T.append("(iii) full solution & --- & reference & reference & %d & 1 \\\\" % NB[D])
        T.append("(iii$'$) incremental & --- & $<10^{-12}$ & $<10^{-12}$ & %d & %s \\\\" % (NB[D], fix(r_sch[n], 2)))
        line("(iv-a) patterns", "$N=35$, $r=6$", iva[D][6], "41", fix(r_iva[n], 1))
        line("(iv-a) patterns", "$N=35$, $r=24$", iva[D][24], "59", fix(r_iva[n], 1))
        line("(iv-b) currents", "$N=35$, no buffer", ivb[D]["0"]["e"], "%d" % ivb[D]["0"]["n"], fix(r_ivb["0"][n], 2))
        line("(iv-b) currents", "$N=35$, $d=%s\\lambda$" % fix(ivb[D]["4"]["b"], 3), ivb[D]["4"]["e"], "%d" % ivb[D]["4"]["n"], fix(r_ivb["4"][n], 2))
        line("(iv-b) currents", "$N=35$, $d=%s\\lambda$" % fix(ivb[D]["6"]["b"], 3), ivb[D]["6"]["e"], "%d" % ivb[D]["6"]["n"], fix(r_ivb["6"][n], 2))
    T += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    writeout("tab_cost.tex", T)
    # ---- short table for the main text (setup + cost per excitation + matrix fill)
    on_i = [1 / AK5[D]["online_gain"] for D in ("0.02", "0.05")]
    on_b = [AK5[D]["solution6_ivb_s"]["4"] / AK5[D]["solution6_full_s"] for D in ("0.02", "0.05")]
    enter_ = [AK5[D]["inp_incremental"] / AK5[D]["inp_scratch"] for D in ("0.02", "0.05")]
    max_ = lambda v: max(max(x) for x in v)
    Ts = ["% out/tab_cost_main.tex -- GENERATED by tables/make_tables.py cost().  Source: taskA_3d_D{0.02,0.05}.json, taskA_summary.json info.AK5",
          "%   (a_route_i_over_full, b_route_ii_over_full, schur_s, route_iva_s, c_full_over_ivb.4, online_gain, solution6_ivb_s.4 / solution6_full_s, inp_incremental / inp_scratch).",
          "\\begin{\\TableEnv}[t]", "\\centering",
          "\\caption{Accuracy and cost of the alternatives for the $1\\lambda\\times1\\lambda$ plate with the perpendicular flap, ranges over "
          "$\\Delta=0.02\\lambda$ and $0.05\\lambda$. Error: largest error over E1 and E4 divided by the floor. Entries: fraction of the entries of "
          "$\\mZ^{B}$ which must be filled. Setup: time of the solution stage relative to the factorization of $\\mZ^{B}$. Excitation: time for "
          "each further excitation relative to the substitution with the factors of $\\mZ^{B}$ (---: not measured). The complete table is in the Supplementary Material.}",
          "\\label{tab:costmain}", "\\small", "\\setlength{\\tabcolsep}{5pt}",
          "\\begin{tabular}{@{}lcccc@{}}", "\\toprule",
          "Route & Error & Entries & Setup & Excitation \\\\", "\\midrule",
          "Reuse, $N=35$ & %s & 1 & %s & %s \\\\" % (fix(max_([ei[D][35] for D in K]), 2), ar(r_i), ar(on_i, 3)),
          "Modes of $B$, $N=70$ & $%s$ & 1 & %s & --- \\\\" % (sci(max_([eii[D][70] for D in K]), 1, "upper"), ar(r_ii, 1)),
          "Full solution & reference & 1 & 1 & 1 \\\\",
          "Incremental solution & $<10^{-12}$ & %s & %s & --- \\\\" % (ar(enter_), ar(r_sch)),
          "Patterns, $N=35$, $r=24$ & $%s$ & 1 & %s & --- \\\\" % (sci(max_([iva[D][24] for D in K]), 1, "upper"), ar(r_iva, 1)),
          "Buffer, $N=35$, $d=%s\\lambda$ & %s & %s & %s & %s \\\\" % (fix(ivb["0.02"]["4"]["b"], 3), fix(upper(max_([ivb[D]["4"]["e"] for D in K]), 3), 3), ar(enter_), ar(r_ivb["4"]), ar(on_b)),
          "\\bottomrule", "\\end{tabular}", "\\end{\\TableEnv}"]
    writeout("tab_cost_main.tex", Ts)
    macro("CurOnlineMin", fix(lower(min(on_b), 2), 2), "AK5.<D>.solution6_ivb_s.4 / solution6_full_s (six excitations; buffer d = 0.041): min %.3f, rounded down" % min(on_b))
    macro("CurOnlineMax", fix(upper(max(on_b), 2), 2), "same source: max %.3f, rounded up" % max(on_b))
    dl = [AK5[D]["fill_scratch_s"] / AK5[D]["LU_B_s"] for D in ("0.02", "0.05")]
    macro("FillOverLU", "%d" % int(lower(min(dl), -2)), "AK5: fill_scratch_s / LU_B_s min = %.0f (rounded down to hundreds)" % min(dl))
    # check: Schur = direct LU
    sch = max(K[D]["gate4_schur_diff"] if not isinstance(K[D]["gate4_schur_diff"], list) else max(K[D]["gate4_schur_diff"]) for D in K)
    assert sch < 1e-12, sch

    # ---- macros
    macro("CostNA", "%d" % NA, "taskA_3d_D0.02.json RWG_A")
    macro("CostNBa", "%d" % NB["0.02"], "taskA_3d_D0.02.json RWG_B")
    macro("CostNBb", "%d" % NB["0.05"], "taskA_3d_D0.05.json RWG_B")
    macro("CostSchurDiff", sci(sch, 1, "upper"), "taskA_3d_D*.json gate4_schur_diff max = %.2e, rounded up" % sch)
    for name, D in (("Two", "0.02"), ("Five", "0.05")):
        macro("NoUpd%sMin" % name, fix(lower(min(e0[D]), 1), 1), "taskA_3d_D%s.json e0_noupdate / tau, E1 and E4: min = %.3f, rounded down" % (D, min(e0[D])))
        macro("NoUpd%sMax" % name, fix(upper(max(e0[D]), 1), 1), "taskA_3d_D%s.json e0_noupdate / tau, E1 and E4: max = %.3f, rounded up" % (D, max(e0[D])))
    pl = max(abs(np.array(K[D]["eps_i"][N - 1])[i] / tau[D][i] - 1) for D in K for N in range(40, 71) for i in BG)
    assert abs(pl - max(summ["criterion"]["AK1"]["value"]["3d_0.02"], summ["criterion"]["AK1"]["value"]["3d_0.05"])) < 1e-9
    macro("ReusePlateau", sci(pl, 1, "upper"), "taskA_summary.json criterion.AK1 (N = 40..70, E1, E4, two Delta): max |eps_i/tau - 1| = %.2e, rounded up" % pl)
    v10 = [x for D in K for x in ei[D][10]]
    macro("ReuseTenMin", fix(lower(min(v10), 1), 1), "taskA_3d_D*.json eps_i[N = 10] / tau, E1 and E4, two Delta: min = %.2f, rounded down" % min(v10))
    macro("ReuseTenMax", fix(upper(max(v10), 1), 1), "taskA_3d_D*.json eps_i[N = 10] / tau: max = %.2f, rounded up" % max(v10))
    macro("ReuseOfflineMin", fix(lower(min(r_i), 2), 2), "taskA_summary.json info.AK5.<D>.a_route_i_over_full: min = %.4f, rounded down" % min(r_i))
    macro("ReuseOfflineMax", fix(upper(max(r_i), 2), 2), "taskA_summary.json info.AK5.<D>.a_route_i_over_full: max = %.4f, rounded up" % max(r_i))
    kz = [AK5[D]["online_gain"] for D in ("0.02", "0.05")]
    macro("OnlineGainMin", "%d" % int(lower(min(kz), 0)), "taskA_summary.json info.AK5.<D>.online_gain: min = %.1f, rounded down" % min(kz))
    macro("OnlineGainMax", "%d" % int(upper(max(kz), 0)), "taskA_summary.json info.AK5.<D>.online_gain: max = %.1f, rounded up" % max(kz))
    kk = [AK5[D]["theoretical_gain_NB2_over_N2"] for D in ("0.02", "0.05")]
    macro("OnlineGainExpected", "%d" % int(round(min(kk), -1)), "taskA_summary.json info.AK5.0.02.theoretical_gain_NB2_over_N2 = %.0f ((N_B/N)^2, N = 40); 0.05: %.0f" % (kk[0], kk[1]))
    macro("OwnModesCostMin", fix(lower(min(r_ii), 1), 1), "taskA_summary.json info.AK5.<D>.b_route_ii_over_full: min = %.2f, rounded down" % min(r_ii))
    macro("OwnModesCostMax", fix(upper(max(r_ii), 1), 1), "taskA_summary.json info.AK5.<D>.b_route_ii_over_full: max = %.2f, rounded up" % max(r_ii))
    vna = [x for D in K for x in eii[D][35]]; vnb = [x for D in K for x in eii[D][70]]
    macro("OwnModesNaMin", sci(min(vna), 1, "lower"), "taskA_3d_D*.json eps_ii[N = 35] / tau, E1 and E4, two Delta: min = %.2e, rounded down" % min(vna))
    macro("OwnModesNaMax", sci(max(vna), 1, "upper"), "taskA_3d_D*.json eps_ii[N = 35] / tau: max = %.2e, rounded up (taskA_summary.json info.AK2_shoulder)" % max(vna))
    macro("OwnModesNb", sci(max(vnb), 1, "upper"), "taskA_summary.json criterion.AK2: eps_ii[N = 70] / tau max = %.2e, rounded up" % max(vnb))
    om = summ["info"]["AK2_shoulder"]
    nk = om["3d_0.02"]["N_equal_tau"] + om["3d_0.05"]["N_equal_tau"]
    macro("OwnCrossMin", "%d" % min(nk), "taskA_summary.json info.AK2_shoulder.N_equal_tau (crossing eps_ii = tau), E1 and E4, two Delta: min")
    macro("OwnCrossMax", "%d" % max(nk), "taskA_summary.json info.AK2_shoulder.N_equal_tau: max")
    v6 = [x for D in K for x in iva[D][6]]; v24 = [x for D in K for x in iva[D][24]]
    macro("PatSix", fix(upper(max(v6), 3), 3), "taskA_3d_D*.json iva.35 r = 6: eps/tau max (E1, E4, two Delta) = %.4f, rounded up" % max(v6))
    macro("PatTwentyfour", sci(max(v24), 1, "upper"), "taskA_3d_D*.json iva.35 r = 24: eps/tau max = %.2e, rounded up" % max(v24))
    best = summ["criterion"]["AK3"]["best_r"]
    macro("PatBestR", "%d" % best["3d_0.02"][0], "taskA_summary.json criterion.AK3.best_r.3d_0.02[0]")
    macro("PatBest", sci(best["3d_0.02"][1], 1, "upper"), "taskA_summary.json criterion.AK3.best_r.3d_0.02[1] = %.2e, rounded up" % best["3d_0.02"][1])
    macro("PatFullR", "%d" % iva["0.02"]["full"][0], "taskA_3d_D0.02.json iva.35.r_full")
    macro("PatFull", fix(upper(max(iva["0.02"]["full"][1]), 3), 3), "taskA_summary.json criterion.AK3.value.3d_0.02 = %.4f (r = r_full, N = 35), rounded up" % max(iva["0.02"]["full"][1]))
    macro("PatCostMin", fix(lower(min(r_iva), 1), 1), "AK5: route_iva_s / LU_B_s min = %.2f, rounded down" % min(r_iva))
    macro("PatCostMax", fix(upper(max(r_iva), 1), 1), "AK5: route_iva_s / LU_B_s max = %.2f, rounded up" % max(r_iva))
    b0 = [ivb[D]["0"]["e"] for D in ("0.02", "0.05")]
    macro("CurNoBufEfourA", fix(b0[0][1], 2), "taskA_3d_D0.02.json ivb.35.0 eps/tau [E4] = %.4f (taskA_summary.json AK4.value.3d_0.02.b0)" % b0[0][1])
    macro("CurNoBufEfourB", fix(b0[1][1], 2), "taskA_3d_D0.05.json ivb.35.0 eps/tau [E4] = %.4f" % b0[1][1])
    macro("CurNoBufEoneA", fix(b0[0][0], 2), "taskA_3d_D0.02.json ivb.35.0 eps/tau [E1] = %.4f" % b0[0][0])
    macro("CurNoBufEoneB", fix(b0[1][0], 2), "taskA_3d_D0.05.json ivb.35.0 eps/tau [E1] = %.4f" % b0[1][0])
    b4 = [x for D in K for x in ivb[D]["4"]["e"]]; b6 = [x for D in K for x in ivb[D]["6"]["e"]]
    macro("CurBufA", fix(ivb["0.02"]["4"]["b"], 3), "taskA_3d_D*.json ivb.35.4.depth = %.6f (four cell columns)" % ivb["0.02"]["4"]["b"])
    macro("CurBufAErr", fix(upper(max(b4), 3), 3), "taskA_3d_D*.json ivb.35.4 eps/tau max (E1, E4, two Delta) = %.4f, rounded up" % max(b4))
    macro("CurBufB", fix(ivb["0.02"]["6"]["b"], 3), "taskA_3d_D*.json ivb.35.6.depth = %.6f" % ivb["0.02"]["6"]["b"])
    macro("CurBufBErr", sci(max(b6), 1, "upper"), "taskA_3d_D*.json ivb.35.6 eps/tau max = %.2e, rounded up" % max(b6))
    fr = [ivb[D]["4"]["n"] / NB[D] for D in ("0.02", "0.05")]
    macro("CurDimFracMin", fix(lower(min(fr), 2), 2), "ivb.35.4.size / RWG_B: min = %.3f, rounded down" % min(fr))
    macro("CurDimFracMax", fix(upper(max(fr), 2), 2), "ivb.35.4.size / RWG_B: max = %.3f, rounded up" % max(fr))
    c4 = ratio("c_full_over_ivb", lower_keyname="4"); s4 = ratio("c_schur_over_ivb", lower_keyname="4")
    macro("CurGainLUMin", fix(lower(min(c4), 1), 1), "AK5.<D>.c_full_over_ivb.4 min = %.2f, rounded down" % min(c4))
    macro("CurGainLUMax", fix(upper(max(c4), 1), 1), "AK5.<D>.c_full_over_ivb.4 max = %.2f, rounded up" % max(c4))
    macro("CurGainSchurMin", fix(lower(min(s4), 1), 1), "AK5.<D>.c_schur_over_ivb.4 min = %.2f, rounded down" % min(s4))
    macro("CurGainSchurMax", fix(upper(max(s4), 1), 1), "AK5.<D>.c_schur_over_ivb.4 max = %.2f, rounded up" % max(s4))
    ak4 = summ["criterion"]["AK4"]["value"]
    macro("CurNoBufTwoDMax", fix(upper(ak4["2d_0.02"]["b0"], 3), 3), "taskA_summary.json criterion.AK4.value.2d_0.02.b0 = %.4f (2-D TM, without buffer), rounded up" % ak4["2d_0.02"]["b0"])
    macro("CurNoBufTwoDMin", fix(upper(ak4["2d_0.05"]["b0"], 3), 3), "taskA_summary.json criterion.AK4.value.2d_0.05.b0 = %.4f, rounded up" % ak4["2d_0.05"]["b0"])
    enter = [AK5[D]["inp_incremental"] / AK5[D]["inp_scratch"] for D in ("0.02", "0.05")]
    macro("FillFracMin", fix(lower(min(enter), 2), 2), "AK5.<D>.inp_incremental / inp_scratch: min = %.3f, rounded down" % min(enter))
    macro("FillFracMax", fix(upper(max(enter), 2), 2), "AK5.<D>.inp_incremental / inp_scratch: max = %.3f, rounded up" % max(enter))
    do = [AK5[D]["fill_scratch_s"] / AK5[D]["route_ii_s"] for D in ("0.02", "0.05")]
    macro("FillOverSolve", "%d" % int(lower(min(do), -1)), "AK5: fill_scratch_s / route_ii_s (most expensive solution stage) min = %.1f, rounded down (to tens)" % min(do))

    # ---- usage rule (Section 7.2)
    K0 = 2 * math.pi

    def rule(eps, w, C):
        return (eps * math.sqrt(K0 * w) / C) ** (2.0 / 3.0) / K0

    C60 = C_TM(0.5, 60.0)
    hk = J("results", "verdict.json")["D_used"]
    macro("RuleMoMZero", fix(hk["ii90_0"], 3), "results/verdict.json D_used.ii90_0 = %.4f (w = 2 lambda, crossing eps(N_p) = 0.1, log-log interpolation)" % hk["ii90_0"])
    macro("RuleMoMThirty", fix(hk["ii90_30"], 3), "results/verdict.json D_used.ii90_30 = %.4f" % hk["ii90_30"])
    macro("RuleMoMSixty", fix(hk["ii90_60"], 3), "results/verdict.json D_used.ii90_60 = %.4f" % hk["ii90_60"])
    se = J("results", "posthoc_E2.json")
    mm = {}
    for keyname, w in (("w1", 1.0), ("w4", 4.0)):
        r = sorted([x for x in se[keyname]["lines"] if x["family"] == "ii90"], key=lambda x: x["D"])
        Dv = np.array([x["D"] for x in r])
        min_ = np.array([max(a["limit"] for a in x["angles"]) for x in r])            # worst angle
        i = int(np.where(min_ >= 0.1)[0][0])
        mm[w] = float(np.exp(np.interp(math.log(0.1), np.log(min_[i - 1:i + 1]), np.log(Dv[i - 1:i + 1]))))
    assert abs(mm[1.0] - 0.083) < 6e-4 and abs(mm[4.0] - 0.129) < 6e-4, mm           # earlier values (0.083, 0.129)
    macro("RuleMoMWone", fix(mm[1.0], 3), "results/posthoc_E2.json w1, family ii90: floor (limit) of the worst angle = 0.1 crossing, log-log interpolation = %.4f (earlier value: 0.083)" % mm[1.0])
    macro("RuleMoMWfour", fix(mm[4.0], 3), "results/posthoc_E2.json w4, family ii90: the same = %.4f (earlier value: 0.129)" % mm[4.0])
    for name, w in (("Wone", 1.0), ("Wtwo", 2.0), ("Wfour", 4.0)):
        macro("Rule" + name, fix(rule(0.1, w, C60), 3), "paper eq. (rule): eps_tol = 0.1, w = %g lambda, C_TM(1/2, 60) = %.4f -> %.4f (evaluation of the closed form)" % (w, C60, rule(0.1, w, C60)))
    sap = max(abs(rule(0.1, 1.0, C60) / mm[1.0] - 1), abs(rule(0.1, 2.0, C60) / hk["ii90_60"] - 1), abs(rule(0.1, 4.0, C60) / mm[4.0] - 1))
    macro("RuleDev", "%d" % int(upper(sap * 100, 0)), "rule / MoM limit - 1, w = 1, 2, 4 lambda (worst angle): max = %.4f, percent, rounded up" % sap)
    sap0 = rule(0.1, 2.0, C_TM(0.5, 0.0)) / hk["ii90_0"] - 1
    macro("RuleDevZero", "%d" % int(upper(sap0 * 100, 0)), "rule(C_TM(1/2, 0)) / D_used.ii90_0 - 1 = %.4f, percent, rounded up" % sap0)
    # inverse of the two-term form (manuscript eq. twoterm, half-plane coefficients): closed form, conservative rule (9.12.2026)

    def tau_two(D, w, th, p=0.5):
        ph0 = math.pi / 2 + math.radians(th); kd = K0 * D
        q1 = math.sqrt(2 * math.pi) * Qp(p); s1 = math.sin(ph0 / 2); s2 = math.sin(ph0)
        L = q1 * q1 * (s1 * s1 + s2 * s2) + math.sqrt(2) * q1 * q2p(p) * s1 * s2 * math.sqrt(kd) + q2p(p) ** 2 * s2 * s2 * kd
        return kd ** 1.5 / math.sqrt(K0 * w) * math.sqrt(L / math.sin(ph0))

    def rule_two(eps, w, th):
        lo, hi = 1e-4, 0.5
        for _ in range(200):
            m = 0.5 * (lo + hi)
            if tau_two(m, w, th) < eps:
                lo = m
            else:
                hi = m
        return 0.5 * (lo + hi)

    ik = [rule_two(0.1, 1.0, 60.0) / mm[1.0] - 1, rule_two(0.1, 2.0, 60.0) / hk["ii90_60"] - 1, rule_two(0.1, 4.0, 60.0) / mm[4.0] - 1,
          rule_two(0.1, 2.0, 0.0) / hk["ii90_0"] - 1, rule_two(0.1, 2.0, 30.0) / hk["ii90_30"] - 1]
    assert max(ik) < 0, ik                                                              # BELOW the MoM bound in all five cases (conservative)
    kay = "inverse of the two-term form / MoM bound - 1 (w = 1, 2, 4 @ 60; w = 2 @ 0, 30): " + ", ".join("%.4f" % v for v in ik)
    macro("RuleTwoBelowMin", "%d" % int(lower(-max(ik) * 100, 0)), kay + "; smallest absolute value, percent, rounded down")
    macro("RuleTwoBelowMax", "%d" % int(upper(-min(ik) * 100, 0)), kay + "; largest absolute value, percent, rounded up")
    # TE: how far the closed form of the main text (twoterm, half-plane coefficients) deviates at w = 2 lambda because of the far edge (small flap, Delta = 0.001)
    g1 = J("studies", "results", "g1_comparison_2d.json")

    def tau_two_te(D, w, th, p=0.5):
        ph0 = math.pi / 2 + math.radians(th); kd = K0 * D
        q1 = math.sqrt(2 * math.pi) * Qp(p); s1 = math.cos(ph0 / 2); s2 = math.cos(ph0)
        L = q1 * q1 * (s1 * s1 + s2 * s2) + math.sqrt(2) * q1 * q2p(p) * s1 * s2 * math.sqrt(kd) + q2p(p) ** 2 * s2 * s2 * kd
        return kd ** 1.5 / math.sqrt(K0 * w) * math.sqrt(L / math.sin(ph0))

    te = [tau_two_te(x["D"], 2.0, x["theta"]) / x["mom"] - 1 for x in sorted(g1, key=lambda x: x["theta"])
          if x["pol"] == "TE" and x["w"] == 2.0 and abs(x["p"] - 0.5) < 1e-12 and abs(x["D"] - 0.001) < 1e-12]
    assert len(te) == 3, te
    macro("TETwoFarEdge", "%d" % int(upper(max(abs(v) for v in te) * 100, 0)), "twoterm (half-plane a_n, TE) / MoM - 1, w = 2, p = 1/2, Delta = 0.001, theta = 0, 30, 60: " + ", ".join("%.4f" % v for v in te) + "; largest absolute value, percent, rounded up")
    # 3-D example: 1 lambda x 1 lambda, 90 degree flap; crossing tau = 0.1 of the worst excitation: MoM (level 2) and tau_sa (preregistered)
    sa = J(*UB, "prereg_sa.json")["plates"]["P1_1x1_d1"]["90"]
    Dv = np.array(FP3)
    tm = np.array([max(run("1x1", 2, 90, D)["tau"]) for D in FP3]); ts = np.array([max(sa["%g" % D]["tau_SA2"]) for D in FP3])

    def cut(y):
        i = int(np.where(y >= 0.1)[0][0])
        return float(np.exp(np.interp(math.log(0.1), np.log(y[i - 1:i + 1]), np.log(Dv[i - 1:i + 1]))))
    macro("RuleThreeMoM", fix(cut(tm), 3), "run_L1x1_d2_g90_D*.json: largest tau over the six excitations = 0.1, crossing (log-log interpolation) = %.4f" % cut(tm))
    macro("RuleThreeSa", fix(cut(ts), 3), "prereg_sa.json P1_1x1_d1.90: max tau_SA2 = 0.1 crossing (log-log interpolation) = %.4f" % cut(ts))
    macro("RuleThreeDev", "%d" % int(upper(abs(cut(ts) / cut(tm) - 1) * 100, 0)), "tau_sa limit / MoM limit - 1 = %.4f, percent, rounded up" % (cut(ts) / cut(tm) - 1))
    LOG.append("cost: e0/tau %s %s; (i) N=10 %s; online gain %s; (ii) cost %s; rule w=1,2,4: %.4f %.4f %.4f; MoM %.4f %.4f %.4f; 3-D %.4f (MoM) %.4f (tau_sa)"
                  % (e0["0.02"], e0["0.05"], v10, kz, r_ii, rule(0.1, 1.0, C60), rule(0.1, 2.0, C60), rule(0.1, 4.0, C60), mm[1.0], hk["ii90_60"], mm[4.0], cut(tm), cut(ts)))




# =====================================================================================================================
# 5. Strengthening studies: edge-wave K-matrix backbone.  Source: data/studies/results/*.json
# The macros start with "G".  No new computation: json reading, evaluation of closed forms, min / max, Richardson (from three numbers).
# =====================================================================================================================
GS = ("studies", "results")


def JG(name):
    return J(*GS, name)


def _ar(v, nd=3, separate="--"):
    return "%s%s%s" % (fix(min(v), nd), separate, fix(max(v), nd))


def _ric(t1, t2, t3):
    """Observed order and Richardson value from three levels (h, h/2, h/4)."""
    r = (t2 - t1) / (t3 - t2)
    return math.log(r) / math.log(2), t3 + (t3 - t2) / (r - 1)


def _law_consistent(file, D):
    """G7 (mesh consistency of the law): law with a fixed window (LAW_P2; edge coefficients from the depths 0.02..0.135 lambda), three mesh levels
    (h_e = 0.01 / 0.005 / 0.0025).  If the sequence is monotone and the observed order is between 0.3 and 3 the Richardson value, otherwise the finest level
    (same criterion as the G7 analysis).  Returns: (law, order or None)."""
    g = JG(file); t1, t2, t3 = (g["d%d" % d]["LAW_P2"]["%g" % D]["tau"] for d in (21, 1, 22))
    ys, ms = [], []
    for a, b, c in zip(t1, t2, t3):
        m = None
        if (b - a) * (c - b) > 0:
            m, r = _ric(a, b, c)
            if not 0.3 < m < 3: m = None
        ys.append(r if m is not None else c); ms.append(m)
    return ys, ms


def _law_fine(file, D):
    """THE LAW OF THE PAPER: fixed window (0.02..0.135 lambda), second-degree fit, FINEST flat-plate mesh
    (h_e = 0.0025 lambda); no Richardson extrapolation in the law.  Returns: (law, last refinement step d22/d1 - 1)."""
    g = JG(file); y1, y2 = (g["d%d" % d]["LAW_P2"]["%g" % D]["tau"] for d in (1, 22))
    return list(y2), [b / a - 1 for a, b in zip(y1, y2)]


def studies():
    # ------------------------------------------------------------------ Section 4: closed-form constants
    p = 0.5
    beta = (1 - p * p) / (2 * D_p(p))
    macro("GBetaHalf", fix(beta, 4), "closed form beta(1/2) = (1 - p^2)/(2 D_p) = %.6f" % beta)
    macro("GTwoBetaHalf", fix(2 * beta, 3), "closed form 2 beta(1/2) = %.6f (expected 0.577 Delta)" % (2 * beta))
    on = JG("g1_prereg_2d.json")["cases"]
    hl = {r["D"]: r["helm"] for r in on if r["pol"] == "TM" and r["w"] == 2.0 and r["p"] == 0.5 and r["theta"] == 0.0 and "helm" in r}
    bp = p * p * (1 - p * p)
    al = {}
    for D in (0.01, 0.05, 0.1):
        ep = 2 * math.pi * D / D_p(p)
        al[D] = hl[D] / ep ** 2 - bp * math.log(ep)
    assert max(al.values()) - min(al.values()) < 2e-6, al           # the closed form beta_p = p^2 (1 - p^2) also gives the three values in the json
    macro("GHelmAlphaHalf", fix(-al[0.01], 4), "g1_prereg_2d.json cases[TM, w=2, p=1/2].helm and beta_p = p^2(1-p^2): alpha_p = helm/eps'^2 - beta_p ln eps' = %.6f (same at three Delta, difference < 2e-6); macro is the absolute value" % al[0.01])
    macro("GHelmBetaHalf", fix(bp, 4), "closed form beta_p = p^2 (1 - p^2) = %.6f (p = 1/2); numerically equal to kmatrix_2d.helmholtz_d2" % bp)
    for name, D in (("GHelmRatA", 0.01), ("GHelmRatB", 0.05), ("GHelmRatC", 0.1)):
        macro(name, fix(-100 * hl[D], 1 if D > 0.01 else 2), "g1_prereg_2d.json helm (TM, p = 1/2, Delta = %g) = %.5f; macro in percent, absolute value" % (D, hl[D]))
    m3 = 0.9 * (9 * p * p - 1) / D_p(p)
    macro("GMthreeRatio", fix(m3, 3), "closed form m_3/(2 pi Q) = (9/10)(9 p^2 - 1)/D_p = %.5f (p = 1/2; expected 0.866)" % m3)

    # ------------------------------------------------------------------ Section 5: levels of the 2-D law (table)
    kr = JG("g1_comparison_2d.json")
    summ = JG("g1_summary_2d.json")

    def max_(pol, D, dz, main=True):
        v = [abs(r["o_" + dz]) for r in kr if r["pol"] == pol and abs(r["D"] - D) < 1e-12 and ("o_" + dz) in r
             and ((r["w"] == 2.0 and r["p"] == 0.5) if main else not (r["w"] == 2.0 and r["p"] == 0.5))]
        return 100 * max(v), len(v)
    body = ["% out/tab_law2d.tex -- GENERATED by tables/make_tables.py studies().  Source: data/studies/results/g1_comparison_2d.json (o_second, o_static, o_full);",
           "%   The equality with the summary g1_summary_2d.json is asserted.  Deviation = |prediction / MoM - 1|, max over the three incidence angles (0, 30, 60 degrees).",
           "\\begin{\\TableEnv}[t]", "\\centering",
           "\\caption{Largest deviation of the predicted floor from the computed floor in percent, over $\\theta_{i}=0^{\\circ}$, $30^{\\circ}$ and $60^{\\circ}$. The three levels are the two-term form \\eqref{eq:twoterm}, the static K-matrix \\eqref{eq:kappa} with the feedback \\eqref{eq:TK}, and the full law with the Helmholtz correction \\eqref{eq:helm}. The last two rows contain the six other flap angles ($p=1/4$, $1/3$, $0.42$, $2/3$, $3/4$ and $-1/2$ at $w=2\\lambda$) and the widths $w=1\\lambda$ and $4\\lambda$ ($p=1/2$).}",
           "\\label{tab:law2d}", "\\small",
           "\\begin{tabular}{@{}llcccccc@{}}", "\\toprule",
           " & & \\multicolumn{3}{c}{TM} & \\multicolumn{3}{c}{TE} \\\\", "\\cmidrule(lr){3-5}\\cmidrule(l){6-8}",
           "Case & $\\Delta/\\lambda$ & two-term & static & full & two-term & static & full \\\\", "\\midrule"]
    for main, Dl, et in ((True, (0.01, 0.02, 0.05, 0.1), "$p=1/2$, $w=2\\lambda$"), (False, (0.01, 0.05), "other $p$ and $w$")):
        for i, D in enumerate(Dl):
            h = []
            for pol in ("TM", "TE"):
                for dz in ("second", "static", "full"):
                    v, n = max_(pol, D, dz, main)
                    keyname = "%s|%s|D=%g|%s" % (pol, "p=1/2,w=2" if main else "other", D, dz)
                    assert abs(round(v, 2) - summ[keyname]) < 0.011, (keyname, v, summ[keyname])
                    h.append(fix(v, 1))
            body.append("%s & $%g$ & %s \\\\  %% SOURCE: g1_summary_2d.json %s|...|D=%g" % (et if i == 0 else "", D, " & ".join(h), "p=1/2,w=2" if main else "other", D))
        if main:
            body.append("\\midrule")
    body += ["\\bottomrule", "\\end{tabular}", "\\end{\\TableEnv}"]
    writeout("tab_law2d.tex", body)
    v1 = max(max_("TM", 0.1, "full")[0], max_("TE", 0.1, "full")[0])
    macro("GLawTwoDTen", fix(upper(v1, 0), 0), "g1_comparison_2d.json o_full, p = 1/2, w = 2, Delta = 0.1: TM %.2f, TE %.2f (rounded up; g1_summary_2d matches)" % (max_("TM", 0.1, "full")[0], max_("TE", 0.1, "full")[0]))
    v2 = max(max_(pol, D, "full", a)[0] for pol in ("TM", "TE") for (D, a) in ((0.01, True), (0.02, True), (0.05, True), (0.01, False), (0.05, False)))
    macro("GLawTwoDFive", fix(upper(v2, 1), 1), "g1_comparison_2d.json o_full, Delta <= 0.05, two polarizations, seven flap angles, three widths: max %.2f (rounded up)" % v2)
    for name, pol in (("GTwoTermTM", "TM"), ("GTwoTermTE", "TE")):
        macro(name + "Five", fix(max_(pol, 0.05, "second")[0], 1), "g1_comparison_2d.json o_second %s Delta = 0.05: %.2f" % (pol, max_(pol, 0.05, "second")[0]))
        macro(name + "Ten", fix(max_(pol, 0.1, "second")[0], 1), "g1_comparison_2d.json o_second %s Delta = 0.1: %.2f" % (pol, max_(pol, 0.1, "second")[0]))
    macro("GStaticTMTen", fix(max_("TM", 0.1, "static")[0], 1), "g1_comparison_2d.json o_static TM Delta = 0.1")
    macro("GStaticTETen", fix(max_("TE", 0.1, "static")[0], 1), "g1_comparison_2d.json o_static TE Delta = 0.1")
    v02 = [100 * abs(r["o_full"]) for r in kr if abs(r["D"] - 0.2) < 1e-12 and "o_full" in r]
    macro("GLawTwoDTwentyMin", fix(lower(min(v02), 0), 0), "g1_comparison_2d.json o_full, Delta = 0.2 (p = 1/2, w = 2; TM, TE, three angles): min %.2f (rounded down)" % min(v02))
    macro("GLawTwoDTwentyMax", fix(upper(max(v02), 0), 0), "same source: max %.2f (rounded up)" % max(v02))
    v3 = [100 * abs(r["o_full"]) for r in kr if abs(r["D"] - 0.001) < 1e-12 and "o_full" in r]
    macro("GLawTwoDSmall", fix(upper(max(v3), 1), 1), "g1_comparison_2d.json o_full, Delta = 0.001 (p = 1/2, w = 2): max %.3f (rounded up)" % max(v3))
    ks = JG("g1_truncation_2d.json")
    macro("GTruncFive", fix(upper(100 * max(abs(r["k3"]) for r in ks if r["D"] <= 0.05), 1), 1), "g1_truncation_2d.json k3 (3x3 truncation, |pred/MoM - 1|), Delta <= 0.05: max %.4f" % max(abs(r["k3"]) for r in ks if r["D"] <= 0.05))
    macro("GTruncTen", fix(upper(100 * max(abs(r["k3"]) for r in ks), 1), 1), "g1_truncation_2d.json k3, Delta <= 0.1: max %.4f" % max(abs(r["k3"]) for r in ks))

    # ------------------------------------------------------------------ Section 5: finite-width norm (G6)
    g6 = [r for r in JG("g6_comparison.json") if r["w"] >= 2.0]
    body = ["% out/tab_norm.tex -- GENERATED by tables/make_tables.py studies().  Source: data/studies/results/g6_comparison.json (norm_ratio_mom, norm_ratio, P1, P2).",
           "\\begin{table}[t]", "\\centering",
           "\\caption{TE case, perpendicular flap. Norm of the reference pattern relative to its physical-optics value from the method of moments and from \\eqref{eq:norm2}, and deviation of the single-interaction constant from the computed one with the norm \\eqref{eq:fAnorm} and with the norm \\eqref{eq:norm2}.}",
           "\\label{tab:norm}", "\\small", "\\begin{tabular}{@{}ccccrr@{}}", "\\toprule",
           "$w/\\lambda$ & $\\theta_{i}$ & norm, MoM & norm, \\eqref{eq:norm2} & \\eqref{eq:fAnorm} (\\%) & \\eqref{eq:norm2} (\\%) \\\\", "\\midrule"]
    for r in g6:
        body.append("$%g$ & $%d^{\\circ}$ & %s & %s & $%s$ & $%s$ \\\\" % (r["w"], r["theta"], fix(r["norm_ratio_mom"], 3), fix(r["norm_ratio"], 3),
                                                                  ("%+.1f" % (100 * r["P1"])).replace("-", "-"), "%+.1f" % (100 * r["P2"])))
    body += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    writeout("tab_norm.tex", body)
    vn = max(abs(r["norm_ratio"] / r["norm_ratio_mom"] - 1) for r in g6)
    macro("GNormDev", fix(upper(100 * vn, 1), 1), "g6_comparison.json w >= 2: max |norm_ratio / norm_ratio_mom - 1| = %.5f (rounded up)" % vn)
    s2 = [r for r in g6 if r["w"] == 2.0 and r["theta"] == 60.0][0]; s4 = [r for r in g6 if r["w"] == 4.0 and r["theta"] == 60.0][0]
    macro("GTEsixtyPone", fix(100 * abs(s2["P1"]), 1), "g6_comparison.json w = 2, theta = 60: P1 = %.4f (absolute value, percent)" % s2["P1"])
    macro("GTEsixtyPtwo", fix(100 * abs(s2["P2"]), 1), "same source: P2 = %.4f" % s2["P2"])
    macro("GTEsixtyPoneWfour", fix(100 * abs(s4["P1"]), 1), "g6_comparison.json w = 4, theta = 60: P1 = %.4f" % s4["P1"])
    macro("GTEsixtyPtwoWfour", fix(100 * abs(s4["P2"]), 1), "same source: P2 = %.4f" % s4["P2"])
    macro("GPtwoMax", fix(upper(100 * max(abs(r["P2"]) for r in g6), 1), 1), "g6_comparison.json w >= 2, nine points: max |P2| = %.4f (w = 2, theta = 30)" % max(abs(r["P2"]) for r in g6))

    # ------------------------------------------------------------------ Section 6.2: RCS (G4(d)) and total field (G4(b))
    AND = {1: 11.495, 2: 194.65}        # [K] Andersson 1993, Fig. 11(c), (d), singular basis N = 16: read 11.49-11.50 (+-0.04), 194.6-194.7 (+-0.5)
    outer = {}
    for L in (1, 2):
        v = []
        for hinner in ("0.085", "0.05"):
            d = JG("g4d_rcs_L%d_hinner%s.json" % (L, hinner))["extrapolation"]
            v += [d["aitken"], d["first_order"]]
        outer[L] = v
    assert 11.455 < min(outer[1]) and max(outer[1]) < 11.47 and 193.05 < min(outer[2]) and max(outer[2]) < 193.2
    o1 = sum(outer[1]) / 4; o2 = sum(outer[2]) / 4
    macro("GRcsOne", fix(o1, 2), "g4d_rcs_L1_hinner{0.085,0.05}.json extrapolation.{aitken,first_order}: %s; mean %.4f" % (", ".join("%.4f" % x for x in outer[1]), o1))
    macro("GRcsOneUnc", fix(upper(max(abs(x - o1) for x in outer[1]), 2), 2), "largest difference of the same four values from their mean %.4f (rounded up)" % max(abs(x - o1) for x in outer[1]))
    macro("GRcsTwo", fix(o2, 1), "g4d_rcs_L2_hinner{0.085,0.05}.json extrapolation: %s; mean %.3f" % (", ".join("%.2f" % x for x in outer[2]), o2))
    macro("GRcsTwoUnc", fix(upper(max(abs(x - o2) for x in outer[2]), 1), 1), "largest difference of the same four values from their mean %.3f (rounded up)" % max(abs(x - o2) for x in outer[2]))
    macro("GRcsAndOne", "11.50", "[K] Andersson 1993, p. 111, Fig. 11(c), singular basis N = 16: read 11.49-11.50 (+-0.04)")
    macro("GRcsAndTwo", "194.6", "[K] same source, Fig. 11(d): read 194.6-194.7 (+-0.5)")
    macro("GRcsDbOne", fix(10 * math.log10(AND[1] / round(o1, 2)), 3), "10 log10(11.495 / %.2f) = %.4f dB (middle of the read range / rounded extrapolated value)" % (round(o1, 2), 10 * math.log10(AND[1] / round(o1, 2))))
    macro("GRcsDbTwo", fix(10 * math.log10(AND[2] / round(o2, 1)), 3), "10 log10(194.65 / %.1f) = %.4f dB (expected 0.035)" % (round(o2, 1), 10 * math.log10(AND[2] / round(o2, 1))))
    r85 = JG("g4d_rcs_L1_hinner0.085.json")
    pole = max(abs(v["sigma_E1"] / v["sigma_E2"] - 1) for k, v in r85["levels"].items() if k == "0.0025")
    sg = J("crosscheck3d", "results", "evaluation.json")["RCS"]
    macro("GRcsPol", sci(pole, 0, "upper"), "g4d_rcs_L1_hinner0.085.json levels['0.0025']: |sigma_E1 / sigma_E2 - 1| = %.2e (rounded up)" % pole)
    macro("GRcsNG", fix(sg["NG_FP_extrapolation_first_order"], 2), "crosscheck3d/results/evaluation.json RCS.NG_FP_extrapolation_first_order = %.4f (NGSolve, unstructured mesh)" % sg["NG_FP_extrapolation_first_order"])
    b4 = JG("g4b_analysis2.json")
    cap = [x for D in b4 for x in b4[D]["dF_crossed"]["0.005_0.0025"]]
    dsd = [x for D in b4 for x in b4[D]["dF_extrap_value"]]
    tod = [x for D in b4 for x in b4[D]["tau_ratio_extrap"]]
    macro("GdFCross", sci(max(cap), 1, "upper"), "g4b_analysis2.json D*.dF_crossed['0.005_0.0025'] (NGSolve h = 0.005 <-> first code, four-edge family h = 0.0025), three Delta x six excitations: max %.3e (rounded up)" % max(cap))
    macro("GdFExt", sci(max(dsd), 1, "upper"), "g4b_analysis2.json D*.dF_extrap_value: max %.3e (rounded up)" % max(dsd))
    macro("GTauCodes", fix(upper(100 * max(abs(x - 1) for x in tod), 1), 1), "g4b_analysis2.json D*.tau_ratio_extrap: %.4f-%.4f; max dev percent (rounded up)" % (min(tod), max(tod)))
    inner = {h: [x for D in b4 for x in b4[D]["dF_pilot4_inner"][h]] for h in ("0.02", "0.01", "0.005")}
    es = {h: [x for D in b4 for x in b4[D]["dF_crossed"][h + "_" + h]] for h in ("0.02", "0.01", "0.005")}
    smp = [b4[D]["dF_pilot4_inner"]["0.02"][i] / b4[D]["dF_pilot4_inner"]["0.01"][i] for D in b4 for i in range(6)] + [b4[D]["dF_pilot4_inner"]["0.01"][i] / b4[D]["dF_pilot4_inner"]["0.005"][i] for D in b4 for i in range(6)]
    for name, h in (("GdFInA", "0.02"), ("GdFInB", "0.01"), ("GdFInC", "0.005")):
        macro(name, sci(max(inner[h]), 1, "upper"), "g4b_analysis2.json D*.dF_pilot4_inner['%s'] (four-edge family, h -> 0.0025): max %.3e (rounded up)" % (h, max(inner[h])))
    ng = {h: [x for D in b4 for x in b4[D]["dF_NG_inner"][h]] for h in ("0.02", "0.01")}
    macro("GdFNgA", sci(max(ng["0.02"]), 1, "upper"), "g4b_analysis2.json D*.dF_NG_inner['0.02'] (NGSolve family, h -> 0.005): max %.3e (rounded up)" % max(ng["0.02"]))
    macro("GdFNgB", sci(max(ng["0.01"]), 1, "upper"), "g4b_analysis2.json D*.dF_NG_inner['0.01']: max %.3e (rounded up)" % max(ng["0.01"]))
    LOG.append("strengthening: dF pilot4 inner %s; equal h crossed %s" % ({h: (min(v), max(v)) for h, v in inner.items()}, {h: (min(v), max(v)) for h, v in es.items()}))

    # ------------------------------------------------------------------ Section 6.1, 6.3: mesh family, Richardson, law (G4(c), G2, G4(a), G1.3)
    L2 = JG("g4c_analysis_L2x2.json"); L1 = JG("g4c_analysis_L1x1.json"); L1h = JG("g4c_L1x1.json"); L15 = JG("g2_L1.5_richardson_D0.02.json")
    # 1 lambda, Delta = 0.02: corrected family (h_e; flap cell) = (0.01; 2), (0.005; 4), (0.0025; 8)
    t = [L1h["d21_n2_D0.02"]["tau"], L1h["d1_D0.02"]["tau"], L1h["d22_n8_D0.02"]["tau"]]
    assert (L1h["d21_n2_D0.02"]["flap_cell"], L1h["d1_D0.02"]["flap_cell"], L1h["d22_n8_D0.02"]["flap_cell"]) == (2, 4, 8)
    mr = [_ric(t[0][i], t[1][i], t[2][i]) for i in range(6)]
    one02 = dict(order=[m for m, r in mr], ric_over_LAW=[mr[i][1] / L1["D0.02"]["LAW"][i] for i in range(6)], ric_over_fine=[mr[i][1] / t[2][i] for i in range(6)])
    G7 = JG("law_mesh_consistency.json")["cases"]
    def _g7(keyn, file, D, d, meas):
        c = G7[keyn]; yr, ms = _law_consistent(file, D); ys, step = _law_fine(file, D)
        assert max(abs(a / b - 1) for a, b in zip(yr, c["law_consistent"])) < 1e-12 and max(abs(a / b - 1) for a, b in zip(meas, c["meas_richardson"])) < 1e-12
        assert max(abs(a / b - 1) for a, b in zip(ys, c["LAW_P2"]["d22"])) < 1e-12
        return dict(order=d["order"], ric_over_fine=d["ric_over_fine"], order_law=[m for m in ms if m is not None], n_ric=sum(m is not None for m in ms),
                    ric_over_LAW=[a / b for a, b in zip(meas, ys)], ric_over_riclaw=[a / b for a, b in zip(meas, yr)], step=max(abs(x) for x in step), recorded=d["ric_over_LAW"], law=ys)
    one15 = dict(order=L15["order"], ric_over_LAW=L15["ric_over_LAW"], ric_over_fine=[L15["richardson"][i] / L15["tau"][2][i] for i in range(6)])
    lines = [("$1\\lambda$", "0.02", _g7("L1x1_D0.02", "g7_law_L1x1.json", 0.02, one02, [r for m, r in mr]), "g4c_L1x1.json d21_n2 / d1 / d22_n8 (tau) / law_mesh_consistency.json L1x1_D0.02.law_consistent"),
                ("", "0.05", _g7("L1x1_D0.05", "g7_law_L1x1.json", 0.05, L1["D0.05"], L1["D0.05"]["richardson"]), "g4c_analysis_L1x1.json D0.05.richardson / law_mesh_consistency.json L1x1_D0.05"),
                ("", "0.1", _g7("L1x1_D0.1", "g7_law_L1x1.json", 0.1, L1["D0.1"], L1["D0.1"]["richardson"]), "g4c_analysis_L1x1.json D0.1.richardson / law_mesh_consistency.json L1x1_D0.1"),
                ("$1.5\\lambda$", "0.02", _g7("L1.5x1.5_D0.02", "g7_law_L1.5x1.5.json", 0.02, one15, L15["richardson"]), "g2_L1.5_richardson_D0.02.json richardson / law_mesh_consistency.json L1.5x1.5_D0.02"),
                ("$2\\lambda$", "0.02", _g7("L2x2_D0.02", "g7_law_L2x2.json", 0.02, L2["D0.02"], L2["D0.02"]["richardson"]), "g4c_analysis_L2x2.json D0.02.richardson / law_mesh_consistency.json L2x2_D0.02"),
                ("", "0.05", _g7("L2x2_D0.05", "g7_law_L2x2.json", 0.05, L2["D0.05"], L2["D0.05"]["richardson"]), "g4c_analysis_L2x2.json D0.05.richardson / law_mesh_consistency.json L2x2_D0.05"),
                ("", "0.1", _g7("L2x2_D0.1", "g7_law_L2x2.json", 0.1, L2["D0.1"], L2["D0.1"]["richardson"]), "g4c_analysis_L2x2.json D0.1.richardson / law_mesh_consistency.json L2x2_D0.1")]
    n_ric = sum(d["n_ric"] for (_, _, d, _) in lines)
    body = ["% out/tab_law3d.tex -- GENERATED by tables/make_tables.py studies().  Source: data/studies/results/law_mesh_consistency.json (G7), g7_law_L*.json, g4c_analysis_L{1x1,2x2}.json, g4c_L1x1.json, g2_L1.5_richardson_D0.02.json.",
           "\\begin{\\TableEnv}[t]", "\\centering",
           "\\caption{Square plates with a perpendicular flap along one edge. Richardson value of the floor divided by the law \\eqref{eq:tauT} from the finest flat-plate mesh, for the six excitations (E1 to E6). The columns before the ratios give the observed order of the mesh family of the floor and the change of the law in the last refinement.}",
           "\\label{tab:law3d}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{@{}llccrrrrrr@{}}", "\\toprule",
           " & & order & last step & \\multicolumn{6}{c}{floor / law} \\\\", "\\cmidrule(l){5-10}",
           "$L$ & $\\Delta/\\lambda$ & of the floor & of the law (\\%) & E1 & E2 & E3 & E4 & E5 & E6 \\\\", "\\midrule"]
    body2 = ["% out/tab_law3d_ric.tex -- GENERATED by tables/make_tables.py studies().  SUPPLEMENT: the law also extrapolated by Richardson (law_mesh_consistency.json ratio_consistent).",
            "\\begin{table}[t]", "\\centering",
            "\\caption{As Table~\\ref{tab:law3d}, with the Richardson value of the law in place of its finest level. The second column of orders is the observed order of the law in the cases in which its three levels are monotonic.}",
            "\\label{tab:law3dric}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{@{}llccrrrrrr@{}}", "\\toprule",
            " & & \\multicolumn{2}{c}{observed order} & \\multicolumn{6}{c}{floor / law, both extrapolated} \\\\", "\\cmidrule(lr){3-4}\\cmidrule(l){5-10}",
            "$L$ & $\\Delta/\\lambda$ & floor & law & E1 & E2 & E3 & E4 & E5 & E6 \\\\", "\\midrule"]
    for (Lt, Dt, d, kay) in lines:
        if Lt and Lt != "$1\\lambda$":
            body.append("\\addlinespace"); body2.append("\\addlinespace")
        body.append("%s & $%s$ & %s & %s & %s \\\\  %% SOURCE: %s (law: LAW_P2.d22)" % (Lt, Dt, _ar(d["order"], 1), fix(upper(100 * d["step"], 1), 1),
                                                                 " & ".join(fix(x, 3) for x in d["ric_over_LAW"]), kay))
        body2.append("%s & $%s$ & %s & %s & %s \\\\  %% SOURCE: %s (law: law_consistent)" % (Lt, Dt, _ar(d["order"], 1), _ar(d["order_law"], 1),
                                                                 " & ".join(fix(x, 3) for x in d["ric_over_riclaw"]), kay))
    body += ["\\bottomrule", "\\end{tabular}", "\\end{\\TableEnv}"]; body2 += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    writeout("tab_law3d_ric.tex", body2)
    writeout("tab_law3d.tex", body)
    LOG.append("strengthening: 1 lambda Delta = 0.02 corrected family: order %s; Richardson / SA-T %s (expected 1.001-1.006)" % (_ar(one02["order"]), _ar(one02["ric_over_LAW"])))
    tum_m = [m for (_, _, d, _) in lines for m in d["order"]]
    macro("GOrderMin", fix(lower(min(tum_m), 1), 1), "tab_law3d: observed order, seven rows x six excitations, min %.3f (rounded down)" % min(tum_m))
    macro("GOrderMax", fix(upper(max(tum_m), 1), 1), "same source: max %.3f (rounded up)" % max(tum_m))
    for name, d in (("GRicFineTwo", L2["D0.02"]), ("GRicFineFive", L2["D0.05"]), ("GRicFineTen", L2["D0.1"])):
        macro(name, fix(100 * (max(d["ric_over_fine"]) - 1), 1), "g4c_analysis_L2x2.json ric_over_fine: max %.4f (percent)" % max(d["ric_over_fine"]))
    S7 = {(Lt0, Dt): d for (Lt0, (_, Dt, d, _)) in zip(("1", "1", "1", "1.5", "2", "2", "2"), lines)}
    for name, d in (("GLawTwoLTwo", S7["2", "0.02"]), ("GLawTwoLFive", S7["2", "0.05"]), ("GLawTwoLTen", S7["2", "0.1"]), ("GLawOneLTwo", S7["1", "0.02"]), ("GLawOneLFive", S7["1", "0.05"]), ("GLawOneLTen", S7["1", "0.1"])):
        v = max(abs(x - 1) for x in d["ric_over_LAW"])
        macro(name, fix(upper(100 * v, 1), 1), "ric_over_LAW %s: max dev %.4f (percent, rounded up)" % (_ar(d["ric_over_LAW"]), v))
    # ---- G7: mesh consistency of the law (law_mesh_consistency.json)
    c15 = S7["1.5", "0.02"]["ric_over_LAW"]
    macro("GLawConsMin", fix(min(c15), 3), "law_mesh_consistency.json L1.5x1.5_D0.02.ratio_P2_d22 min = %.4f (Richardson meas / law from the finest mesh)" % min(c15))
    macro("GLawConsMax", fix(max(c15), 3), "same source, max = %.4f" % max(c15))
    tum = [x for d in S7.values() for x in d["ric_over_LAW"]]
    assert max(tum) < 1.0
    for name, D in (("Two", "0.02"), ("Five", "0.05"), ("Ten", "0.1")):
        vv = [x for (Lt0, Dt), d in S7.items() if Dt == D for x in d["ric_over_LAW"]]
        macro("GLawAll" + name, fix(upper(100 * max(abs(x - 1) for x in vv), 1), 1), "tab_law3d, Delta = %s, all plates x six excitations: ratio %s; max dev (percent, rounded up)" % (D, _ar(vv)))
        macro("GLawAllMin" + name, fix(lower(min(vv), 3), 3), "same source: ratio min (rounded down)"); macro("GLawAllMax" + name, fix(upper(max(vv), 3), 3), "same source: ratio max (rounded up)")
    macro("GLawRatioMin", fix(lower(min(tum), 2), 2), "tab_law3d: seven rows x six excitations, ratio min %.4f (rounded down)" % min(tum))
    macro("GLawRatioMax", fix(max(tum), 3), "same source: max %.4f" % max(tum))
    rf = max(abs(a / b - 1) for k, c in G7.items() for a, b in zip(c["law_consistent"], c["LAW_P2"]["d22"]))
    rr = [x for d in S7.values() for x in d["ric_over_riclaw"]]
    macro("GLawRicRatioMin", fix(lower(min(rr), 3), 3), "tab_law3d_ric (supplement; law also by Richardson): ratio min %.4f (rounded down)" % min(rr))
    macro("GLawRicRatioMax", fix(upper(max(rr), 3), 3), "same source: max %.4f (rounded up)" % max(rr))
    macro("GLawRicFine", fix(upper(100 * rf, 1), 1), "law_mesh_consistency.json law_consistent / LAW_P2.d22 - 1 (Richardson value of the law <-> finest level; seven cases x six excitations): max absolute %.4f (percent, rounded up)" % rf)
    macro("GLawRicCount", str(n_ric), "law_mesh_consistency.json P2_richardson_used: how many of the 42 cases (monotone, order 0.3..3)")
    macro("GLawRicRest", str(42 - n_ric), "same source: number of cases without Richardson (finest level taken)")
    mo = [m for d in S7.values() for m in d["order_law"]]
    macro("GLawOrdMin", fix(lower(min(mo), 1), 1), "law_mesh_consistency.json LAW_P2_order (%d cases with Richardson): min %.3f (rounded down)" % (n_ric, min(mo)))
    macro("GLawOrdMax", fix(upper(max(mo), 1), 1), "same source: max %.3f (rounded up)" % max(mo))
    def _g7m(keyn, f=lambda v: max(abs(x) for x in v), Ds=("0.02", "0.05", "0.1"), Ls=("1x1", "2x2")):
        return {D: max(f(G7["L%s_D%s" % (L, D)][keyn]) for L in Ls) for D in Ds}
    v = _g7m("LAW_P2_d22_over_d1_minus1"); v15 = max(abs(x) for x in G7["L1.5x1.5_D0.02"]["LAW_P2_d22_over_d1_minus1"])
    macro("GLawFixStep", fix(upper(100 * max(max(v.values()), v15), 1), 1), "law_mesh_consistency.json LAW_P2_d22_over_d1_minus1 (fixed window; seven cases x six excitations): max absolute %.4f (percent, rounded up)" % max(max(v.values()), v15))
    v = _g7m("LAW_d22_over_d1_minus1", f=max); w = _g7m("LAW_d1_over_d21_minus1", f=max)
    for name, D in (("Two", "0.02"), ("Five", "0.05"), ("Ten", "0.1")):
        macro("GRuleDrift" + name, fix(upper(100 * v[D], 1), 1), "law_mesh_consistency.json LAW_d22_over_d1_minus1 (cell-count preregistered rule; 1 and 2 lambda, Delta = %s): max increase %.4f (previous step %.4f); percent, rounded up" % (D, v[D], w[D]))
    u1 = max(abs(a / b - 1) for c in G7.values() for a, b in zip(c["LAW_U1"]["d22"], c["LAW_U1"]["d21"]))
    macro("GLawFirstStep", fix(upper(100 * u1, 1), 1), "law_mesh_consistency.json LAW_U1 d22 / d21 - 1 (second edge coefficient zero; seven cases x six excitations): max absolute %.4f (percent, rounded up)" % u1)
    pw = {D: max(abs(x) for k, c in G7.items() if k.endswith("_D" + D) for x in c["window_sensitivity_d1"]) for D in ("0.02", "0.05", "0.1")}
    macro("GLawWinSmall", fix(upper(100 * max(pw["0.02"], pw["0.05"]), 1), 1), "law_mesh_consistency.json window_sensitivity_d1 (level 1: fixed window / cell rule - 1), Delta = 0.02, 0.05: max absolute %.4f (percent, rounded up)" % max(pw["0.02"], pw["0.05"]))
    macro("GLawWinTen", fix(upper(100 * pw["0.1"], 1), 1), "same source, Delta = 0.1: max absolute %.4f (percent, rounded up)" % pw["0.1"])
    gp = {D: [1 - x for (Lt0, Dt), d in S7.items() if Dt == D for x in d["ric_over_LAW"]] for D in ("0.02", "0.05", "0.1")}
    macro("GGapTwo", fix(upper(100 * max(gp["0.02"]), 1), 1), "tab_law3d: 1 - ratio, Delta = 0.02 (three plates): %s; max (percent, rounded up)" % _ar(gp["0.02"], 4))
    macro("GGapFive", fix(upper(100 * max(gp["0.05"]), 1), 1), "tab_law3d: 1 - ratio, Delta = 0.05: %s; max (percent, rounded up)" % _ar(gp["0.05"], 4))
    macro("GGapTenMin", fix(lower(100 * min(gp["0.1"]), 1), 1), "tab_law3d: 1 - ratio, Delta = 0.1: %s; min (percent, rounded down)" % _ar(gp["0.1"], 4))
    macro("GGapTenMax", fix(upper(100 * max(gp["0.1"]), 1), 1), "same source: max (percent, rounded up)")
    ib = JG("law_mesh_consistency.json")["two_dim"]
    assert min(ib["TM_D0.1"]["o_full"] + ib["TM_D0.05"]["o_full"] + ib["TM_D0.02"]["o_full"]) > 0
    macro("GGapTwoDTenMin", fix(lower(100 * min(ib["TM_D0.1"]["o_full"]), 1), 1), "law_mesh_consistency.json two_dim.TM_D0.1.o_full (2-D TM, w = 2 lambda, p = 1/2, theta = 0, 30, 60: full law / MoM - 1): %s; min (percent, rounded down)" % _ar(ib["TM_D0.1"]["o_full"], 4))
    macro("GGapTwoDTenMax", fix(upper(100 * max(ib["TM_D0.1"]["o_full"]), 1), 1), "same source: max (percent, rounded up)")
    # ---- G8: window and degree of the fit (g8_window_summary.json; preregistered criteria "G8")
    g8 = JG("g8_window_summary.json"); g8l = g8["plate"]
    assert g8["verdict"]["criterion2_held"] and not any(g8["verdict"]["criterion1_held"].values())
    macro("GWinInner", fix(upper(100 * g8["verdict"]["criterion2_mmin_max"], 1), 1), "g8_window_summary.json verdict.criterion2_mmin_max = %.4f (inner end at the 3rd, 4th, 5th cell boundary, outer end 0.135; finest mesh; three plates, three Delta, six excitations); percent, rounded up" % g8["verdict"]["criterion2_mmin_max"])
    for name, deg in (("One", "1"), ("Two", "2"), ("Three", "3")):
        macro("GWinDeg" + name, fix(upper(100 * g8["verdict"]["criterion1_max"][deg], 1), 1), "g8_window_summary.json verdict.criterion1_max[%s] = %.4f (spread of the law over the four windows, Delta = 0.1, finest mesh, fit degree %s; three plates); percent, rounded up" % (deg, g8["verdict"]["criterion1_max"][deg], deg))
    macro("GWinLevels", fix(upper(100 * g8["verdict"]["criterion2_plateau_max"], 1), 1), "g8_window_summary.json verdict.criterion2_plateau_max = %.4f (same window, h_e = 0.005 <-> 0.0025); percent, rounded up" % g8["verdict"]["criterion2_plateau_max"])
    for name, D in (("Two", "0.02"), ("Five", "0.05"), ("Ten", "0.1")):
        c3 = max(abs(x - 1) for L in g8l for x in g8l[L]["D" + D]["deg3_over_deg2_W3_d22"])
        macro("GWinCubic" + name, fix(upper(100 * c3, 1), 1), "g8_window_summary.json deg3_over_deg2_W3_d22, Delta = %s (three plates): max dev %.4f; percent, rounded up" % (D, c3))
        nr = max(g8l[L]["D" + D]["criterion1_d22_deg2"] for L in g8l)
        macro("GWinNear" + name, fix(upper(100 * nr, 1), 1), "g8_window_summary.json criterion1_d22_deg2, Delta = %s (spread over the four windows W1..W4; W1 = 0.006-0.052 near the edge): max %.4f; percent, rounded up" % (D, nr))
        wo = [1 - x for k, c in G7.items() if k.endswith("_D" + D) for x in c["ratio_rule_d22"]]
        macro("GLawWorst" + name, fix(upper(100 * max(wo), 1), 1), "law_mesh_consistency.json ratio_rule_d22 (Richardson meas / law with the window near the edge, finest mesh), Delta = %s: 1 - ratio %s; max (percent, rounded up)" % (D, _ar(wo, 4)))
    macro("GLawBlindMin", fix(min(L15["ric_over_LAW"]), 3), "g2_L1.5_richardson_D0.02.json ric_over_LAW min = %.4f" % min(L15["ric_over_LAW"]))
    macro("GLawBlindMax", fix(max(L15["ric_over_LAW"]), 3), "same source, max = %.4f" % max(L15["ric_over_LAW"]))
    macro("GTwoTermLTenMin", fix(min(L2["D0.1"]["ric_over_SA3"]), 2), "g4c_analysis_L2x2.json D0.1.ric_over_SA3 (without the K-matrix correction, semi-analytic form): min %.4f" % min(L2["D0.1"]["ric_over_SA3"]))
    macro("GTwoTermLTenMax", fix(max(L2["D0.1"]["ric_over_SA3"]), 2), "same source: max %.4f" % max(L2["D0.1"]["ric_over_SA3"]))
    macro("GLevelOneGapMin", fix(lower(100 * (min(L2["D0.02"]["ric_over_d1"] + L2["D0.05"]["ric_over_d1"]) - 1), 1), 1), "g4c_analysis_L2x2.json ric_over_d1 (Delta = 0.02, 0.05): min")
    macro("GLevelOneGapMax", fix(upper(100 * (max(L2["D0.02"]["ric_over_d1"] + L2["D0.05"]["ric_over_d1"]) - 1), 1), 1), "same source: max")
    k3 = JG("g1_comparison_3d.json")
    sa2 = k3["P1"]["0.1"]["ratio_SA2"]; yat = k3["P1"]["0.1"]["ratio_LAW"]
    macro("GSpreadTwoTerm", fix(100 * (max(sa2) - min(sa2)), 0), "g1_comparison_3d.json P1['0.1'].ratio_SA2: %s; spread (points)" % _ar(sa2))
    macro("GSpreadLaw", fix(100 * (max(yat) - min(yat)), 0), "g1_comparison_3d.json P1['0.1'].ratio_LAW: %s; spread (points)" % _ar(yat))
    macro("GSlopeEfourMeas", fix(k3["slope_measured"][3], 2), "g1_comparison_3d.json slope_measured[E4] = %.4f (0.02 -> 0.1 lambda)" % k3["slope_measured"][3])
    # Delta = 0.01: extrapolated value in the flap cell (Aitken; n = 4, 8, 16) / mesh-consistent law (G8 extra: g8_law_L1x1_D001.json).  Code check: same extrapolated value
    # with the old law (g1_prereg_3d_L1x1_d2.json, cell rule) it must reproduce g4a_summary.json.
    a4 = JG("g4a_summary.json"); ka = JG("g4a_flap_mesh.json"); yes = JG("g1_prereg_3d_L1x1_d2.json")["table"]["g90_D0.01"]["LAW"]["tau"]
    # Same-level comparison: plate mesh h_e = 0.005 (level 1) <-> law d1; h_e = 0.0025 (level 2) <-> law d22 (both with the fixed window).  The plate mesh
    # has only two levels (no Richardson), so the law is not extrapolated either.
    y001 = JG("g8_law_L1x1_D001.json"); v = []; v4 = []
    for dz in (1, 2):
        t4, t8, t16 = (ka["d%d_D0.01_n%d" % (dz, n)]["tau"] for n in (4, 8, 16))
        outer = [c + (c - b) / ((b - a) / (c - b) - 1) for a, b, c in zip(t4, t8, t16)]
        assert max(abs(x / y / z - 1) for x, y, z in zip(outer, yes, a4["d%d_extrap_over_LAW" % dz])) < 1e-9
        yt001 = y001["d1" if dz == 1 else "d22"]["LAW_P2"]["0.01"]["tau"]
        v += [x / y for x, y in zip(outer, yt001)]; v4 += [x / y for x, y in zip(t4, yt001)]
    macro("GSmallFlapDev", fix(upper(100 * max(abs(x - 1) for x in v), 1), 1), "g4a_flap_mesh.json (two plate meshes, extrapolated value in the flap cell) / law with the fixed window on the same plate mesh (g8_law_L1x1_D001.json d1, d22), Delta = 0.01: %s; max deviation (percent, rounded up)" % _ar(v))
    macro("GSmallFlapFourMin", fix(lower(100 * (1 - max(v4)), 1), 1), "g4a_flap_mesh.json n = 4 / mesh-consistent law: %s; deficit (percent) min" % _ar(v4))
    macro("GSmallFlapFourMax", fix(upper(100 * (1 - min(v4)), 1), 1), "same source: deficit max")

    # ------------------------------------------------------------------ Section 6.4: plate size (G2)
    bo = JG("g2_size_scale.json")
    body = ["% out/tab_qeff.tex -- GENERATED by tables/make_tables.py studies().  Source: data/studies/results/g2_size_scale.json (q_ric, q_meas_d1, q15_meas); law: g7_law_L*.json LAW_P2 (fixed window; the 0.02 row is the mesh-consistent law, the others level 1; G7).",
           "\\begin{table}[t]", "\\centering",
           "\\caption{Effective exponent $q=-\\dd\\ln\\tau/\\dd\\ln L$ of the plate size for the six excitations, from the computed floors and from the law \\eqref{eq:tauT}.}",
           "\\label{tab:qeff}", "\\small", "\\begin{tabular}{@{}lllrrrrrr@{}}", "\\toprule",
           "Plates & $\\Delta/\\lambda$ & & E1 & E2 & E3 & E4 & E5 & E6 \\\\", "\\midrule"]
    f6 = lambda v: " & ".join("$%s$" % fix(x, 2) for x in v)
    # G7: law exponent with the same criterion: consistent law against the Richardson measurement (q_ric), level-1 fixed-window law against the level-1 measurement
    def _qy(La, Lb, D, kind):
        fa, fb = "g7_law_L%sx%s.json" % (La, La), "g7_law_L%sx%s.json" % (Lb, Lb)
        sa = _law_fine(fa, D)[0] if kind == "hold" else JG(fa)["d1"]["LAW_P2"]["%g" % D]["tau"]
        yb = _law_fine(fb, D)[0] if kind == "hold" else JG(fb)["d1"]["LAW_P2"]["%g" % D]["tau"]
        return [-math.log(b / a) / math.log(float(Lb) / float(La)) for a, b in zip(sa, yb)]
    for D in ("0.02", "0.05", "0.1"):
        bo["D" + D]["q_LAW_old"] = bo["D" + D]["q_LAW"]; bo["D" + D]["q15_LAW_old"] = bo["D" + D]["q15_LAW"]
        bo["D" + D]["q_LAW_d1"] = _qy("1", "2", float(D), "d1"); bo["D" + D]["q15_LAW"] = _qy("1", "1.5", float(D), "d1")
        bo["D" + D]["q_LAW"] = _qy("1", "2", float(D), "hold") if D == "0.02" else bo["D" + D]["q_LAW_d1"]
    for D, keyn in (("0.02", "q_ric"), ("0.1", "q_meas_d1")):
        body.append("$1\\lambda\\to2\\lambda$ & $%s$ & computed & %s \\\\  %% SOURCE: g2_size_scale.json D%s.%s" % (D, f6(bo["D" + D][keyn]), D, keyn))
        body.append(" & & law & %s \\\\  %% SOURCE: D%s.q_LAW" % (f6(bo["D" + D]["q_LAW"]), D))
    body.append("\\addlinespace")
    for D in ("0.02", "0.1"):
        body.append("$1\\lambda\\to1.5\\lambda$ & $%s$ & computed & %s \\\\  %% SOURCE: g2_size_scale.json D%s.q15_meas" % (D, f6(bo["D" + D]["q15_meas"]), D))
        body.append(" & & law & %s \\\\  %% SOURCE: D%s.q15_LAW" % (f6(bo["D" + D]["q15_LAW"]), D))
    body += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    writeout("tab_qeff.tex", body)
    q = bo["D0.02"]["q_ric"]
    macro("GQeffMin", fix(min(q), 2), "g2_size_scale.json D0.02.q_ric min %.4f (1 -> 2 lambda, Richardson values)" % min(q))
    macro("GQeffMax", fix(max(q), 2), "same source: max %.4f" % max(q))
    dq = max(max(abs(a - b) for a, b in zip(bo["D0.02"]["q_ric"], bo["D0.02"]["q_LAW"])), max(abs(a - b) for a, b in zip(bo["D0.02"]["q15_meas"], bo["D0.02"]["q15_LAW"])))
    macro("GQeffDev", fix(upper(dq, 2), 2), "g2_size_scale.json D0.02: max |q_ric - q_LAW|, |q15_meas - q15_LAW| = %.4f (rounded up)" % dq)
    dqa = max(abs(a - b) for D in ("0.02", "0.05", "0.1") for (x, y) in (("q_meas_d1", "q_LAW_d1"), ("q15_meas", "q15_LAW")) for a, b in zip(bo["D" + D][x], bo["D" + D][y]))
    macro("GQeffDevAll", fix(upper(dqa, 2), 2), "g2_size_scale.json three Delta, two plate pairs: max |q_meas - q_LAW| = %.4f (rounded up; Delta = 0.1, 1 -> 1.5 lambda, E2)" % dqa)
    macro("GQeffNegMeas", fix(bo["D0.02"]["q15_meas"][1], 2), "g2_size_scale.json D0.02.q15_meas[E2] = %.4f" % bo["D0.02"]["q15_meas"][1])
    macro("GQeffNegLaw", fix(bo["D0.02"]["q15_LAW"][1], 2), "g2_size_scale.json D0.02.q15_LAW[E2] = %.4f" % bo["D0.02"]["q15_LAW"][1])
    cf = []
    for name in ("L1x1_d1", "L1.5x1.5_d1", "L2x2_d1", "L2x1_d1", "L1x2_d1"):
        y = JG("g2_sa_%s.json" % name)
        cf += [a / b for a, b in zip(y["CFplus"]["tau"], y["SA2"]["tau"])]
    macro("GKBplusDev", fix(upper(100 * max(abs(x - 1) for x in cf), 0), 0), "g2_sa_L*_d1.json CFplus.tau / SA2.tau (five plates, six excitations, Delta = 0.02): %s; max deviation (percent, rounded up)" % _ar(cf))

    # ------------------------------------------------------------------ Section 6.5: local flap (G3)
    g3 = JG("g3_comparison.json"); gm = JG("g3_model.json")
    test = [k for k in g3 if k != "ell0.5_D0.05"]
    assert len(test) == 5
    gy = JG("g8_local.json")                      # G8 extra: same prediction, edge coefficients from the fixed window (the rule of the paper); code check 0
    assert max(max(r["code_check_model"], r["code_check_plain"]) for r in gy.values()) < 1e-9
    vm = [x * a / b for k in test for x, a, b in zip(g3[k]["ratio_model"], gy[k]["tau_model_rule"], gy[k]["tau_model_W3"])]
    vp = [x * a / b for k in g3 for x, a, b in zip(g3[k]["ratio_paramfree"], gy[k]["tau_plain_rule"], gy[k]["tau_plain_W3"])]
    macro("GLocalModelDev", fix(upper(100 * max(abs(x - 1) for x in vm), 0), 0), "g3_comparison.json five test cases (calibration ell0.5_D0.05 excluded) ratio_model x g8_local.json (rule / fixed window): %s; max deviation (percent, rounded up)" % _ar(vm))
    macro("GLocalFreeDev", fix(upper(100 * max(abs(x - 1) for x in vp), 0), 0), "g3_comparison.json ratio_paramfree x g8_local.json (rule / fixed window), six cases: %s; max deviation (percent, rounded up)" % _ar(vp))
    macro("GLocalAJ", fix(gm["aJ"], 2), "g3_model.json aJ = %.4f" % gm["aJ"])
    macro("GLocalAQ", fix(abs(gm["aQ"]), 2), "g3_model.json aQ = %.4f (macro is the absolute value; sign in the text)" % gm["aQ"])

    # ------------------------------------------------------------------ Section 7: buffer strip (G5)
    case = [("$1\\lambda$", "0.02", "g5_L1x1_d1_D0.02.json"), ("", "0.05", "g5_L1x1_d1_D0.05.json"), ("", "0.1", "g5_L1x1_d1_D0.1.json"),
             ("$2\\lambda$", "0.02", "g5_L2x2_d1_D0.02.json"), ("", "0.05", "g5_L2x2_d1_D0.05.json")]
    body = ["% out/tab_buffer.tex -- GENERATED by tables/make_tables.py studies().  Source: data/studies/results/g5_L*_d1_D*.json ivb[N_b][m].eps_over_tau (max over the six excitations), .depth, .size.",
           "\\begin{\\TableEnv}[t]", "\\centering",
           "\\caption{Enriched basis: error divided by the floor $\\tau$ for the buffer depth $d$, largest value over the six excitations. The basis contains the $N_{b}$ modes of the plate, the functions of the flap and the functions of the strip of depth $d$ at the bend. The last two columns give the dimension of the basis for $d=0.041\\lambda$ and the number of unknowns of the full problem.}",
           "\\label{tab:buffer}", "\\small", "\\setlength{\\tabcolsep}{5pt}", "\\begin{tabular}{@{}llccccccc@{}}", "\\toprule",
           "$L$ & $\\Delta/\\lambda$ & $d=0$ & $0.024\\lambda$ & $0.041\\lambda$ & $0.066\\lambda$ & $0.104\\lambda$ & basis & unknowns \\\\", "\\midrule"]
    tb = {}
    for (Lt, Dt, name) in case:
        g = JG(name); iv = g["ivb"][str(g["N_b"])]
        h = {}
        for m in ("0", "3", "4", "5", "6"):
            h[m] = max(iv[m]["eps_over_tau"])
        assert abs(iv["3"]["depth"] - 0.02375) < 2e-4 and abs(iv["4"]["depth"] - 0.040625) < 2e-4 and abs(iv["5"]["depth"] - 0.0659375) < 2e-4 and abs(iv["6"]["depth"] - 0.10390625) < 2e-4
        tb[(Lt or tb_last, Dt)] = h
        tb_last = Lt or tb_last
        fm = lambda x: fix(x, 2) if x >= 0.1 else (fix(x, 3) if x >= 0.001 else "$<0.001$")
        if Lt == "$2\\lambda$":
            body.append("\\addlinespace")
        body.append("%s & $%s$ & %s & %d & %d \\\\  %% SOURCE: %s" % (Lt, Dt, " & ".join(fm(h[m]) for m in ("0", "3", "4", "5", "6")), iv["4"]["size"], g["RWG_B"], name))
    body += ["\\bottomrule", "\\end{tabular}", "\\end{\\TableEnv}"]
    writeout("tab_buffer.tex", body)
    every = list(tb.values())
    macro("GBufNoneMin", fix(min(h["0"] for h in every), 2), "g5_L*_d1_D*.json ivb[N_b]['0'] (without buffer) eps_over_tau, five cases: min")
    macro("GBufNoneMax", fix(max(h["0"] for h in every), 2), "same source: max")
    one = [h["4"] for k, h in tb.items() if k[0] == "$1\\lambda$"]; two = [h["4"] for k, h in tb.items() if k[0] == "$2\\lambda$"]
    macro("GBufFourOneMin", fix(lower(100 * min(one), 0), 0), "g5_L1x1_d1_D*.json ivb[N_b]['4'] (d = 0.041): %s (percent, rounded down)" % _ar(one))
    macro("GBufFourOneMax", fix(upper(100 * max(one), 0), 0), "same source (percent, rounded up)")
    macro("GBufFourTwoMin", fix(lower(100 * min(two), 0), 0), "g5_L2x2_d1_D*.json ivb[N_b]['4'] (d = 0.041): %s (percent, rounded down)" % _ar(two))
    macro("GBufFourTwoMax", fix(upper(100 * max(two), 0), 0), "same source (percent, rounded up)")
    macro("GBufFiveMax", fix(upper(100 * max(h["5"] for h in every), 0), 0), "g5_L*_d1_D*.json ivb[N_b]['5'] (d = 0.066): max %.4f (percent, rounded up)" % max(h["5"] for h in every))
    macro("GBufGainFourMin", fix(lower(min(1 / h["4"] for h in every), 0), 0), "1 / (eps/tau), d = 0.041: min gain %.1f (rounded down)" % min(1 / h["4"] for h in every))
    macro("GBufGainFourMax", fix(lower(max(1 / h["4"] for h in every), 0), 0), "same source: max gain %.1f (rounded down)" % max(1 / h["4"] for h in every))
    macro("GBufGainSix", fix(lower(min(1 / h["6"] for h in every), -2), 0), "1 / (eps/tau), d = 0.104: min gain %.0f (rounded down to hundreds)" % min(1 / h["6"] for h in every))
    macro("GBufDeltaRatio", fix(max(one) / min(one), 1), "g5_L1x1: change of eps/tau at d = 0.041 between Delta = 0.02 and 0.1: factor %.3f" % (max(one) / min(one)))
    r21 = [tb[("$2\\lambda$", D)]["4"] / tb[("$1\\lambda$", D)]["4"] for D in ("0.02", "0.05")]
    macro("GBufSizeRatio", fix(max(r21), 1), "g5: eps/tau at d = 0.041, (2 lambda) / (1 lambda), Delta = 0.02, 0.05: %s" % _ar(r21, 2))
    g = JG("g5_L1x1_d1_D0.05.json"); iv = g["ivb"][str(g["N_b"])]
    macro("GBufShallow", fix(max(max(iv["1"]["eps_over_tau"]), max(iv["2"]["eps_over_tau"])), 1), "g5_L1x1_d1_D0.05.json ivb[70]['1'], ['2'] (d = 0.005, 0.012): eps/tau max %.3f, %.3f" % (max(iv["1"]["eps_over_tau"]), max(iv["2"]["eps_over_tau"])))
    ar = {}
    for D in ("0.02", "0.05", "0.1"):
        g = JG("g5_L1x1_d1_D%s.json" % D); ar[D] = g
    _bo = []
    for D in ("0.02", "0.05"):
        g2 = JG("g5_L2x2_d1_D%s.json" % D); _iv = g2["ivb"][str(g2["N_b"])]["4"]; _bo.append(_iv["size"] / g2["RWG_B"] if "RWG_B" in g2 else None)
    if None in _bo: raise KeyError("g5_L2x2: no RWG_B field")
    _b1 = [ar[D]["ivb"][str(ar[D]["N_b"])]["4"]["size"] / ar[D]["RWG_B"] for D in ("0.02", "0.05", "0.1")]
    macro("GBufDimOneMin", fix(lower(min(_b1), 2), 2), "g5_L1x1_d1_D*.json ivb[N_b]['4'].size / RWG_B (same as table tab_buffer; Delta = 0.02, 0.05, 0.1): %s (rounded down)" % _ar(_b1, 3))
    macro("GBufDimOneMax", fix(upper(max(_b1), 2), 2), "same source (rounded up)")
    _ap = JG("g9_aprime_mesh.json")
    macro("GAprimeMesh", sci(max(v["diff_max"] for v in _ap.values()), 1, "upper"), "g9_aprime_mesh.json diff_max (||F_A'||^2/||F_A||^2, level 0 / level 1 - 1; 1 lambda, Delta = 0.05, 0.1; six excitations): max %.2e, rounded up" % max(v["diff_max"] for v in _ap.values()))
    macro("GGrazeArg", fix(2 * math.pi * (1 + math.cos(math.radians(150.0))), 2), "kw (1 + cos phi_0), w = 1 lambda, theta_i = 60 (phi_0 = 150 degrees): closed form; validity condition pi/2 (G6)")
    macro("GBufDimTwoMin", fix(lower(min(_bo), 2), 2), "g5_L2x2_d1_D*.json ivb[N_b]['4'].size / RWG_B: %s (rounded down)" % _ar(_bo, 3))
    macro("GBufDimTwoMax", fix(upper(max(_bo), 2), 2), "same source (rounded up)")
    LOG.append("strengthening: buffer table %s" % {k: {m: round(v, 4) for m, v in h.items()} for k, h in tb.items()})

    # --- same data as fig13_law3d: 1 lambda plate; computed (extrapolated from two levels) / consistent law (G7) ---
    kk = JG("g1_comparison_3d.json")["P1"]["0.1"]["tau_extrap"]
    yt10 = _law_fine("g7_law_L1x1.json", 0.1)[0]; y3 = JG("g7_law_L1x1.json")["d22"]["SA3_P2"]["0.1"]["tau"]
    ra = [a / b for a, b in zip(kk, yt10)]; rb = [a / b for a, b in zip(kk, y3)]
    macro("GLawSpreadTen", fix(upper(100 * (max(ra) - min(ra)), 0), 0), "g1_comparison_3d.json P1['0.1'].tau_extrap / law from the finest mesh (g7_law_L1x1.json LAW_P2): %s; spread (points, rounded up)" % _ar(ra))
    macro("GNoKSpreadTen", fix(upper(100 * (max(rb) - min(rb)), 0), 0), "same tau_extrap / g7_law_L1x1.json d22.SA3_P2 (without the K-matrix factors): %s; spread (points, rounded up)" % _ar(rb))
    k3p = JG("g1_comparison_3d.json")["P1"]; yt02 = _law_fine("g7_law_L1x1.json", 0.02)[0]
    eo = [math.log(a / b) / math.log(5.0) for a, b in zip(k3p["0.1"]["tau_extrap"], k3p["0.02"]["tau_extrap"])]; ey = [math.log(a / b) / math.log(5.0) for a, b in zip(yt10, yt02)]
    assert max(abs(a - b) for a, b in zip(eo, k3["slope_measured"])) < 1e-9
    macro("GSlopeEfourLaw", fix(ey[3], 2), "law from the finest mesh (g7_law_L1x1.json), two point slope 0.02 -> 0.1 lambda, E4 = %.4f (preregistered rule, level 1: %.4f)" % (ey[3], k3["slope_LAW"][3]))
    sd = max(abs(a - b) for a, b in zip(eo, ey))
    macro("GSlopeDevMax", fix(upper(sd, 2), 2), "|slope_measured - slope (consistent law)| max %.4f (rounded up)" % sd)
    g45 = JG("g7_law_L1x1_g45.json"); y45 = JG("g1_prereg_3d_L1x1_d1.json")["table"]
    assert max(g45["d1"]["code_check"].values()) < 1e-9
    f45 = []
    for D in (0.02, 0.035, 0.05, 0.07, 0.1):
        yt = _law_fine("g7_law_L1x1_g45.json", D)[0]
        f45 += [o * a / b for o, a, b in zip(k3["other"]["P1_45"]["%g" % D]["ratio_LAW"], y45["g45_D%g" % D]["LAW"]["tau"], yt)]
    macro("GFortyfiveMin", fix(min(f45), 3), "g1_comparison_3d.json other.P1_45[Delta <= 0.1] (level 1 x mesh factor) / law from the finest mesh (g7_law_L1x1_g45.json): min %.4f" % min(f45))
    macro("GFortyfiveMax", fix(max(f45), 3), "same source: max %.4f" % max(f45))

    # --- usage rule in three dimensions: flap length at which the largest floor over the six excitations reaches 0.1 (1 lambda plate) ---
    _kp = JG("g1_comparison_3d.json")["P1"]; _yt = JG("g1_prereg_3d_L1x1_d1.json")["table"]
    _DD = [D for D in ("0.05", "0.07", "0.1") if ("g90_D%s" % D) in _yt and D in _kp]
    _mo = [max(_kp[D]["tau_extrap"]) for D in _DD]; _sa = [max(_law_fine("g7_law_L1x1.json", float(D))[0]) for D in _DD]
    def _cut(ys):
        xs = [float(D) for D in _DD]
        for i in range(len(xs) - 1):
            if ys[i] <= 0.1 <= ys[i + 1]:
                t = (math.log(0.1) - math.log(ys[i])) / (math.log(ys[i + 1]) - math.log(ys[i]))
                return math.exp(math.log(xs[i]) + t * (math.log(xs[i + 1]) - math.log(xs[i])))
        raise ValueError("no crossing")
    _xm, _xy = _cut(_mo), _cut(_sa)
    macro("GRuleThreeMoM", fix(_xm, 3), "g1_comparison_3d.json P1[D].tau_extrap: max over the six excitations = 0.1, crossing (log-log interpolation; D = %s; maxima %s) = %.4f" % (", ".join(_DD), _ar(_mo), _xm))
    macro("GRuleThreeLaw", fix(_xy, 3), "law from the finest mesh (g7_law_L1x1.json LAW_P2; G7): same crossing (maxima %s) = %.4f" % (_ar(_sa), _xy))
    macro("GRuleThreeDev", fix(upper(100 * abs(_xy / _xm - 1), 0), 0), "law limit / computed limit - 1 = %.4f, percent, rounded up" % (_xy / _xm - 1))



# ---- Polygon test (sec_polygon.tex; 8.12.2026).  Source: data/polygon/results/ ----
def _polygon():
    B2 = os.path.join(PILOT, "polygon", "results")      # data/polygon/results
    summ = json.load(open(os.path.join(B2, "summary_table.json")))
    length = ["full_s0.75", "full_s1", "full_s1.5"]
    macro("PolyExtent", "2.03", "prior work, Fig. 3 (corners read from the vector drawing, src/polygon_geometry.py): largest extent of A, lambda")
    macro("PolyEdge", "1.25", "same source: flap edge E4 = 1.2472 lambda")
    di = json.load(open(os.path.join(B2, "inplane_summary.json")))
    _t = max(v["tau_max"] for v in di.values())
    assert _t <= 2.0e-16, _t
    macro("PolyInplane", "2\\times10^{-16}", "inplane_summary.json: largest tau_max = %.2e (in plane, six excitations)" % _t)
    for name, D in (("Two", "D0.02"), ("Five", "D0.05"), ("Ten", "D0.1")):
        e = [100 * summ[b][D]["max"] for b in length]
        macro("PolyDev" + name, "%.1f" % max(e), "summary_table.json full_s{0.75,1,1.5} %s max: max|R-1| = %s (percent)" % (D, " / ".join("%.2f" % x for x in e)))
    for name, D in (("Two", "D0.02"), ("Five", "D0.05"), ("Ten", "D0.1")):
        e = [100 * summ[b][D]["max_port"] for b in length]
        macro("PolyPort" + name, "%.1f" % max(e), "summary_table.json %s max_port, three sizes: %s (percent)" % (D, " / ".join("%.2f" % x for x in e)))
    macro("PolyDecOK", "781", "decision_summary.json: correct decisions")
    macro("PolyDecAll", "792", "same source: total number of decisions (two tolerances)")
    macro("PolyPartial", "9.1", "polygon study, partial flap, Delta <= 0.05 lambda, plane wave: largest deviation (percent)")
    macro("PolyBasis", "4.2\\times10^{-9}", "b1_summary_d1.json and level 22: max|eps_full/tau - 1| in the three additional bases (two meshes)")
    macro("PolyLawCostMin", "140", "cost_law_d1.json: law / full solution = 1/140 ... 1/360")
    macro("PolyLawCostMax", "360", "same")
    macro("PolyDecNear", "11", "decision_summary.json g0: over the 11 mismatching decisions, largest |actual floor / tolerance - 1| = 0.106 (percent, rounded up)")
    macro("PolyNoRatio", "2.5", "cost_law_d1.json: if the denominator ratio is dropped, the prediction rises by at most 0.0246 (percent, rounded up)")

_polygon()



# =====================================================================================================================
def numbers_writeout():
    s = ["% out/numbers.tex -- GENERATED by tables/make_tables.py.  Do not edit by hand.",
         "% The source of each macro (json file, key) is in the comment at the end of its line.  Source root: data/"]
    names = set()
    for name, value, source in MACROS:
        assert name not in names, name
        names.add(name)
        s.append("\\newcommand{\\%s}{%s}%% SOURCE: %s" % (name, value, source))
    writeout("numbers.tex", s)


if __name__ == "__main__":
    theory2d()
    for name in ("two_dim", "three_dim", "three_dim_extra", "cost", "studies"):
        if name in globals():
            globals()[name]()
    numbers_writeout()
    open(os.path.join(TEX, "make_tables_log.txt"), "w").write("\n".join(LOG) + "\n")
    print("\n".join(LOG))
    print("macro count:", len(MACROS))
