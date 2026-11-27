# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Post-hoc baseline-sensitivity check for the AT2023adr third-flare test.

NOT pre-registered. Written on 2026-11-27, after the pre-registered test
(job.py / ztffp.py, results/ztf-v0.1.0/) returned F3_ABSENT_FAINT_END and after
a by-hand look at the same epochs showed that the source was still fading
slowly through 2025. The pre-registered fit measures a third flare against a
FLAT baseline taken from the months before the window (B1). If the light was
still declining, a flat B1 baseline is too high inside the window and pushes
the fitted amplitude down, which would make the limit too tight. This script
asks how much the verdict depends on that choice.

Baseline models (one ZTF key at a time; g band; same flare template as the
pre-registered test: Gaussian rise 16.6 d, exponential decay 40.5 d):
  M0  flat, B1 level (60560-60740)                     -> reproduces the frozen fit
  M1  flat, AFTER level (60950-61130)                  -> most permissive
  M2  straight line through the B1 and AFTER levels    -> two-anchor interpolation
  M3  joint fit: c0 + c1 (t - 60800) + A T(t; t0) over B1 + FIT + AFTER epochs
  M4  joint fit: quadratic baseline + A T(t; t0) over the same epochs
For each model and each allowed peak time t0 (60760-60850, step 1 d) it reports
A, sigma_A and A + 3 sigma_A against the predicted faint-end (4.61 uJy) and
nominal (6.07 uJy) peak fluxes of Zhong (2025).

Usage: python trend.py --epochs results/ztf-v0.1.0/epochs.csv --out-dir out
Standard library only.
"""
import argparse
import csv
import json
import math
import os
import time
import urllib.request

TAU_RISE, TAU_DECAY = 16.6, 40.5
B1 = (60560.0, 60740.0)
FIT = (60740.0, 60950.0)
AFTER = (60950.0, 61130.0)
T0_RANGE = (60760.0, 60850.0)
ZHONG_T3 = 60787.7
ZHONG_LO, ZHONG_HI = 60784.7, 60791.7     # Zhong's +4/-3 d
A_G = 0.042
F_NOMINAL = 10.0 ** (-0.4 * (21.9 + A_G - 23.9))
F_FAINT = 10.0 ** (-0.4 * (22.2 + A_G - 23.9))
T_REF = 60800.0
EPOCHS_URL = ("https://raw.githubusercontent.com/munimtechnologies/at2023adr-third-flare/"
              "main/results/ztf-v0.1.0/epochs.csv")


def template(t, t0, tau_r=TAU_RISE, tau_d=TAU_DECAY):
    dt = t - t0
    if dt < 0:
        return math.exp(-dt * dt / (2.0 * tau_r * tau_r))
    return math.exp(-dt / tau_d)


def in_win(t, win):
    return win[0] <= t < win[1]


def wmean(pts):
    """pts: list of (t, f, e). -> (mean, err (scaled), t_mean, n, scale)."""
    sw = swf = swt = 0.0
    for t, f, e in pts:
        w = 1.0 / (e * e)
        sw += w
        swf += w * f
        swt += w * t
    if sw == 0:
        return float("nan"), float("nan"), float("nan"), 0, 1.0
    m = swf / sw
    chi2 = sum(((f - m) / e) ** 2 for _, f, e in pts)
    n = len(pts)
    scale = max(1.0, math.sqrt(chi2 / (n - 1))) if n > 1 else 1.0
    return m, scale / math.sqrt(sw), swt / sw, n, scale


def solve(M, v):
    """Gaussian elimination with partial pivoting. Returns x with M x = v."""
    n = len(v)
    A = [list(M[i]) + [v[i]] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(A[r][c]))
        if abs(A[p][c]) < 1e-300:
            raise ValueError("singular matrix")
        A[c], A[p] = A[p], A[c]
        for r in range(n):
            if r != c:
                k = A[r][c] / A[c][c]
                for j in range(c, n + 1):
                    A[r][j] -= k * A[c][j]
    return [A[i][n] / A[i][i] for i in range(n)]


def inverse(M):
    n = len(M)
    cols = [solve(M, [1.0 if i == j else 0.0 for i in range(n)]) for j in range(n)]
    return [[cols[j][i] for j in range(n)] for i in range(n)]


def fixed_baseline_fit(window_pts, base_fn, base_var_fn, t0, err_scale=1.0):
    """Amplitude of the template against a given baseline function b(t).

    base_var_fn(t) returns a list of (coef, sigma) pairs, one per anchor level:
    the baseline at t moves by coef * sigma when that anchor moves by its 1-sigma
    error. Each anchor's error is propagated into sigma_A. Window errors are
    multiplied by err_scale (the pre-registered fit scales by the B1 key scale)."""
    swtt = swtr = 0.0
    swt_t = []
    for t, f, e in window_pts:
        T = template(t, t0)
        e = e * err_scale
        w = 1.0 / (e * e)
        swtt += w * T * T
        swtr += w * T * (f - base_fn(t))
        swt_t.append((w * T, t))
    if swtt <= 0:
        return float("nan"), float("nan")
    A = swtr / swtt
    var = 1.0 / swtt
    # baseline uncertainty: each anchor shifts the baseline by coef(t) * sigma
    n_anchor = len(base_var_fn(window_pts[0][0]))
    for k in range(n_anchor):
        s = 0.0
        sig = 0.0
        for wT, t in swt_t:
            coef, sig = base_var_fn(t)[k]
            s += wT * coef
        var += (s / swtt * sig) ** 2
    return A, math.sqrt(var)


def joint_fit(pts, t0, degree):
    """Weighted LS of f = sum_k c_k (t-T_REF)^k (k<=degree) + A T(t; t0).
    Errors are scaled by sqrt(chi2/dof) when that exceeds 1. -> (A, sigma_A, chi2_red)."""
    npar = degree + 2
    M = [[0.0] * npar for _ in range(npar)]
    v = [0.0] * npar
    rows = []
    for t, f, e in pts:
        x = (t - T_REF) / 100.0
        basis = [x ** k for k in range(degree + 1)] + [template(t, t0)]
        w = 1.0 / (e * e)
        rows.append((basis, f, w))
        for i in range(npar):
            v[i] += w * basis[i] * f
            for j in range(npar):
                M[i][j] += w * basis[i] * basis[j]
    c = solve(M, v)
    chi2 = sum(w * (f - sum(ci * bi for ci, bi in zip(c, b))) ** 2 for b, f, w in rows)
    dof = max(1, len(rows) - npar)
    scale2 = max(1.0, chi2 / dof)
    cov = inverse(M)
    return c[-1], math.sqrt(cov[-1][-1] * scale2), chi2 / dof


def load_epochs(path):
    out = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            out.append({"mjd": float(r["mjd"]), "filter": r["filter"], "key": r["key"],
                        "flux": float(r["flux_ujy"]), "err": float(r["err_ujy"])})
    return out


def analyse_key(epochs, key):
    pts = sorted((e["mjd"], e["flux"], e["err"]) for e in epochs if e["key"] == key and e["err"] > 0)
    b1 = [p for p in pts if in_win(p[0], B1)]
    fit = [p for p in pts if in_win(p[0], FIT)]
    aft = [p for p in pts if in_win(p[0], AFTER)]
    m1, s1, tb1, n1, sc1 = wmean(b1)
    m2, s2, ta, n2, _ = wmean(aft)
    info = {"key": key, "n_B1": n1, "n_FIT": len(fit), "n_AFTER": n2,
            "B1_level": m1, "B1_err": s1, "B1_t": tb1, "B1_err_scale": sc1,
            "AFTER_level": m2, "AFTER_err": s2, "AFTER_t": ta}
    if n1 < 5 or n2 < 5 or len(fit) < 8:
        info["usable"] = False
        return info, []
    info["usable"] = True
    slope = (m2 - m1) / (ta - tb1)
    info["linear_slope_ujy_per_100d"] = slope * 100.0
    models = {
        "M0_flat_B1": (lambda t: m1, lambda t: [(1.0, s1)]),
        "M1_flat_AFTER": (lambda t: m2, lambda t: [(1.0, s2)]),
        "M2_linear_B1_AFTER": (lambda t: m1 + slope * (t - tb1),
                               lambda t: [(1.0 - (t - tb1) / (ta - tb1), s1),
                                          ((t - tb1) / (ta - tb1), s2)]),
    }
    joint_pts = b1 + fit + aft
    rows = []
    t0 = T0_RANGE[0]
    while t0 <= T0_RANGE[1] + 1e-9:
        for name, (bf, bv) in models.items():
            A, sA = fixed_baseline_fit(fit, bf, bv, t0, err_scale=sc1)
            rows.append({"key": key, "model": name, "t0": t0, "A": A, "sA": sA, "upper3": A + 3 * sA})
        for deg, name in ((1, "M3_joint_linear"), (2, "M4_joint_quadratic")):
            A, sA, cr = joint_fit(joint_pts, t0, deg)
            rows.append({"key": key, "model": name, "t0": t0, "A": A, "sA": sA,
                         "upper3": A + 3 * sA, "chi2_red": cr})
        t0 += 1.0
    return info, rows


def summarise(rows):
    out = {}
    for name in sorted({r["model"] for r in rows}):
        rs = [r for r in rows if r["model"] == name]
        z = [r for r in rs if ZHONG_LO <= r["t0"] <= ZHONG_HI]
        at = min(rs, key=lambda r: abs(r["t0"] - ZHONG_T3))
        mx = max(rs, key=lambda r: r["upper3"])
        best = max(rs, key=lambda r: r["A"] / r["sA"])
        zmax = max(r["upper3"] for r in z)
        out[name] = {
            "at_zhong_t0": {"t0": at["t0"], "A": at["A"], "sA": at["sA"], "upper3": at["upper3"]},
            "max_upper3_zhong_window": zmax,
            "max_upper3_all_t0": mx["upper3"], "t0_of_max_upper3": mx["t0"],
            "best_S": best["A"] / best["sA"], "t0_best_S": best["t0"],
            "faint_end_excluded_all_t0": mx["upper3"] < F_FAINT,
            "faint_end_excluded_zhong_window": zmax < F_FAINT,
            "nominal_excluded_all_t0": mx["upper3"] < F_NOMINAL,
        }
    return out


def get_epochs(path):
    if path and os.path.exists(path):
        return path
    dst = "/tmp/epochs.csv"
    last = None
    for _ in range(20):
        try:
            with urllib.request.urlopen(EPOCHS_URL, timeout=60) as r:
                data = r.read()
            if data.startswith(b"mjd,"):
                with open(dst, "wb") as fh:
                    fh.write(data)
                return dst
            last = "unexpected content"
        except Exception as e:  # noqa: BLE001
            last = repr(e)
        time.sleep(60)
    raise SystemExit(f"could not get epochs.csv: {last}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--epochs", default="")
    ap.add_argument("--out-dir", default="out")
    ap.add_argument("--filter", default="zg")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    epochs = [e for e in load_epochs(get_epochs(a.epochs)) if e["filter"] == a.filter]
    keys = sorted({e["key"] for e in epochs})
    infos, rows = [], []
    for k in keys:
        info, r = analyse_key(epochs, k)
        infos.append(info)
        rows += r
    res = {"post_hoc": True, "filter": a.filter, "F_faint": F_FAINT, "F_nominal": F_NOMINAL,
           "keys": infos, "models": {}}
    for k in keys:
        kr = [r for r in rows if r["key"] == k]
        if kr:
            res["models"][k] = summarise(kr)
    with open(os.path.join(a.out_dir, "trend_scan.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["key", "model", "t0", "A_ujy", "sigma_A", "A_plus_3sigma"])
        for r in rows:
            w.writerow([r["key"], r["model"], r["t0"], f"{r['A']:.4f}", f"{r['sA']:.4f}", f"{r['upper3']:.4f}"])
    with open(os.path.join(a.out_dir, "trend_results.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    lines = ["# AT2023adr: post-hoc baseline sensitivity (NOT pre-registered)", ""]
    for info in infos:
        lines.append(f"- key {info['key']}: usable {info['usable']}, n_B1 {info['n_B1']}, "
                     f"n_FIT {info['n_FIT']}, n_AFTER {info['n_AFTER']}, "
                     f"B1 {info['B1_level']:.2f}+-{info['B1_err']:.2f}, AFTER {info['AFTER_level']:.2f}+-{info['AFTER_err']:.2f}")
    lines.append("")
    lines.append(f"faint end {F_FAINT:.2f} uJy, nominal {F_NOMINAL:.2f} uJy")
    lines.append("")
    lines.append("| key | model | A at 60788 | sigma | A+3s at 60788 | max A+3s, Zhong +4/-3 d | max A+3s, all t0 | faint end excluded (all t0) |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for k, ms in res["models"].items():
        for name, s in ms.items():
            z = s["at_zhong_t0"]
            lines.append(f"| {k} | {name} | {z['A']:.2f} | {z['sA']:.2f} | {z['upper3']:.2f} | "
                         f"{s['max_upper3_zhong_window']:.2f} | {s['max_upper3_all_t0']:.2f} | {s['faint_end_excluded_all_t0']} |")
    with open(os.path.join(a.out_dir, "trend_summary.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
