# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""Pure-Python grading core for the AT2023adr third-flare test.

Everything that decides the outcome lives here and uses only the standard
library, so the frozen rules can be unit-tested anywhere. job.py does the
network and FITS work and hands this module a list of epoch dicts:

    {"mjd": float, "filter": "zg"|"zr", "key": "field_ccd_qid_filter",
     "flux": microJansky (difference flux at the target), "err": microJansky}

All numbers below were fixed on 2026-11-27 before any ZTF photometry of
AT2023adr after 2024 was looked at (see PREREGISTRATION.md).
"""
import math

# ---- frozen constants -------------------------------------------------------
RA, DEC = 219.082696, 32.387900          # AT2023adr (TNS), SDSS J143619.83+322316.5
Z = 0.131
A_G, A_R = 0.042, 0.029                  # Galactic extinction used by Zhong (2025)

PEAK1, PEAK2 = 59974.0, 60388.0          # flare peaks, Quintin et al. (2025): 2023-01-30, 2024-03-19
ZHONG_T3 = 60787.7                       # Zhong (2025) predicted third peak, +4/-3 d
PERIODIC_T3 = PEAK2 + (PEAK2 - PEAK1)    # 60802.0, equal spacing

B0 = (58900.0, 59880.0)                  # pre-flare baseline
B1 = (60560.0, 60740.0)                  # post-flare-2, pre-window baseline (the test baseline)
FIT = (60740.0, 60950.0)                 # epochs used in the third-flare template fit
T0_RANGE = (60760.0, 60850.0)            # allowed third-flare peak times
BINS = (60760.0, 60865.0, 15.0)          # 15-day bins for the robustness check

TAU_RISE, TAU_DECAY = 16.6, 40.5         # flare-2 rise/decay, Quintin et al. (2025)

ZHONG_G = 21.9                           # predicted peak, ZTF g, +-0.3 (dereddened)
ZHONG_G_ERR = 0.3

QUALITY_INFOBITS_MAX = 33554432          # ZTF forced-photometry guidance
QUALITY_MAGLIM_MIN = 19.5
QUALITY_SEEING_MAX = 4.0


def mag_to_ujy(m):
    return 10.0 ** (-0.4 * (m - 23.9))


def ujy_to_mag(f):
    if f <= 0:
        return float("nan")
    return 23.9 - 2.5 * math.log10(f)


# observed-frame predicted peak fluxes (extinction put back on)
F_NOMINAL = mag_to_ujy(ZHONG_G + A_G)                   # ~6.07 uJy
F_FAINT = mag_to_ujy(ZHONG_G + ZHONG_G_ERR + A_G)        # ~4.61 uJy
F_BRIGHT = mag_to_ujy(ZHONG_G - ZHONG_G_ERR + A_G)       # ~8.00 uJy


def template(t, t0, tau_r=TAU_RISE, tau_d=TAU_DECAY):
    """Unit-peak flare: Gaussian rise, exponential decay."""
    dt = t - t0
    if dt < 0:
        return math.exp(-dt * dt / (2.0 * tau_r * tau_r))
    return math.exp(-dt / tau_d)


def wmean(values, errs):
    """Inverse-variance weighted mean -> (mean, err, chi2, n)."""
    sw = swx = 0.0
    n = 0
    for v, e in zip(values, errs):
        if e is None or not (e > 0) or v is None or math.isnan(v):
            continue
        w = 1.0 / (e * e)
        sw += w
        swx += w * v
        n += 1
    if n == 0:
        return float("nan"), float("nan"), float("nan"), 0
    m = swx / sw
    chi2 = 0.0
    for v, e in zip(values, errs):
        if e is None or not (e > 0) or v is None or math.isnan(v):
            continue
        chi2 += ((v - m) / e) ** 2
    return m, 1.0 / math.sqrt(sw), chi2, n


def in_win(mjd, win):
    return win[0] <= mjd < win[1]


def baselines(epochs, win, min_n=5):
    """Per-key baseline: {key: (mean, err_of_mean, error_scale, n)}.

    error_scale = max(1, sqrt(chi2/(n-1))) inflates that key's errors when
    its baseline scatter exceeds the formal errors; the mean's error is
    inflated by the same factor."""
    groups = {}
    for e in epochs:
        if in_win(e["mjd"], win):
            groups.setdefault(e["key"], []).append(e)
    out = {}
    for k, es in groups.items():
        if len(es) < min_n:
            continue
        m, me, chi2, n = wmean([x["flux"] for x in es], [x["err"] for x in es])
        scale = max(1.0, math.sqrt(chi2 / (n - 1))) if n > 1 else 1.0
        out[k] = (m, me * scale, scale, n)
    return out


def subtract(epochs, base, filt, win=None):
    """Epochs of one filter with the per-key baseline removed and errors scaled.
    Returns list of dicts {mjd, flux, err, key, berr}. Keys without a baseline
    are dropped."""
    out = []
    for e in epochs:
        if e["filter"] != filt or e["key"] not in base:
            continue
        if win is not None and not in_win(e["mjd"], win):
            continue
        m, me, scale, _ = base[e["key"]]
        out.append({"mjd": e["mjd"], "flux": e["flux"] - m, "err": e["err"] * scale,
                    "key": e["key"], "berr": me})
    return out


def template_fit(points, t0, tau_r=TAU_RISE, tau_d=TAU_DECAY):
    """Weighted least-squares amplitude of the unit template at fixed t0.

    Returns (A, sigma_A, n_used). sigma_A includes each key's baseline
    uncertainty, which shifts all of that key's points together."""
    swtt = 0.0
    swtf = 0.0
    per_key = {}
    n = 0
    for p in points:
        T = template(p["mjd"], t0, tau_r, tau_d)
        w = 1.0 / (p["err"] ** 2)
        swtt += w * T * T
        swtf += w * T * p["flux"]
        k = p["key"]
        acc = per_key.setdefault(k, [0.0, p["berr"]])
        acc[0] += w * T
        n += 1
    if swtt <= 0:
        return float("nan"), float("nan"), 0
    A = swtf / swtt
    var = 1.0 / swtt
    for k, (swt, berr) in per_key.items():
        c = swt / swtt
        var += (c * berr) ** 2
    return A, math.sqrt(var), n


def scan(points, t0_lo, t0_hi, step=1.0, tau_r=TAU_RISE, tau_d=TAU_DECAY):
    rows = []
    t0 = t0_lo
    while t0 <= t0_hi + 1e-9:
        A, sA, n = template_fit(points, t0, tau_r, tau_d)
        S = A / sA if sA and sA > 0 else float("nan")
        rows.append({"t0": round(t0, 3), "A": A, "sA": sA, "S": S, "n": n,
                     "upper3": A + 3.0 * sA})
        t0 += step
    return rows


def bins(points, lo, hi, width):
    out = []
    a = lo
    while a < hi - 1e-9:
        b = a + width
        sel = [p for p in points if a <= p["mjd"] < b]
        m, me, chi2, n = wmean([p["flux"] for p in sel], [p["err"] for p in sel])
        z = m / me if n else float("nan")
        out.append({"lo": a, "hi": b, "n": n, "mean": m, "err": me, "z": z})
        a = b
    return out


def control_fit(epochs, base, filt, peak, half=15.0):
    """Recover a known flare: best template S with t0 within +-half of peak."""
    pts = subtract(epochs, base, filt, (peak - 60.0, peak + 150.0))
    rows = scan(pts, peak - half, peak + half)
    rows = [r for r in rows if r["n"] > 0 and not math.isnan(r["S"])]
    if not rows:
        return {"n": 0, "S": float("nan"), "A": float("nan"), "t0": float("nan"), "peak_mag": float("nan")}
    best = max(rows, key=lambda r: r["S"])
    return {"n": best["n"], "S": best["S"], "A": best["A"], "sA": best["sA"], "t0": best["t0"],
            "peak_mag": ujy_to_mag(best["A"])}


def grade(epochs, filt="zg"):
    """Apply the frozen rules. Returns a dict with 'outcome' and the evidence."""
    res = {"filter": filt}
    base0 = baselines(epochs, B0)
    base1 = baselines(epochs, B1)
    res["n_keys_B0"] = len(base0)
    res["n_keys_B1"] = len(base1)
    c1 = control_fit(epochs, base0, filt, PEAK1)
    c2 = control_fit(epochs, base0, filt, PEAK2)
    res["control_flare1"] = c1
    res["control_flare2"] = c2

    pts = subtract(epochs, base1, filt, FIT)
    n_window = len([p for p in pts if in_win(p["mjd"], (T0_RANGE[0], BINS[1]))])
    n_b1 = sum(v[3] for k, v in base1.items() if k.endswith(filt))
    res["n_epochs_window"] = n_window
    res["n_epochs_B1"] = n_b1

    rows = scan(pts, T0_RANGE[0], T0_RANGE[1])
    rows = [r for r in rows if r["n"] > 0 and not math.isnan(r["S"])]
    res["scan"] = rows
    bns = bins(pts, *BINS)
    res["bins"] = bns

    controls_ok = (c1["n"] > 0 and c1["S"] >= 10.0 and c2["n"] > 0 and c2["S"] >= 10.0)
    res["controls_ok"] = controls_ok
    if not controls_ok or n_window < 8 or n_b1 < 8 or not rows:
        res["outcome"] = "UNGRADABLE"
        return res

    best = max(rows, key=lambda r: r["S"])
    res["best"] = best
    res["max_upper3"] = max(r["upper3"] for r in rows)
    res["F_nominal"] = F_NOMINAL
    res["F_faint"] = F_FAINT
    res["F_bright"] = F_BRIGHT
    n_bins_z2 = len([b for b in bns if b["n"] and b["z"] >= 2.0])
    res["n_bins_z2"] = n_bins_z2

    if best["S"] >= 5.0 and n_bins_z2 >= 2:
        ext = A_G if filt == "zg" else A_R
        m = ujy_to_mag(best["A"]) - ext
        res["peak_mag_dereddened"] = m
        if m < ZHONG_G - 2 * ZHONG_G_ERR:
            sub = "BRIGHTER_THAN_PREDICTED"
        elif m > ZHONG_G + 2 * ZHONG_G_ERR:
            sub = "FAINTER_THAN_PREDICTED"
        else:
            sub = "AS_PREDICTED"
        res["outcome"] = "F3_SEEN"
        res["sub"] = sub
        res["t0_minus_zhong"] = best["t0"] - ZHONG_T3
        res["t0_minus_periodic"] = best["t0"] - PERIODIC_T3
    elif all(r["upper3"] < F_FAINT for r in rows):
        res["outcome"] = "F3_ABSENT_FAINT_END"
    elif all(r["upper3"] < F_NOMINAL for r in rows):
        res["outcome"] = "F3_ABSENT_NOMINAL"
    else:
        res["outcome"] = "F3_INCONCLUSIVE"
        res["hint"] = best["S"] >= 3.0
    return res


def season_level(epochs, filt, win, base):
    """Mean baseline-subtracted flux in a window (vs. B0), for the 'plateau' check."""
    pts = subtract(epochs, base, filt, win)
    m, me, chi2, n = wmean([p["flux"] for p in pts], [p["err"] for p in pts])
    return {"lo": win[0], "hi": win[1], "n": n, "mean": m, "err": me}
