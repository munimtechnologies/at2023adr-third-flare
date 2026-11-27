# SPDX-License-Identifier: Apache-2.0
# Copyright 2026 Munim, Inc. (MV2). Made with AI agents working in MV2's name.
"""AT2023adr third-flare test: forced PSF photometry on public ZTF difference images.

1. Ask IRSA (IBE) for every public ZTF science exposure covering AT2023adr since MJD 58900.
2. Download a 50-arcsecond cutout of each difference image and its PSF.
3. Fit the PSF at the fixed TNS position -> difference flux in microJansky.
4. Grade with ztffp.grade (rules frozen in PREREGISTRATION.md).

python job.py --data-dir /data --out-dir /out
"""
import argparse
import csv
import io
import json
import math
import os
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

import ztffp as Z

IBE_SEARCH = "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci"
IBE_DATA = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci"
UA = {"User-Agent": "mv2-research-job/1.0 (public-data science job)"}
MJD_MIN = 58900.0
CUTOUT_ARCSEC = 50


def get(url, tries=4, timeout=90):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            last = e
            code = getattr(e, "code", None)
            if code in (403, 404):
                break
            time.sleep(2.0 * (i + 1))
    raise last


def query_exposures():
    jd_min = MJD_MIN + 2400000.5
    cols = "obsjd,filefracday,field,ccdid,qid,filtercode,imgtypecode,infobits,maglimit,seeing"
    url = (f"{IBE_SEARCH}?POS={Z.RA},{Z.DEC}&WHERE=obsjd%3E{jd_min}"
           f"&COLUMNS={cols}&ct=csv")
    text = get(url, timeout=300).decode("utf-8", "replace")
    rows = list(csv.DictReader(io.StringIO(text)))
    return rows, url


def base_url(row):
    ffd = row["filefracday"].strip()
    y, md, frac = ffd[:4], ffd[4:8], ffd[8:]
    field = int(row["field"])
    ccd = int(row["ccdid"])
    q = int(row["qid"])
    f = row["filtercode"].strip()
    it = row["imgtypecode"].strip()
    stem = f"ztf_{ffd}_{field:06d}_{f}_c{ccd:02d}_{it}_q{q}"
    return f"{IBE_DATA}/{y}/{md}/{frac}/{stem}", stem


def fetch(row, cache):
    burl, stem = base_url(row)
    dpath = os.path.join(cache, stem + "_diff_cut.fits")
    ppath = os.path.join(cache, stem + "_psf.fits")
    status = {"stem": stem}
    try:
        if not os.path.exists(dpath):
            b = get(f"{burl}_scimrefdiffimg.fits.fz?center={Z.RA},{Z.DEC}&size={CUTOUT_ARCSEC}arcsec&gzip=false")
            with open(dpath, "wb") as fh:
                fh.write(b)
        if not os.path.exists(ppath):
            b = get(f"{burl}_diffimgpsf.fits")
            with open(ppath, "wb") as fh:
                fh.write(b)
        status["ok"] = True
    except Exception as e:  # noqa: BLE001
        status["ok"] = False
        status["error"] = f"{type(e).__name__}: {getattr(e, 'code', '')} {e}"[:200]
    return status, dpath, ppath


def psf_photometry(dpath, ppath):
    """Returns (flux_uJy, err_uJy, info) or raises."""
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    from scipy.ndimage import shift as ndshift

    with fits.open(dpath) as hl:
        hdu = next(h for h in hl if h.data is not None and getattr(h.data, "ndim", 0) == 2)
        D = np.array(hdu.data, dtype=float)
        hdr = hdu.header
    with fits.open(ppath) as hl:
        P = np.array(next(h for h in hl if h.data is not None).data, dtype=float)
    magzp = float(hdr["MAGZP"])
    w = WCS(hdr)
    x, y = w.all_world2pix([[Z.RA, Z.DEC]], 0)[0]
    ix, iy = int(round(x)), int(round(y))
    ph, pw = P.shape
    hy, hx = ph // 2, pw // 2
    if iy - hy < 0 or ix - hx < 0 or iy + hy + 1 > D.shape[0] or ix + hx + 1 > D.shape[1]:
        raise ValueError("target too close to cutout edge")
    P = P / P.sum()
    Ps = ndshift(P, (y - iy, x - ix), order=3, mode="constant", cval=0.0)
    Ps = np.clip(Ps, 0, None)
    Ps = Ps / Ps.sum()
    stamp = D[iy - hy: iy + hy + 1, ix - hx: ix + hx + 1]

    yy, xx = np.indices(D.shape)
    r = np.hypot(xx - x, yy - y)
    bkg_pix = D[(r >= 10) & np.isfinite(D)]
    if bkg_pix.size < 100:
        raise ValueError("too few background pixels")
    bkg = float(np.median(bkg_pix))
    sig = float(1.4826 * np.median(np.abs(bkg_pix - bkg)))
    good = np.isfinite(stamp)
    if Ps[~good].sum() > 0.10:
        raise ValueError("masked pixels under PSF")
    S = stamp - bkg
    num = float((Ps[good] * S[good]).sum())
    den = float((Ps[good] ** 2).sum())
    fdn = num / den
    edn = sig / math.sqrt(den)
    conv = 10.0 ** (-0.4 * (magzp - 23.9))
    return fdn * conv, edn * conv, {"magzp": magzp, "x": float(x), "y": float(y), "bkg": bkg, "sig": sig}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default="/data")
    ap.add_argument("--out-dir", default="/out")
    ap.add_argument("--workers", type=int, default=4)
    a = ap.parse_args()
    cache = os.path.join(a.data_dir, "ztf-at2023adr")
    os.makedirs(cache, exist_ok=True)
    os.makedirs(a.out_dir, exist_ok=True)

    rows, qurl = query_exposures()
    print(f"IBE rows: {len(rows)}", flush=True)
    sel = []
    rej = {"filter": 0, "infobits": 0, "maglimit": 0, "seeing": 0}
    for r in rows:
        f = r["filtercode"].strip()
        if f not in ("zg", "zr"):
            rej["filter"] += 1
            continue
        if int(float(r["infobits"])) >= Z.QUALITY_INFOBITS_MAX:
            rej["infobits"] += 1
            continue
        if float(r["maglimit"] or 0) < Z.QUALITY_MAGLIM_MIN:
            rej["maglimit"] += 1
            continue
        if float(r["seeing"] or 99) > Z.QUALITY_SEEING_MAX:
            rej["seeing"] += 1
            continue
        sel.append(r)
    print(f"selected {len(sel)}; rejected {rej}", flush=True)

    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        results = list(ex.map(lambda r: fetch(r, cache), sel))

    epochs = []
    log = {"query": qurl, "n_rows": len(rows), "rejected": rej, "n_selected": len(sel),
           "fetch_fail": 0, "phot_fail": 0, "errors": {}}
    out_rows = []
    for r, (st, dpath, ppath) in zip(sel, results):
        mjd = float(r["obsjd"]) - 2400000.5
        key = f"{int(r['field'])}_{int(r['ccdid'])}_{int(r['qid'])}_{r['filtercode'].strip()}"
        if not st["ok"]:
            log["fetch_fail"] += 1
            log["errors"][st["error"][:60]] = log["errors"].get(st["error"][:60], 0) + 1
            continue
        try:
            fl, er, info = psf_photometry(dpath, ppath)
        except Exception as e:  # noqa: BLE001
            log["phot_fail"] += 1
            msg = f"phot {type(e).__name__}: {e}"[:60]
            log["errors"][msg] = log["errors"].get(msg, 0) + 1
            continue
        if not (math.isfinite(fl) and math.isfinite(er) and er > 0):
            log["phot_fail"] += 1
            continue
        ep = {"mjd": mjd, "filter": r["filtercode"].strip(), "key": key, "flux": fl, "err": er}
        epochs.append(ep)
        out_rows.append([f"{mjd:.5f}", ep["filter"], key, f"{fl:.4f}", f"{er:.4f}",
                         f"{info['magzp']:.4f}", r["maglimit"], r["seeing"], r["infobits"], st["stem"]])
    epochs.sort(key=lambda e: e["mjd"])
    out_rows.sort(key=lambda x: float(x[0]))
    with open(os.path.join(a.out_dir, "epochs.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mjd", "filter", "key", "flux_ujy", "err_ujy", "magzp", "maglimit", "seeing", "infobits", "stem"])
        w.writerows(out_rows)
    print(f"photometry epochs: {len(epochs)}; fetch_fail {log['fetch_fail']}; phot_fail {log['phot_fail']}", flush=True)

    results = {"target": "AT2023adr", "ra": Z.RA, "dec": Z.DEC, "fetch_log": log}
    for filt in ("zg", "zr"):
        g = Z.grade(epochs, filt)
        results[filt] = g
        with open(os.path.join(a.out_dir, f"scan_{filt}.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["t0", "A_ujy", "sigma_A", "S", "n", "A_plus_3sigma"])
            for r in g.get("scan", []):
                w.writerow([r["t0"], f"{r['A']:.4f}", f"{r['sA']:.4f}", f"{r['S']:.3f}", r["n"], f"{r['upper3']:.4f}"])
        with open(os.path.join(a.out_dir, f"bins_{filt}.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["lo", "hi", "n", "mean_ujy", "err_ujy", "z"])
            for b in g.get("bins", []):
                w.writerow([b["lo"], b["hi"], b["n"], f"{b['mean']:.4f}", f"{b['err']:.4f}", f"{b['z']:.3f}"])
        print(f"[{filt}] outcome {g['outcome']} controls_ok {g.get('controls_ok')} "
              f"c1 S {g['control_flare1'].get('S')} c2 S {g['control_flare2'].get('S')} best {g.get('best')}", flush=True)

    # secondary, not graded: season levels vs. pre-flare baseline; fourth-flare scan
    base0 = Z.baselines(epochs, Z.B0)
    sec = {}
    for filt in ("zg", "zr"):
        sec[filt] = {
            "levels_vs_B0": [Z.season_level(epochs, filt, w, base0) for w in
                              [(60100.0, 60300.0), (60450.0, 60740.0), (60740.0, 60950.0),
                               (60950.0, 61130.0), (61130.0, 61400.0)]],
        }
        base2 = Z.baselines(epochs, (61040.0, 61170.0))
        pts = Z.subtract(epochs, base2, filt, (61170.0, 61400.0))
        rows4 = Z.scan(pts, 61180.0, 61280.0)
        rows4 = [r for r in rows4 if r["n"] > 0 and not math.isnan(r["S"])]
        sec[filt]["fourth_flare_scan_n_points"] = len(pts)
        if rows4:
            b = max(rows4, key=lambda r: r["S"])
            sec[filt]["fourth_flare_best"] = b
            sec[filt]["fourth_flare_max_upper3"] = max(r["upper3"] for r in rows4)
    results["secondary_not_graded"] = sec

    # lightcurve for plots: 10-day bins, baseline B0 removed
    for filt in ("zg", "zr"):
        pts = Z.subtract(epochs, base0, filt)
        bl = Z.bins(pts, MJD_MIN, 61420.0, 10.0)
        with open(os.path.join(a.out_dir, f"lightcurve_{filt}_10d_vsB0.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["mjd_mid", "n", "flux_ujy", "err_ujy"])
            for b in bl:
                if b["n"]:
                    w.writerow([b["lo"] + 5.0, b["n"], f"{b['mean']:.4f}", f"{b['err']:.4f}"])

    with open(os.path.join(a.out_dir, "results.json"), "w") as fh:
        json.dump(results, fh, indent=1, default=float)
    g = results["zg"]
    lines = [f"# AT2023adr third-flare test: {g['outcome']}" + (f" / {g['sub']}" if g.get("sub") else ""),
             "", f"- epochs with photometry: {len(epochs)}",
             f"- controls ok (g): {g.get('controls_ok')}; flare 1 S = {g['control_flare1'].get('S')}, flare 2 S = {g['control_flare2'].get('S')}",
             f"- window epochs (g): {g.get('n_epochs_window')}; B1 epochs: {g.get('n_epochs_B1')}",
             f"- best: {g.get('best')}", f"- max A+3sigma over t0 range: {g.get('max_upper3')}",
             f"- predicted peak fluxes (observed frame): nominal {Z.F_NOMINAL:.2f}, faint end {Z.F_FAINT:.2f}, bright end {Z.F_BRIGHT:.2f} uJy",
             f"- r band (secondary): {results['zr']['outcome']}"]
    with open(os.path.join(a.out_dir, "summary.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
