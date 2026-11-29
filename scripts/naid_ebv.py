import os, csv, re, glob, time, json, datetime
import numpy as np
from scipy.integrate import trapezoid
from io import StringIO
from wiserep_api.spectra import get_target_response, get_response as _wiserep_get
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import plotstyle; plotstyle.apply()

# Na I D diagnostic cross-check from WISeREP optical spectra (never patched into host_ebv.csv).
# fixes:
# 1. Propagates per-epoch photon/continuum EW error floor when N=1 (fixes 11/28 single-epoch ew_err=0.000 bug)
#    and uses ddof=1 sample scatter combined with photon quadrature floor for N>=2.
# 2. Never outputs unphysical negative E(B-V) (clamps upper bounds to >=0 with explicit ebv_upper_2sig).
# 3. Separates resolved R >= 2500 spectra (Poznanski+2011/2012 regime, measuring separate D2/D1 EWs and
#    doublet ratio EW_D2/EW_D1) from blended low-R (600 <= R < 2500) qualitative diagnostics.

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
from paths import CATALOG as CAT, HOST_EBV, CATDIR, OUT
NAID_CACHE = os.path.join(CATDIR, ".naid_cache")
NAID_SUMMARY = os.path.join(CATDIR, "naid_ebv_summary.csv")

D2_REST = 5889.951
D1_REST = 5895.924
RV = 3.1
STRITZ_SLOPE = 0.78
SAT_EBV = 0.15


def _cached_spectra_list(iau_name):
    if not os.path.isdir(NAID_CACHE):
        return []
    stem = re.sub(r"^(SN|AT)[-\s]*", "", iau_name.strip(), flags=re.I).lower()
    cand_prefixes = {iau_name.lower(), iau_name.lower().replace("-", ""), stem, "sn" + stem, "at" + stem}
    out = []
    for fn in sorted(os.listdir(NAID_CACHE)):
        fl = fn.lower()
        p0 = fl.split("_")[0]
        if p0 not in cand_prefixes:
            continue
        m_date = re.search(r"(\d{4}-\d{2}-\d{2})", fn)
        date = m_date.group(1) if m_date else None
        parts = os.path.splitext(fn)[0].split("_")
        tel_inst = f"{parts[-3]} / {parts[-2]}" if len(parts) >= 4 else ""
        out.append({"url": "cache://" + fn, "fname": fn, "tel_inst": tel_inst, "date": date})
    return out


def get_spectra_list(iau_name, offline=True):
    cached = _cached_spectra_list(iau_name)
    if cached or offline:
        return cached
    try:
        resp = get_target_response(iau_name)
    except Exception:
        return []
    if resp is None:
        return []
    raw_urls = []
    for st in resp.text.split("asciifile=https%3A//"):
        url = st.split('"')[0]
        if url and "&amp" not in url and "DOCTYPE" not in url:
            raw_urls.append(url)
    raw_urls = list(dict.fromkeys(raw_urls))
    tel_map = {}
    try:
        tbl = pd.read_html(StringIO(resp.text), match="Spec. ID")[0]
        if isinstance(tbl.columns, pd.MultiIndex):
            tbl.columns = [c[0] for c in tbl.columns]
        if "Spectrum ascii File" in tbl.columns and "Tel / Inst" in tbl.columns:
            for _, row in tbl.iterrows():
                fn = str(row.get("Spectrum ascii File", ""))
                ti = str(row.get("Tel / Inst", ""))
                if fn and fn != "nan":
                    tel_map[fn.strip()] = ti.strip()
    except Exception:
        pass
    out = []
    for raw in raw_urls:
        fname = raw.split("/")[-1]
        m = re.search(r"(\d{4}-\d{2}-\d{2})", fname)
        date = m.group(1) if m else None
        out.append({"url": "http://" + raw, "fname": fname, "tel_inst": tel_map.get(fname, ""), "date": date})
    return out


def load_spectrum_url(url):
    os.makedirs(NAID_CACHE, exist_ok=True)
    fname = url.split("/")[-1].split("?")[0]
    local = os.path.join(NAID_CACHE, fname)
    if os.path.exists(local):
        raw = open(local, encoding="utf-8", errors="replace").read()
    else:
        r = _wiserep_get(url)
        if r is None or r.status_code != 200:
            return None
        raw = r.text
        with open(local, "w", encoding="utf-8") as f:
            f.write(raw)
        time.sleep(0.15)
    rows = []
    for line in raw.splitlines():
        s = line.strip()
        if not s or s[0] in ("#", "\\", "|", "W", "w"):
            continue
        parts = s.split()
        try:
            v = [float(p) for p in parts[:3]]
            rows.append(v if len(v) == 3 else v + [np.nan])
        except ValueError:
            continue
    if len(rows) < 20:
        return None
    arr = np.array(rows)
    w = arr[:, 0]
    if w[-1] < w[0]:
        arr = arr[::-1]; w = arr[:, 0]
    if w[0] > 10000 or w[-1] < 3000:
        return None
    return arr[:, 0], arr[:, 1], arr[:, 2]


def estimate_resolution(wvl):
    dpx = np.median(np.diff(wvl))
    return np.median(wvl) / (2.35 * dpx) if dpx > 0 else 0


def covers_naid(wvl, z, margin=20.0):
    lam_d2 = D2_REST * (1 + z); lam_d1 = D1_REST * (1 + z)
    return wvl[0] < lam_d2 - margin and wvl[-1] > lam_d1 + margin


def _continuum_masks(wvl, flx, w_lo, w_hi, cont_hw=60.0):
    # place blue and red continuum sidebands strictly adjacent to the host Na I D window [w_lo, w_hi],
    # while masking Galactic z=0 Na I D [5883.9, 5902.0] A whenever it overlaps either sideband.
    b_hi = w_lo - 5.0
    b_lo = b_hi - cont_hw
    r_lo = w_hi + 5.0
    r_hi = r_lo + cont_hw
    mw_mask = ~((wvl >= D2_REST - 6.0) & (wvl <= D1_REST + 6.0))
    mb = (wvl >= b_lo) & (wvl <= b_hi) & mw_mask & np.isfinite(flx)
    mr = (wvl >= r_lo) & (wvl <= r_hi) & mw_mask & np.isfinite(flx)
    if mb.sum() < 5 and b_lo > wvl[0]:
        # if Galactic Na I D ate most of [b_lo, b_hi], extend blueward by 30 A to recover clean continuum
        b_lo = b_lo - 30.0
        mb = (wvl >= b_lo) & (wvl <= b_hi) & mw_mask & np.isfinite(flx)
    return b_lo, b_hi, r_lo, r_hi, mb, mr


def measure_naid_ew(wvl, flx, z, cont_hw=60.0, int_hw=None):
    lam_d2 = D2_REST * (1 + z); lam_d1 = D1_REST * (1 + z)
    mw_sep = lam_d2 - D2_REST
    r_est = int(estimate_resolution(wvl))
    if int_hw is None:
        fwhm_a = lam_d2 / r_est if r_est > 0 else 10.0
        int_hw = float(np.clip(2.0 * fwhm_a, 2.0, 12.0))
    w_lo = lam_d2 - int_hw; w_hi = lam_d1 + int_hw
    b_lo, b_hi, r_lo, r_hi, mb, mr = _continuum_masks(wvl, flx, w_lo, w_hi, cont_hw=cont_hw)
    mw = (wvl >= w_lo) & (wvl <= w_hi) & np.isfinite(flx)
    if mb.sum() < 5 or mr.sum() < 5 or mw.sum() < 5:
        return {"status": "bad_coverage", "ew_a": np.nan, "ew_err": np.nan,
                "r_est": r_est, "int_hw": int_hw, "mw_sep_a": mw_sep}

    c = np.polyfit(np.concatenate([wvl[mb], wvl[mr]]), np.concatenate([flx[mb], flx[mr]]), 1)
    cont = np.polyval(c, wvl)
    if np.nanmedian(cont[mw]) <= 0:
        return {"status": "bad_coverage", "ew_a": np.nan, "ew_err": np.nan,
                "r_est": r_est, "int_hw": int_hw, "mw_sep_a": mw_sep}
    norm = flx / cont
    ew = float(trapezoid(1.0 - norm[mw], wvl[mw])) / (1.0 + z)   # rest-frame EW
    cont_rms = float(np.nanstd(1.0 - norm[mb | mr]))
    dpx = float(np.median(np.diff(wvl)))
    ew_err = max(0.015, cont_rms * np.sqrt(mw.sum()) * dpx / (1.0 + z))

    # separate D2 & D1 measurement when resolved (R >= 2500 -> FWHM <= 2.4 A < 5.97 A split)
    d2_d1_ratio = np.nan
    ebv_poz12 = np.nan
    if r_est >= 2500:
        mid = 0.5 * (lam_d2 + lam_d1)
        m2 = (wvl >= lam_d2 - 2.8) & (wvl <= mid) & np.isfinite(norm)
        m1 = (wvl > mid) & (wvl <= lam_d1 + 2.8) & np.isfinite(norm)
        if m2.sum() >= 3 and m1.sum() >= 3:
            ew2 = float(trapezoid(1.0 - norm[m2], wvl[m2])) / (1.0 + z)
            ew1 = float(trapezoid(1.0 - norm[m1], wvl[m1])) / (1.0 + z)
            if ew1 > 0.05 and ew2 > 0.05:
                d2_d1_ratio = round(ew2 / ew1, 2)
                if ew2 + ew1 < 1.5:
                    # Poznanski, Prochaska & Bloom (2012) Eq. 9 combined D1+D2 relation (unsaturated regime)
                    ebv_poz12 = float(10.0 ** (1.17 * (ew1 + ew2) - 1.85))

    if ew < -3 * ew_err:
        status = "emission"
    elif ew <= 0:
        status = "upper"
    elif ew < 2 * ew_err:
        status = "marginal"
    else:
        status = "detected"

    flags = []
    if D1_REST > w_lo:
        flags.append("mw_close")
    if r_est < 2500:
        flags.append("unresolved_blend_lowR")
    return {"status": status + ("+" + ",".join(flags) if flags else ""),
            "ew_a": ew, "ew_err": ew_err, "r_est": r_est, "int_hw": int_hw,
            "mw_sep_a": mw_sep, "cont_rms": cont_rms,
            "d2_d1_ratio": d2_d1_ratio, "ebv_poz12": ebv_poz12}


def ebv_from_ew(ew_a, ew_err_a=np.nan):
    if not np.isfinite(ew_a):
        return np.nan, np.nan
    ebv_err = (STRITZ_SLOPE / RV) * ew_err_a if (np.isfinite(ew_err_a) and ew_err_a > 0) else np.nan
    # never return unphysical negative E(B-V)
    ebv = max(0.0, (STRITZ_SLOPE / RV) * ew_a)
    return ebv, ebv_err


def _window_slope(wvl, flx, z, int_hw):
    lam_d2 = D2_REST * (1 + z); lam_d1 = D1_REST * (1 + z)
    w_lo = lam_d2 - int_hw; w_hi = lam_d1 + int_hw
    _, _, _, _, mb, mr = _continuum_masks(wvl, flx, w_lo, w_hi, cont_hw=60.0)
    if mb.sum() < 5 or mr.sum() < 5:
        return np.nan
    c = np.polyfit(np.concatenate([wvl[mb], wvl[mr]]), np.concatenate([flx[mb], flx[mr]]), 1)
    span = w_hi - w_lo
    denom = np.polyval(c, (lam_d2 + lam_d1) / 2)
    return abs(c[0] * span) / denom if denom > 0 else np.nan


def epoch_records(name, z, min_r=600):
    recs = []
    for s in get_spectra_list(name):
        res = load_spectrum_url(s["url"])
        if res is None:
            continue
        wvl, flx, err = res
        if not covers_naid(wvl, z):
            continue
        r = estimate_resolution(wvl)
        if r < min_r:
            continue
        m = measure_naid_ew(wvl, flx, z)
        if not np.isfinite(m.get("ew_a", np.nan)):
            continue
        recs.append({"ew": m["ew_a"], "ew_err": m["ew_err"],
                     "slope": _window_slope(wvl, flx, z, m.get("int_hw", 6.0)),
                     "r": int(r), "status": m["status"], "emission": "emission" in m["status"],
                     "d2_d1_ratio": m.get("d2_d1_ratio", np.nan), "ebv_poz12": m.get("ebv_poz12", np.nan),
                     "date": s.get("date"), "tel_inst": s["tel_inst"], "wvl": wvl, "flx": flx})
    recs.sort(key=lambda d: (d["date"] or ""))
    return recs


def measure_naid(name, z, otype="", min_r=600):
    recs = epoch_records(name, z, min_r=min_r)
    if not recs:
        return {"iau_name": name, "z": z, "status": "no_coverage", "ew_a": np.nan, "ew_err": np.nan,
                "ebv": np.nan, "ebv_err": np.nan, "ebv_upper_2sig": np.nan,
                "n_ep": 0, "n_clean": 0, "flags": [], "rec": None}
    # prefer resolved R >= 2500 epochs whenever available (Poznanski+2011 resolution threshold)
    hi_r = [d for d in recs if d["r"] >= 2500 and not d["emission"]]
    clean = hi_r if hi_r else [d for d in recs if not d["emission"]]
    flags = []
    if not hi_r and clean:
        flags.append("lowR_blended_only")
    if not clean:
        ew, ew_err, pick, status = np.nan, np.nan, None, "emission"
    else:
        finite = [d["slope"] for d in clean if np.isfinite(d["slope"])]
        smed = np.median(finite) if finite else np.inf
        flat = [d for d in clean if np.isfinite(d["slope"]) and d["slope"] <= smed] or clean
        ew = float(np.median([d["ew"] for d in flat]))
        # combine photon/continuum quadrature floor with multi-epoch ddof=1 sample scatter (never 0.0!)
        phot_err = float(np.sqrt(np.sum([d["ew_err"] ** 2 for d in flat])) / len(flat))
        scat_err = float(np.std([d["ew"] for d in clean], ddof=1) / np.sqrt(len(clean))) if len(clean) >= 2 else 0.0
        ew_err = max(phot_err, scat_err)
        pick = min(flat, key=lambda d: (d["slope"] if np.isfinite(d["slope"]) else np.inf))
        status = "detected" if ew > 2.0 * ew_err else ("upper" if ew <= 0 else "marginal")
    if np.isfinite(ew):
        ebv, ebv_err = ebv_from_ew(ew, ew_err)
        ebv_ul = float((STRITZ_SLOPE / RV) * max(ew + 2.0 * ew_err, 2.0 * ew_err))
        if status == "upper":
            ebv = 0.0
    else:
        ebv, ebv_err, ebv_ul = np.nan, np.nan, np.nan
    if len(clean) == 1:
        flags.append("single_epoch")
    if np.isfinite(ebv) and ebv > SAT_EBV:
        flags.append("saturated")
    if z > 0.05:
        flags.append("highz_uncertain")
    if "IA" in (otype or "").upper():
        flags.append("is_Ia")
    return {"iau_name": name, "z": z, "status": status, "ew_a": ew, "ew_err": ew_err,
            "ebv": ebv, "ebv_err": ebv_err, "ebv_upper_2sig": ebv_ul,
            "n_ep": len(recs), "n_clean": len(clean), "flags": flags, "rec": pick}


def _naid_diag_plot(name, wvl, flx, z, int_hw, ew_adopted, ebv_adopted, status_str, outdir):
    lam_d2 = D2_REST * (1 + z); lam_d1 = D1_REST * (1 + z)
    w_lo, w_hi = lam_d2 - int_hw, lam_d1 + int_hw
    b_lo, b_hi, r_lo, r_hi, mb, mr = _continuum_masks(wvl, flx, w_lo, w_hi, cont_hw=60.0)
    if mb.sum() < 3 or mr.sum() < 3:
        return None
    c = np.polyfit(np.concatenate([wvl[mb], wvl[mr]]), np.concatenate([flx[mb], flx[mr]]), 1)
    norm = flx / np.polyval(c, wvl)
    sel = (wvl >= b_lo - 5) & (wvl <= r_hi + 5) & np.isfinite(norm)
    if sel.sum() < 5:
        return None
    ebv_disp = max(0.0, float(ebv_adopted)) if np.isfinite(ebv_adopted) else 0.0
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(wvl[sel], norm[sel], "k", lw=0.9, drawstyle="steps-mid")
    ax.axhline(1.0, color="0.6", ls=":", lw=0.8)
    ax.axvspan(w_lo, w_hi, color="gold", alpha=0.14, label="EW integration")
    ax.axvspan(b_lo, b_hi, color="tab:blue", alpha=0.08)
    ax.axvspan(r_lo, r_hi, color="tab:blue", alpha=0.08, label="continuum")
    ax.axvline(lam_d2, color="crimson", ls="--", lw=1.0); ax.axvline(lam_d1, color="crimson", ls="--", lw=1.0)
    if b_lo - 5 <= D1_REST <= r_hi + 5:
        ax.axvline(D2_REST, color="0.5", ls=":", lw=0.8); ax.axvline(D1_REST, color="0.5", ls=":", lw=0.8)
        ax.text(D2_REST, 1.18, "MW rest", fontsize=7, ha="center", color="0.4")
    ax.text(0.5 * (lam_d2 + lam_d1), 1.18, "host D2/D1", fontsize=7, ha="center", color="crimson")
    ax.set_title(f"{name} Na I D  EW={ew_adopted:.3f} A  E(B-V)={ebv_disp:.3f}  ({status_str})", fontsize=8.5)
    ax.set_xlabel(r"obs $\lambda$ [$\AA$]"); ax.set_ylabel(r"$I/I_0$")
    ax.set_xlim(b_lo - 5, r_hi + 5); ax.set_ylim(-0.1, 1.32); ax.legend(fontsize=7, loc="lower right")
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"{name}_naid_ew.png")
    fig.tight_layout(); fig.savefig(out, dpi=110); plt.close(fig)
    return out


def _resolve_outdir(name):
    for cand in (name, name.upper().replace(" ", "")):
        d = os.path.join(OUT, cand)
        if os.path.isdir(d):
            return d
    return None


def _fmt(v, nd):
    return round(float(v), nd) if (v is not None and np.isfinite(v)) else ""


def survey_source(iau_name, z, otype=""):
    m = measure_naid(iau_name, z, otype=otype)
    if m["status"] in ("no_coverage",) or m["rec"] is None:
        return {"sn": iau_name, "z": round(float(z), 6), "status": m["status"],
                "ew_a": "", "ew_err": "", "ebv": "", "ebv_err": "",
                "ebv_upper_2sig": "", "d2_d1_ratio": "", "ebv_poz12": "",
                "r_est": 0, "mw_sep_a": round(D2_REST * z, 2), "tel_inst": "",
                "n_ep": m["n_ep"], "n_clean": m["n_clean"], "flags": ";".join(m["flags"])}

    pick = m["rec"]
    ew, ew_err, ebv, ebv_err, ebv_ul = m["ew_a"], m["ew_err"], m["ebv"], m["ebv_err"], m["ebv_upper_2sig"]
    status_full = m["status"] + (("+" + ",".join(m["flags"])) if m["flags"] else "")
    is_resolved = "lowR_blended_only" not in m["flags"] and int(pick["r"]) >= 2500
    outdir = _resolve_outdir(iau_name)
    # ship per-SN *_naid_ebv.json and *_naid_ew.png strictly for resolved R >= 2500 spectra;
    # low-R blended inspections remain recorded with explicit flags in catalog/naid_ebv_summary.csv.
    if outdir is not None and is_resolved:
        sn_canon = os.path.basename(outdir)
        pmeas = measure_naid_ew(pick["wvl"], pick["flx"], z)
        int_hw = pmeas.get("int_hw") or 3.0
        diag = _naid_diag_plot(sn_canon, pick["wvl"], pick["flx"], z, int_hw, ew, ebv, status_full,
                               os.path.join(outdir, "reddening"))
        diag_rel = os.path.relpath(diag, OUT).replace("\\", "/") if diag else None
        jrec = {"sn": sn_canon, "z": round(float(z), 6), "status": status_full,
                "ew_a": None if not np.isfinite(ew) else round(ew, 3),
                "ew_err": None if not np.isfinite(ew_err) else round(ew_err, 3),
                "ebv": None if not np.isfinite(ebv) else round(ebv, 4),
                "ebv_err": None if not np.isfinite(ebv_err) else round(ebv_err, 4),
                "ebv_upper_2sig": None if not np.isfinite(ebv_ul) else round(ebv_ul, 4),
                "r_est": int(pick["r"]),
                "d2_d1_ratio": None if not np.isfinite(pick.get("d2_d1_ratio", np.nan)) else pick["d2_d1_ratio"],
                "ebv_poz12": None if not np.isfinite(pick.get("ebv_poz12", np.nan)) else round(pick["ebv_poz12"], 4),
                "n_epochs": m["n_ep"], "n_clean": m["n_clean"], "flags": m["flags"],
                "tel_inst": pick["tel_inst"],
                "method": "resolved R >= 2500 multi-epoch flat-continuum median EW -> Stritzinger+2018 & Poznanski+2012",
                "caveat": "diagnostic cross-check only (never patched into host_ebv.csv).",
                "generated": datetime.date.today().isoformat()}
        if diag_rel:
            jrec["diag_plot"] = diag_rel
        with open(os.path.join(outdir, f"{sn_canon}_naid_ebv.json"), "w") as fh:
            json.dump(jrec, fh, indent=2)

    return {"sn": iau_name, "z": round(float(z), 6), "status": status_full,
            "ew_a": _fmt(ew, 3), "ew_err": _fmt(ew_err, 3),
            "ebv": _fmt(ebv, 4), "ebv_err": _fmt(ebv_err, 4), "ebv_upper_2sig": _fmt(ebv_ul, 4),
            "d2_d1_ratio": _fmt(pick.get("d2_d1_ratio", np.nan), 2),
            "ebv_poz12": _fmt(pick.get("ebv_poz12", np.nan), 4),
            "r_est": int(pick["r"]), "mw_sep_a": round(D2_REST * z, 2),
            "tel_inst": pick["tel_inst"],
            "n_ep": m["n_ep"], "n_clean": m["n_clean"], "flags": ";".join(m["flags"])}


def load_catalog_targets():
    known = set()
    with open(HOST_EBV) as f:
        for row in csv.DictReader(r for r in f if not r.startswith("#")):
            if float(row["host_ebv"]) > 0:
                known.add(row["name"])
    targets = []
    with open(CAT) as f:
        for row in csv.DictReader(f):
            name = row["name"]
            z = float(row.get("z") or 0)
            otype = row.get("otype", "")
            if name in known or z < 0.003 or z > 0.15:
                continue
            type_str = (otype + " " + row.get("classification", "") + " " + row.get("tns_type", "")).upper()
            if ("TYPE IA" in type_str or "SN IA" in type_str) and "CSM" not in type_str:
                continue
            targets.append((name, z, otype))
    return targets


def run_survey(targets=None, outfile=NAID_SUMMARY, verbose=True):
    for old_f in glob.glob(os.path.join(OUT, "*", "*_naid_ebv.json")) + \
                 glob.glob(os.path.join(OUT, "*", "reddening", "*_naid_ew.png")):
        try:
            os.remove(old_f)
        except OSError:
            pass
    for rdir in glob.glob(os.path.join(OUT, "*", "reddening")):
        try:
            if os.path.isdir(rdir) and not os.listdir(rdir):
                os.rmdir(rdir)
        except OSError:
            pass
    if targets is None:
        targets = load_catalog_targets()
    results = []
    for i, (name, z, otype) in enumerate(targets):
        if verbose:
            print(f"[{i+1}/{len(targets)}] {name} z={z:.4f}", end="  ", flush=True)
        res = survey_source(name, z, otype=otype)
        res["otype"] = otype
        results.append(res)
        if verbose:
            st = res["status"]; ew = res["ew_a"]; ebv = res["ebv"]; eerr = res["ew_err"]
            ne = res.get("n_ep", 0); nc = res.get("n_clean", 0)
            if ew != "":
                print(f"{st}  EW={ew}+-{eerr}A  E(B-V)={ebv}  ({nc}/{ne} clean ep)")
            else:
                print(f"{st}  ({nc}/{ne} clean ep)")
    if results:
        keys = ["sn", "z", "otype", "status", "ew_a", "ew_err", "ebv", "ebv_err", "ebv_upper_2sig",
                "d2_d1_ratio", "ebv_poz12", "r_est", "mw_sep_a", "tel_inst", "n_ep", "n_clean", "flags"]
        with open(outfile, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
            w.writeheader()
            w.writerows(results)
        if verbose:
            print(f"\n{len(results)} sources -> {outfile}")
    return results


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", metavar="NAME")
    ap.add_argument("--z", type=float, default=None)
    ap.add_argument("--survey", action="store_true")
    ap.add_argument("--max-n", type=int, default=None)
    args = ap.parse_args()
    if args.test:
        res = survey_source(args.test, args.z or 0.01)
        for k, v in res.items():
            print(f"  {k}: {v}")
    elif args.survey:
        targets = load_catalog_targets()
        if args.max_n:
            targets = targets[:args.max_n]
        run_survey(targets)
