#!/usr/bin/env python3
# ism equivalent-width -> curve-of-growth -> column density (NUV) + resolved COS FUV AOD.
# fixes: masks Milky Way (z=0) strong ISM lines out of host continuum flanks fk; weights fit_N by EW error
# and clamps saturated (tau0 > 5) ions strictly as lower limits; propagates b uncertainty over n=80 MC draws;
# passes cerr=cerr into _write_diag; fixes load_nhi double-counting and hi[2] source-column swap;
# preserves all gratings/epochs in per-SN *_fuv_aod.json; deblends close FUV pairs (S II 1259.5 / Si II 1260.4);
# includes continuum error in FUV upper limits and flags strong net emission (sig < -3) as emission_contam.

import os, glob, csv, re, argparse, datetime, json
import numpy as np
from scipy.optimize import curve_fit, least_squares
from scipy.integrate import quad
from scipy.ndimage import median_filter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import plotstyle; plotstyle.apply()

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
from paths import OUT, CATALOG as CAT, ISM_SUMMARY, phase_of_path
LINES = os.path.join(ROOT, "linelists", "ism_lines.csv")

C_KMS = 2.99792458e5
TAU_K = 1.4973e-15
LIN_K = 8.853e-21
AOD_K = 3.7679e14
ANCHOR_TAU = 3.0

ADOPT_MIN_FE_SNR, ADOPT_MAX_LOGN_ERR, ADOPT_MAX_LOGN = 3.0, 0.3, 16.0
ADOPT_RESOLVED_SNR = {"LMC-SN1987A-STIS-2"}


def _num(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def adopt_eligible(sn, anchored, fe_snr, b, b_err, logN, logN_err, cat, curated_sns):
    if not anchored:
        return False, "not_anchored"
    if sn.upper() in ADOPT_RESOLVED_SNR:
        return False, "resolved_snr"
    if "IA" in (cat.get(sn.upper(), {}).get("tns_type") or "").upper().replace(" ", ""):
        return False, "type_Ia_photosphere"
    fs, bb, be, ln, le = _num(fe_snr), _num(b), _num(b_err), _num(logN), _num(logN_err)
    if fs is None or fs < ADOPT_MIN_FE_SNR:
        return False, "low_fe_snr"
    if be is None or bb is None or be >= bb:
        return False, "b_unconstrained"
    if le is None or le <= 0 or le > ADOPT_MAX_LOGN_ERR:
        return False, "imprecise"
    if ln is not None and ln > ADOPT_MAX_LOGN and sn.upper() not in curated_sns:
        return False, "implausible_highN"
    return True, "ok"


NUV_GRATINGS = ("G230LB", "G230L", "G230M", "G230MB")
FUV_GRATINGS = ("G130M", "G160M")
FUV_LINES = os.path.join(ROOT, "linelists", "ism_lines_fuv.csv")
FUV_SUMMARY = os.path.join(ROOT, "catalog", "fuv_aod_summary.csv")
ABS_TAB = os.path.join(ROOT, "reference", "ism_columns.csv")
NHI_SUM = os.path.join(ROOT, "catalog", "lya_nhi_summary.csv")
FEH_SOLAR = -4.50


def _iter_csv_rows(path):
    with open(path) as fh:
        for line in fh:
            if line.strip() and not line.lstrip().startswith("#"):
                yield line


def load_curated_sns():
    s = set()
    with open(ABS_TAB) as fh:
        for row in csv.reader(fh):
            if row and row[0].strip() and not row[0].startswith("#"):
                s.add(row[0].strip().upper())
    return s


def load_nhi():
    # per-SN (logN_HI, logN_HI_err, source): curated ism_columns.csv preferred, else ism_reliable automated lya_nhi_summary.
    # note: logN_HI_err in lya_nhi_summary ALREADY combines syst_vabs and syst_window in quadrature (never double-count!).
    m = {}
    if os.path.exists(NHI_SUM):
        with open(NHI_SUM) as fh:
            for r in csv.DictReader(fh):
                if str(r.get("ism_reliable", "True")).strip().lower() == "false":
                    continue
                try:
                    logn = float(r.get("logN_HI_tot") or r["logN_HI"])
                    err = float(r["logN_HI_err"]) if r.get("logN_HI_err") not in (None, "") else np.nan
                    m[r["sn"].upper()] = (logn, err, "lya_nhi_summary (automated)")
                except (ValueError, KeyError, TypeError):
                    pass
    with open(ABS_TAB) as fh:
        for row in csv.reader(fh):
            if len(row) >= 3 and not row[0].startswith("#") and row[1].strip() == "logN(HI)":
                try:
                    logn = float(row[2])
                    err = float(row[3]) if len(row) >= 4 and row[3].strip() else np.nan
                    m[row[0].strip().upper()] = (logn, err, "ism_columns (curated)")
                except ValueError:
                    pass
    return m


_NHI_CACHE = None
def _nhi_map():
    global _NHI_CACHE
    if _NHI_CACHE is None:
        _NHI_CACHE = load_nhi()
    return _NHI_CACHE


def load_catalog():
    cat = {}
    with open(CAT) as fh:
        for row in csv.DictReader(fh):
            cat[row["name"].upper()] = row
    return cat


def load_lines():
    ism = []
    for row in csv.DictReader(_iter_csv_rows(LINES)):
        ism.append({"ion": row["ion"], "lam": float(row["wavelength_A"]),
                    "f": float(row["f_osc"]), "regime": row["regime"], "notes": row["notes"]})
    return ism


def load_spec(path, z):
    d = np.loadtxt(path, comments="#")
    w, f = d[:, 0], d[:, 1]
    e = d[:, 2] if d.shape[1] > 2 else np.full_like(f, np.nan)
    return w / (1.0 + z), f, e


def load_fuv_lines():
    out = []
    for row in csv.DictReader(_iter_csv_rows(FUV_LINES)):
        out.append({"ion": row["ion"], "lam": float(row["wavelength_A"]),
                    "f": float(row["f_osc"]), "regime": row["regime"], "notes": row["notes"],
                    "blend": "blend" in row["notes"].lower()})
    return out


def aod_column(w, f, e, lam0, fval, other_lams=(), vwin=150.0, cpad=250.0, sig_det=3.0):
    # shrink vwin when a neighboring line sits within 2*vwin (e.g. S II 1259.517 vs Si II 1260.422, 215 km/s apart)
    vwin_eff = float(vwin)
    v_lo_eff, v_hi_eff = -vwin_eff, +vwin_eff
    for lm_o, f_o in other_lams:
        dv_o = (lm_o - lam0) / lam0 * C_KMS
        adv = abs(dv_o)
        if 30.0 < adv < 2.2 * vwin and f_o >= 0.5 * fval:
            hw = max(65.0, 0.42 * adv)
            vwin_eff = min(vwin_eff, hw)
            v_lo_eff, v_hi_eff = -vwin_eff, +vwin_eff
        # strong neighbor (f_o >= 10 * fval, e.g. Si II 1260.422 f=1.18 next to S II 1259.517 f=0.0166):
        # keep a broad/blueshifted wing (up to 175 km/s from neighbor rest) out of the weak line's window
        if 30.0 < adv < 280.0 and f_o >= 10.0 * fval:
            if dv_o > 0:
                v_hi_eff = min(v_hi_eff, max(35.0, dv_o - 175.0))
            else:
                v_lo_eff = max(v_lo_eff, min(-35.0, dv_o + 175.0))

    v = (w / lam0 - 1.0) * C_KMS
    # compute native pixel widths BEFORE dropping NaNs so internal missing-pixel gaps never get 20x dv weights
    dv_all = np.gradient(v) if len(v) >= 2 else np.ones_like(v)
    fin = np.isfinite(f) & np.isfinite(e)
    core_grid = (v >= v_lo_eff) & (v <= v_hi_eff)
    core = core_grid & fin
    flank = (np.abs(v) > vwin_eff) & (np.abs(v) <= vwin_eff + cpad) & fin
    for lm_o, _ in other_lams:
        if abs(lm_o - lam0) > 0.05:
            flank &= np.abs((w - lm_o) / lm_o * C_KMS) > 130.0
    # require >=70% finite pixel coverage across the core window to reject segment/DQ gap artifacts
    if core_grid.sum() < 4 or core.sum() < max(4, int(0.70 * core_grid.sum())) or flank.sum() < 6:
        return None
    cfit = np.polyfit(v[flank], f[flank], 1)
    cont_rms = float(np.nanstd(f[flank] - np.polyval(cfit, v[flank])))
    vc = v[core]; fc = f[core]; ec = e[core]; dvc = np.abs(dv_all[core])
    contc = np.polyval(cfit, vc)
    if np.nanmedian(contc) <= 0:
        return None
    contc = np.clip(contc, 1e-6 * float(np.nanmax(contc)), None)

    # full [-400, +400] km/s context array for diagnostic plotting
    p_sel = (np.abs(v) <= 400.0) & np.isfinite(f)
    v_plot = v[p_sel]
    c_plot = np.polyval(cfit, v_plot)
    norm_plot = f[p_sel] / np.where(c_plot > 0, c_plot, np.nan)

    floor = np.maximum(1e-3 * contc, np.where(ec > 0, 0.5 * ec, 1e-3 * contc))
    fsafe = np.clip(fc, floor, None)
    tau = np.log(contc / fsafe)
    tint = float(np.sum(tau * dvc))
    stau = np.where(fc > 0, ec / np.clip(fc, ec, None), 0.0)
    st_tau = float(np.sqrt(np.sum((stau * dvc) ** 2)))
    thi = np.log(np.clip((contc + cont_rms) / fsafe, 1e-6, None))
    tlo = np.log(np.clip((contc - cont_rms) / fsafe, 1e-6, None))
    sc_tau = 0.5 * abs(float(np.sum((thi - tlo) * dvc)))
    tot_tau_err = float(np.hypot(st_tau, sc_tau))
    k = AOD_K / (fval * lam0)
    sig = tint / st_tau if st_tau > 0 else 0.0

    narrow = (vc >= max(v_lo_eff, -60.0)) & (vc <= min(v_hi_eff, 60.0))
    fsm = median_filter(fc, size=min(5, len(fc)))
    eloc = float(np.nanmedian(ec[ec > 0])) if np.any(ec > 0) else 0.0
    cont_snr = float(np.nanmedian(contc)) / max(eloc, cont_rms, 1e-30)
    # require local continuum pixel SNR >= 4.0 so noisy continuum dips never trigger false black_core saturation
    black_core = bool(cont_snr >= 4.0 and narrow.any() and np.min(fsm[narrow]) <= max(0.0, 2.0 * eloc))
    emis_spike = bool(np.any(fsm > contc + max(3.5 * eloc, 3.0 * cont_rms)))

    # P-Cygni / narrow CSM emission guard:
    # (1) if a black saturated trough coexists with a red emission peak (e.g. SN 2010jl O I 1302),
    #     integrate tau over the absorption pixels (fc < contc) and report a '>' saturated lower limit;
    # (2) if emission dominates without a black trough so net sig < sig_det, flag emission_contam (never '<' upper limit).
    if black_core and emis_spike:
        abs_m = fc < contc
        tint_abs = float(np.sum(np.maximum(0.0, tau[abs_m]) * dvc[abs_m])) if abs_m.any() else 0.0
        if tint_abs > 0:
            N = k * tint_abs; sN = k * tot_tau_err
            sig_abs = tint_abs / st_tau if st_tau > 0 else sig
            return {"logN": float(np.log10(N)), "logN_err": float(sN / (N * np.log(10))) if np.isfinite(sN) else np.nan,
                    "status": "saturated", "flag": ">", "sig": float(sig_abs), "sat": True, "tau_int": tint_abs,
                    "npix": int(core.sum()), "cont_rms": cont_rms, "v": vc, "f": fc, "cont": contc,
                    "v_plot": v_plot, "norm_plot": norm_plot, "v_bounds": (v_lo_eff, v_hi_eff)}
    if sig < -3.0 or (emis_spike and sig < sig_det):
        return {"logN": np.nan, "logN_err": np.nan, "status": "emission_contam", "flag": "",
                "sig": float(sig), "sat": False, "tau_int": tint, "npix": int(core.sum()),
                "cont_rms": cont_rms, "v": vc, "f": fc, "cont": contc,
                "v_plot": v_plot, "norm_plot": norm_plot, "v_bounds": (v_lo_eff, v_hi_eff)}

    if sig < sig_det:
        status, flag, sat = "upper", "<", False
        N = k * sig_det * max(tot_tau_err, st_tau); sN = np.nan
    elif black_core:
        status, flag, sat = "saturated", ">", True
        N = k * tint; sN = k * tot_tau_err
    else:
        status, flag, sat = "detected", "", False
        N = k * tint; sN = k * tot_tau_err
    if not np.isfinite(N) or N <= 0:
        return None
    return {"logN": float(np.log10(N)), "logN_err": float(sN / (N * np.log(10))) if np.isfinite(sN) else np.nan,
            "status": status, "flag": flag, "sig": float(sig), "sat": sat, "tau_int": tint,
            "npix": int(core.sum()), "cont_rms": cont_rms, "v": vc, "f": fc, "cont": contc,
            "v_plot": v_plot, "norm_plot": norm_plot, "v_bounds": (v_lo_eff, v_hi_eff)}


def analyze_fuv(w, f, e, fuv_lines, z=0.0, vwin=150.0):
    w = np.asarray(w, float); f = np.asarray(f, float); e = np.asarray(e, float)
    ok_w = np.isfinite(w)
    w, f, e = w[ok_w], f[ok_w], e[ok_w]
    if np.isfinite(f).sum() < 20:
        return {}
    pos_e = np.isfinite(e) & (e > 0)
    med_e = float(np.nanmedian(e[pos_e])) if np.any(pos_e) else 0.0
    e_clean = np.where(np.isfinite(f), np.where(pos_e, e, med_e), np.nan)
    w_fin = w[np.isfinite(f)]
    all_other = [(L["lam"], L["f"]) for L in fuv_lines]
    if z > 0.0005:
        all_other += [(L["lam"] / (1.0 + z), L["f"]) for L in fuv_lines if L["f"] >= 0.05]
    out = {}
    for L in fuv_lines:
        if not (w_fin.min() + 1 < L["lam"] < w_fin.max() - 1):
            continue
        others = [(lm, fo) for lm, fo in all_other if abs(lm - L["lam"]) > 0.02]
        res = aod_column(w, f, e_clean, L["lam"], L["f"], other_lams=others, vwin=vwin)
        if res is not None:
            res["blend"] = L["blend"]
            out[(L["ion"], round(L["lam"], 3))] = res
    return out


def _despike_up(f, size=5, nsig=6.0):
    f = np.asarray(f, float).copy()
    med = median_filter(f, size=size)
    resid = f - med
    mad = np.nanmedian(np.abs(resid[np.isfinite(resid)])) or 0.0
    hot = resid > nsig * 1.4826 * mad
    f[hot] = med[hot]
    return f


def lines_in(ism, w, pad=5.0):
    return [L for L in ism if w.min() + pad < L["lam"] < w.max() - pad]


def group_lines(inr, link=12.0):
    ls = sorted(inr, key=lambda L: L["lam"])
    grps = [[ls[0]]]
    for L in ls[1:]:
        if L["lam"] - grps[-1][-1]["lam"] <= link:
            grps[-1].append(L)
        else:
            grps.append([L])
    return grps


def _mg_eval(x, sig, amps, lams_arr):
    dx = x[:, None] - lams_arr[None, :]
    G = np.exp(-0.5 * (dx / sig) ** 2)
    return G @ amps


def _mg_jac(x, sig, amps, lams_arr):
    dx = x[:, None] - lams_arr[None, :]
    G = np.exp(-0.5 * (dx / sig) ** 2)
    dsig = (G * ((dx * dx) / (sig ** 3))) @ amps
    return np.column_stack([dsig, G])


def fit_group(w, f, group, all_lams, mw_lams=(), pad=16.0, cont_shift=0.0):
    lams = [L["lam"] for L in group]
    lams_arr = np.asarray(lams, float)
    win = (w > lams_arr[0] - pad) & (w < lams_arr[-1] + pad)
    if win.sum() < 10:
        return None
    wl, fl = w[win], f[win]
    fk_base = np.ones_like(wl, bool)
    for lm in all_lams:
        fk_base &= np.abs(wl - lm) > 4.0
    fk = fk_base.copy()
    for lm_mw in mw_lams:
        # mask strong Milky Way z=0 lines that fall inside the host continuum flank
        if all(abs(lm_mw - mu) > 4.0 for mu in lams):
            fk &= np.abs(wl - lm_mw) > 3.5
    if fk.sum() < 5:
        fk = fk_base
    if fk.sum() < 4:
        return None
    cfit = np.polyval(np.polyfit(wl[fk], fl[fk], 1), wl)
    cont_rms = float(np.nanstd(fl[fk] - cfit[fk]))
    cont = cfit + cont_shift
    if np.nanmedian(cont) < 1e-20:
        return None
    absn = 1.0 - fl / cont
    n = len(lams)
    p0 = [1.4] + [float(np.clip(np.interp(mu, wl, absn), 0.02, 1.0)) for mu in lams]
    try:
        popt, _ = curve_fit(
            lambda x, sig, *a: _mg_eval(x, sig, np.asarray(a, float), lams_arr),
            wl, absn, p0=p0,
            jac=lambda x, sig, *a: _mg_jac(x, sig, np.asarray(a, float), lams_arr),
            bounds=([0.6] + [0.0] * n, [5.0] + [1.6] * n),
            ftol=1e-4, xtol=1e-4, maxfev=500,
        )
    except Exception:
        return None
    sig, amps = popt[0], np.array(popt[1:])
    return {"lams": lams, "sig": sig, "amps": amps, "cont": cont, "wl": wl, "win": win, "cont_rms": cont_rms,
            "ews": {round(mu, 3): a * sig * np.sqrt(2 * np.pi) for mu, a in zip(lams, amps)}}


def deblend_ews(w, f, e, inr, mw_lams=(), n_mc=150, seed=42, link=12.0, return_fits=False, min_fe_cand=0):
    all_lams = [L["lam"] for L in inr]
    rng = np.random.default_rng(seed)
    have_e = np.any(np.isfinite(e)) and np.any(np.asarray(e) > 0)
    out = {}
    cerr = {}
    fits = {}
    grps = group_lines(inr, link)
    for gi, g in enumerate(grps):
        fits[gi] = fit_group(w, f, g, all_lams, mw_lams=mw_lams)
    if min_fe_cand > 0:
        n_cand = sum(
            1 for gi, g in enumerate(grps) if fits[gi] is not None
            for L in g if L["ion"] == "Fe II" and fits[gi]["ews"].get(round(L["lam"], 3), 0.0) > 0.02
        )
        if n_cand < min_fe_cand:
            for L in inr:
                k = round(L["lam"], 3)
                out[k] = (np.nan, np.nan, np.nan); cerr[k] = np.nan
            return (out, cerr, fits) if return_fits else (out, cerr)
    for gi, g in enumerate(grps):
        fit = fits[gi]
        if fit is None:
            for L in g:
                out[round(L["lam"], 3)] = (np.nan, np.nan, np.nan); cerr[round(L["lam"], 3)] = np.nan
            continue
        if have_e:
            en = np.where(np.isfinite(e) & (e > 0), e, 0.0)
        else:
            wl, cont, win = fit["wl"], fit["cont"], fit["win"]
            fk = np.ones_like(wl, bool)
            for lm in all_lams:
                fk &= np.abs(wl - lm) > 4.0
            en = np.full_like(f, np.nanstd((f[win] - cont)[fk]) or np.nanmedian(np.abs(f[win])))
        rms = fit.get("cont_rms", 0.0)
        fhi = fit_group(w, f, g, all_lams, mw_lams=mw_lams, cont_shift=+rms / 3.0) if rms > 0 else None
        flo = fit_group(w, f, g, all_lams, mw_lams=mw_lams, cont_shift=-rms / 3.0) if rms > 0 else None
        draws = {round(L["lam"], 3): [] for L in g}
        for _ in range(n_mc):
            fm = fit_group(w, f + rng.normal(0.0, en), g, all_lams, mw_lams=mw_lams)
            if fm is None:
                continue
            for lm, val in fm["ews"].items():
                if lm in draws:
                    draws[lm].append(val)
        for L in g:
            k = round(L["lam"], 3)
            arr = np.array(draws[k])
            if len(arr) >= 20:
                med = np.median(arr)
                out[k] = (fit["ews"][k], med - np.percentile(arr, 16), np.percentile(arr, 84) - med)
            else:
                out[k] = (fit["ews"].get(k, np.nan), np.nan, np.nan)
            vals = [fit["ews"].get(k)] + ([fhi["ews"].get(k)] if fhi else []) + ([flo["ews"].get(k)] if flo else [])
            vals = [v for v in vals if v is not None and np.isfinite(v)]
            cerr[k] = 0.5 * (max(vals) - min(vals)) if len(vals) > 1 else 0.0
    if return_fits:
        return out, cerr, fits
    return out, cerr


_ltau = np.linspace(-4.0, 6.0, 600)
_Fint = np.array([quad(lambda x, t=10.0 ** lt: 1.0 - np.exp(-t * np.exp(-x * x)), 0, 20)[0] for lt in _ltau])


def cog_F(tau0):
    return np.interp(np.log10(np.clip(tau0, 1e-4, 1e6)), _ltau, _Fint)


def red_ew(N, f, lam, b):
    return (2.0 * b / C_KMS) * cog_F(TAU_K * N * f * lam / b)


def collect(inr, deb, ion=None, snr_min=2.0, cerr=None):
    lam, fo, y, ye = [], [], [], []
    for L in inr:
        if ion and L["ion"] != ion:
            continue
        ew, lo, hi = deb[round(L["lam"], 3)]
        if not np.isfinite(ew) or ew <= 0.02 or not (hi > 0):
            continue
        err = 0.5 * (lo + hi)
        if cerr is not None:
            err = float(np.hypot(err, cerr.get(round(L["lam"], 3), 0.0) or 0.0))
        if err > 0 and ew / err < snr_min:
            continue
        lam.append(L["lam"]); fo.append(L["f"]); y.append(ew / L["lam"]); ye.append(err / L["lam"])
    return map(np.array, (lam, fo, y, ye))


def fit_b_N(lam, fo, y, ye, b0=60.0, logN0=14.5):
    def resid(p):
        pred = red_ew(10.0 ** p[1], fo, lam, p[0])
        return (np.log10(y) - np.log10(np.clip(pred, 1e-30, None))) / (ye / (y * np.log(10)) + 1e-3)
    return least_squares(resid, [b0, logN0], bounds=([5, 10], [300, 20]), max_nfev=5000).x


def fit_N(lam, fo, y, ye, b, logN0=14.0):
    # error-weighted logN fit matching fit_b_N weighting
    def resid(p):
        pred = red_ew(10.0 ** p[0], fo, lam, b)
        return (np.log10(y) - np.log10(np.clip(pred, 1e-30, None))) / (ye / (y * np.log(10)) + 1e-3)
    return float(least_squares(resid, [logN0], bounds=([9], [20.5]), max_nfev=3000).x[0])


def _total_ew_err(inr, deb, cerr, ion):
    return collect(inr, deb, ion=ion, cerr=cerr)


def _bN_mc(inr, deb, cerr, n=80, seed=1):
    lam, fo, y, ye = _total_ew_err(inr, deb, cerr, "Fe II")
    if len(lam) < 3:
        return np.nan, np.nan
    rng = np.random.default_rng(seed); bs, Ns = [], []
    for _ in range(n):
        yp = np.clip(y + rng.normal(0, ye), 1e-12, None)
        bb, NN = fit_b_N(lam, fo, yp, ye)
        bs.append(bb); Ns.append(NN)
    return float(np.std(bs, ddof=1)), float(np.std(Ns, ddof=1))


def _N_mc(inr, deb, cerr, ion, b, b_err=0.0, n=80, seed=2):
    lam, fo, y, ye = _total_ew_err(inr, deb, cerr, ion)
    if len(lam) == 0:
        return np.nan
    rng = np.random.default_rng(seed); Ns = []
    be = float(b_err) if (b_err is not None and np.isfinite(b_err) and b_err > 0) else 0.0
    for _ in range(n):
        yp = np.clip(y + rng.normal(0, ye), 1e-12, None)
        bd = float(np.clip(rng.normal(b, be), 8.0, 250.0)) if be > 0 else b
        Ns.append(fit_N(lam, fo, yp, ye, bd))
    return float(np.std(Ns, ddof=1))


def analyze(w, f, e, ism, z=0.0, n_mc=150, clean_spikes=True):
    ok = np.isfinite(f) & (f > 0)
    w, f, e = w[ok], f[ok], e[ok]
    if clean_spikes and len(f) > 10:
        f = _despike_up(f)
    inr = lines_in(ism, w)
    if len(inr) < 4:
        return None
    mw_lams = [L["lam"] / (1.0 + z) for L in ism if L["f"] >= 0.05] if z > 0.0012 else []
    deb, cerr, fits = deblend_ews(w, f, e, inr, mw_lams=mw_lams, n_mc=n_mc, return_fits=True, min_fe_cand=3)
    fl, ff, fy, fye = collect(inr, deb, ion="Fe II", cerr=cerr)
    if len(fl) < 3:
        return None
    b, logN_fe = fit_b_N(fl, ff, fy, fye)
    if not (8.0 < b < 250.0) or not (13.0 < logN_fe < 17.5):
        return None
    fe_snr = float(np.median(fy / fye)) if len(fy) else np.nan
    anchored = bool(np.min(TAU_K * 10.0 ** logN_fe * ff * fl / b) < ANCHOR_TAU)
    b_err, logN_fe_err = _bN_mc(inr, deb, cerr)
    Ncol = {}
    for ion in sorted(set(L["ion"] for L in inr)):
        lam, fo, y, ye = collect(inr, deb, ion=ion, cerr=cerr)
        if len(lam) == 0:
            continue
        if ion == "Fe II":
            ln, ln_err = float(logN_fe), float(logN_fe_err)
            is_limit = not anchored
        else:
            ln = fit_N(lam, fo, y, ye, b)
            tau_min = float(np.min(TAU_K * (10.0 ** ln) * fo * lam / b))
            is_limit = tau_min > 5.0
            if is_limit:
                # prevent flat/damped-branch runaway (e.g. Mg II jumping to 20.5); report conservative
                # tau0=5 saturation knee or linear lower bound strictly as '>' with blank 2-sided error.
                ln_lin = float(np.max(np.log10(np.clip(y / (LIN_K * fo * lam), 1e9, None))))
                ln_tau5 = float(np.log10(5.0 * b / (TAU_K * np.min(fo * lam))))
                ln = min(ln, max(ln_lin, ln_tau5))
                ln_err = np.nan
            else:
                ln_err = _N_mc(inr, deb, cerr, ion, b, b_err=b_err)
        Ncol[ion] = (ln, len(lam), is_limit, ln_err)
    return {"inr": inr, "deb": deb, "cerr": cerr, "fits": fits, "w_used": w, "f_used": f,
            "b": b, "b_err": b_err, "logN_fe": logN_fe, "logN_fe_err": logN_fe_err,
            "Ncol": Ncol, "n_fe": len(fl), "fe_snr": fe_snr, "anchored": anchored}


def _write_diag(sn, grating, ph, w, f, inr, deb, b, logN_fe, Ncol, outdir, fits=None, cerr=None):
    all_lams = [L["lam"] for L in inr]
    grps = group_lines(inr)
    n_grp = len(grps)
    ncols = min(n_grp, 4); nrows = (n_grp + ncols - 1) // ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(4 * ncols, 3 * nrows), squeeze=False)
    for gi, g in enumerate(grps):
        ax = axes[gi // ncols][gi % ncols]
        fit = fits.get(gi) if fits is not None else fit_group(w, f, g, all_lams)
        lams = [L["lam"] for L in g]
        lo, hi = min(lams) - 16, max(lams) + 16
        sel = (w > lo) & (w < hi)
        ax.plot(w[sel], f[sel] * 1e15, color="0.35", lw=0.9)
        if fit is not None:
            ax.plot(fit["wl"], fit["cont"] * 1e15, color="crimson", lw=1.2, ls="--")
        ylo_p, yhi_p = ax.get_ylim()
        yrng = max(yhi_p - ylo_p, 1e-6)
        ax.set_ylim(ylo_p, yhi_p + 0.42 * yrng)
        y_top = yhi_p + 0.39 * yrng
        g_sorted = sorted(g, key=lambda item: item["lam"])
        x_pos = [L["lam"] for L in g_sorted]
        # stagger close pairs (< 2.5 A apart, e.g. Cr II 2062.2 & Zn II 2062.7) so vertical labels never overprint
        for idx_l in range(len(x_pos) - 1):
            if x_pos[idx_l + 1] - x_pos[idx_l] < 2.5:
                mid_x = 0.5 * (x_pos[idx_l] + x_pos[idx_l + 1])
                x_pos[idx_l] = mid_x - 1.35
                x_pos[idx_l + 1] = mid_x + 1.35
        for L, xp in zip(g_sorted, x_pos):
            k = round(L["lam"], 3)
            ew, elo, ehi = deb.get(k, (np.nan, np.nan, np.nan))
            err = 0.5 * (elo + ehi) if np.isfinite(elo) else np.nan
            if cerr is not None and np.isfinite(err):
                err = float(np.hypot(err, cerr.get(k, 0.0) or 0.0))
            det = np.isfinite(ew) and err > 0 and ew / err >= 2.0
            col = "steelblue" if det else "0.55"
            ax.axvline(L["lam"], color=col, lw=0.8, ls=":")
            lab = f"{L['ion']} {L['lam']:.1f}"
            if np.isfinite(ew):
                lab += f" ({ew*1e3:.0f}+-{err*1e3:.0f}mA)" + ("" if det else " n.d.")
            ax.text(xp, y_top, lab, fontsize=5.6, ha="center", va="top", rotation=90, color=col,
                    bbox=dict(boxstyle="round,pad=0.08", fc="white", ec="none", alpha=0.72))
        ax.set_xlabel("rest wvl (A)", fontsize=7); ax.set_ylabel("flux (1e-15)", fontsize=7)
        ax.tick_params(labelsize=6)
    for gi in range(n_grp, nrows * ncols):
        axes[gi // ncols][gi % ncols].set_visible(False)
    fig.suptitle(f"{sn}  {grating}  day{ph:.0f}  - continuum fits per line group", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f"{sn}_{grating}_day{ph:.0f}_cont.png"), dpi=110)
    plt.close(fig)

    lam_fe, fo_fe, y_fe, ye_fe = collect(inr, deb, ion="Fe II", cerr=cerr)
    if len(lam_fe) < 2:
        return
    cog_x = np.logspace(-3, 4, 400)
    fig, ax = plt.subplots(figsize=(5.5, 4.2))
    ax.loglog(cog_x, 2 * b / C_KMS * np.array([cog_F(t) for t in cog_x]), color="0.6", lw=1.3, label="theory")
    ion_colors = {"Fe II": "steelblue", "Mg II": "darkorange", "Cr II": "green",
                  "Zn II": "purple", "Mn II": "crimson"}
    for ion in sorted(set(L["ion"] for L in inr)):
        lm, fo, y, ye = collect(inr, deb, ion=ion, cerr=cerr)
        if len(lm) == 0:
            continue
        is_lim = bool(Ncol[ion][2]) if (ion in Ncol and len(Ncol[ion]) > 2) else False
        ax.errorbar(TAU_K * 10 ** (Ncol[ion][0] if ion in Ncol else logN_fe) * fo * lm / b,
                    y, yerr=[ye, ye], fmt=">" if is_lim else "o", ms=5, capsize=3,
                    color=ion_colors.get(ion, "gray"), label=ion + (" (lim)" if is_lim else ""))
    ax.set_xlabel(r"optical depth $\tau_0$"); ax.set_ylabel(r"$W/\lambda$")
    ax.grid(True, which="major", alpha=0.45, lw=0.7)
    ax.grid(True, which="minor", alpha=0.2, lw=0.4)
    ax.set_title(f"{sn}  {grating}  day{ph:.0f}  b={b:.0f}  logN(FeII)={logN_fe:.2f}", fontsize=8)
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f"{sn}_{grating}_day{ph:.0f}_cog.png"), dpi=110)
    plt.close(fig)


def phase_of(path, cat=None):
    return phase_of_path(path, cat)


def _write_ism_csv(sn, g, ph, r, ismdir, cat=None, curated_sns=None):
    cat = cat if cat is not None else load_catalog()
    curated_sns = curated_sns if curated_sns is not None else load_curated_sns()
    elig, reason = adopt_eligible(sn, bool(r["anchored"]), r["fe_snr"], r["b"], r["b_err"],
                                  r["logN_fe"], r["logN_fe_err"], cat, curated_sns)
    with open(os.path.join(ismdir, f"{sn}_{g}_day{ph:.0f}_cog.csv"), "w", newline="") as fh:
        wri = csv.writer(fh); wri.writerow(["ion", "logN", "logN_err", "n_lines", "limit", "adopted_eligible", "exclude_reason"])
        for ion, (ln, nl, lim, lnerr) in r["Ncol"].items():
            ec = ("yes" if elig else "no") if ion == "Fe II" else ""
            rc = ("" if elig else reason) if ion == "Fe II" else ""
            wri.writerow([ion, f"{ln:.3f}", f"{lnerr:.3f}" if np.isfinite(lnerr) else "", nl, ">" if lim else "", ec, rc])
        hi = _nhi_map().get(sn.upper())
        if hi:
            hi_err = f"{hi[1]:.3f}" if len(hi) > 1 and np.isfinite(hi[1]) else ""
            wri.writerow(["H I", f"{hi[0]:.3f}", hi_err, "", "", "", ""])
    deb, cerr, b = r["deb"], r["cerr"], r["b"]
    ioncol = {ion: v[0] for ion, v in r["Ncol"].items()}
    with open(os.path.join(ismdir, f"{sn}_{g}_day{ph:.0f}_lines.csv"), "w", newline="") as fh:
        wri = csv.writer(fh)
        wri.writerow(["ion", "lam", "f", "EW_A", "EW_err_mc", "EW_err_cont", "EW_err_tot", "detected", "tau0", "saturated"])
        for L in sorted(r["inr"], key=lambda L: L["lam"]):
            k = round(L["lam"], 3)
            ew, lo, hi = deb.get(k, (np.nan, np.nan, np.nan))
            mc = 0.5 * (lo + hi) if np.isfinite(lo) else np.nan
            ce = cerr.get(k, np.nan)
            tot = np.hypot(mc, ce) if (np.isfinite(mc) and np.isfinite(ce)) else (mc if np.isfinite(mc) else ce)
            det = bool(np.isfinite(ew) and np.isfinite(tot) and tot > 0 and ew / tot >= 2.0)
            ln = ioncol.get(L["ion"], r["logN_fe"])
            tau0 = TAU_K * 10 ** ln * L["f"] * L["lam"] / b
            wri.writerow([L["ion"], f"{L['lam']:.3f}", f"{L['f']:.4f}",
                          f"{ew:.4f}" if np.isfinite(ew) else "", f"{mc:.4f}" if np.isfinite(mc) else "",
                          f"{ce:.4f}" if np.isfinite(ce) else "", f"{tot:.4f}" if np.isfinite(tot) else "",
                          "yes" if det else "no", f"{tau0:.2f}", "yes" if tau0 > 5 else "no"])


def finalize_and_write(summ, cat):
    curated_sns = load_curated_sns()
    nhi_map = load_nhi()
    new_cols = ["logN_FeII_adopted", "logN_FeII_adopted_err", "b_adopted", "n_epochs_adopted",
                "logN_HI", "logN_HI_err", "logN_HI_src", "FeH_gas"]
    gated = {}
    for row in summ:
        sn = row["sn"]
        elig, _ = adopt_eligible(sn, row["anchored"] == "yes", row["fe_snr"], row["b"],
                                 row["b_err"], row["logN_FeII"], row["logN_FeII_err"], cat, curated_sns)
        if elig:
            gated.setdefault(sn, []).append(row)
    for row in summ:
        row["adopted"] = ""
        for c in new_cols:
            row[c] = ""
    for sn, rows in gated.items():
        rep = max(rows, key=lambda r: r["fe_snr"])
        logNs = [r["logN_FeII"] for r in rows]; bs = [r["b"] for r in rows]; n = len(rows)
        if n >= 2:
            mean = float(np.mean(logNs)); bmean = float(np.mean(bs))
            scat = float(np.std(logNs, ddof=1)) if n >= 3 else abs(logNs[0] - logNs[1]) / 2.0
            err_floor = float(np.sqrt(np.sum([float(r["logN_FeII_err"]) ** 2 for r in rows])) / n)
            scat = max(scat, err_floor)
            rep["adopted"] = f"mean({n})"
        else:
            mean, bmean, scat = logNs[0], bs[0], float(rep["logN_FeII_err"]); rep["adopted"] = "yes"
        rep["logN_FeII_adopted"] = round(mean, 3)
        rep["logN_FeII_adopted_err"] = round(scat, 3)
        rep["b_adopted"] = round(bmean, 1)
        rep["n_epochs_adopted"] = n
        hi = nhi_map.get(sn.upper())
        if hi:
            rep["logN_HI"] = round(hi[0], 3)
            rep["logN_HI_err"] = round(hi[1], 3) if np.isfinite(hi[1]) else ""
            rep["logN_HI_src"] = hi[2]   # fixed tuple-index swap: hi = (logn, err, source)
            rep["FeH_gas"] = round(mean - hi[0] - FEH_SOLAR, 2)
    with open(ISM_SUMMARY, "w", newline="") as fh:
        wri = csv.DictWriter(fh, restval="", fieldnames=["sn", "grating", "phase", "z", "b", "b_err",
            "logN_FeII", "logN_FeII_err", "n_fe", "fe_snr", "anchored", "adopted"] + new_cols)
        wri.writeheader()
        for row in summ:
            wri.writerow(row)


def _load_summ_csv():
    rows = []
    with open(ISM_SUMMARY) as fh:
        for r in csv.DictReader(fh):
            for k in ("z", "b", "logN_FeII", "fe_snr", "phase"):
                r[k] = float(r[k])
            r["n_fe"] = int(r["n_fe"])
            for k in ("b_err", "logN_FeII_err"):
                r[k] = float(r[k]) if r.get(k) not in ("", None) else ""
            rows.append({k: r[k] for k in ("sn", "grating", "phase", "z", "b", "b_err", "logN_FeII",
                                            "logN_FeII_err", "n_fe", "fe_snr", "anchored")})
    return rows


def run_catalog(n_mc=150, min_fe=3):
    cat = load_catalog()
    ism = load_lines()
    curated_sns = load_curated_sns()
    summ = []
    sne = sorted(d for d in os.listdir(OUT) if os.path.isdir(os.path.join(OUT, d)) and d.upper() in cat)
    for sn in sne:
        z = float(cat[sn.upper()]["z"])
        ismdir = os.path.join(OUT, sn, "absorption")
        for old in glob.glob(os.path.join(ismdir, f"{sn}_*_day*_cog.csv")) + \
                   glob.glob(os.path.join(ismdir, f"{sn}_*_day*_lines.csv")) + \
                   glob.glob(os.path.join(ismdir, f"{sn}_*_day*_cog.png")) + \
                   glob.glob(os.path.join(ismdir, f"{sn}_*_day*_cont.png")):
            os.remove(old)
        prods = []
        for g in NUV_GRATINGS:
            prods += glob.glob(f"{OUT}/{sn}/**/{g}/{sn}_*_{g}_native.txt", recursive=True)
        for p in sorted(set(prods)):
            g = next((g for g in NUV_GRATINGS if f"_{g}_native" in p), "?")
            mc_use = 20 if sn.upper() in ADOPT_RESOLVED_SNR else n_mc
            try:
                r = analyze(*load_spec(p, z), ism, z=z, n_mc=mc_use)
            except Exception as ex:
                print(f"  {sn} {os.path.basename(p)}: {ex}")
                continue
            if r is None:
                continue
            ph = phase_of(p, cat)
            os.makedirs(ismdir, exist_ok=True)
            _write_ism_csv(sn, g, ph, r, ismdir, cat, curated_sns)
            try:
                _write_diag(sn, g, ph, r["w_used"], r["f_used"], r["inr"], r["deb"], r["b"],
                            r["logN_fe"], r["Ncol"], ismdir, r["fits"], cerr=r["cerr"])
            except Exception as ex:
                print(f"  WARNING diag {sn} {g} day{ph:.0f}: {ex}")
            summ.append({"sn": sn, "grating": g, "phase": ph, "z": z, "b": round(r["b"], 1),
                         "b_err": round(r["b_err"], 1) if np.isfinite(r["b_err"]) else "",
                         "logN_FeII": round(r["logN_fe"], 3),
                         "logN_FeII_err": round(r["logN_fe_err"], 3) if np.isfinite(r["logN_fe_err"]) else "",
                         "n_fe": r["n_fe"], "fe_snr": round(r["fe_snr"], 1), "anchored": "yes" if r["anchored"] else "no"})
            print(f"  {sn:14} {g:7} day{ph:6.1f}  b={r['b']:5.1f}  logN(FeII)={r['logN_fe']:.2f}  feSNR={r['fe_snr']:.1f}  anchored={r['anchored']}")
    finalize_and_write(summ, cat)
    print(f"\n{len(summ)} epochs measured -> {ISM_SUMMARY}")
    return summ


def _nuv_feii_lookup():
    m = {}; best = {}
    if not os.path.exists(ISM_SUMMARY):
        return m
    with open(ISM_SUMMARY) as fh:
        for r in csv.DictReader(fh):
            sn = r["sn"].upper()
            if r.get("logN_FeII_adopted") not in ("", None):
                le = r.get("logN_FeII_adopted_err")
                m[sn] = (float(r["logN_FeII_adopted"]), float(le) if le not in ("", None) else np.nan, r.get("adopted") or "adopted")
            else:
                try:
                    fs = float(r["fe_snr"])
                except (ValueError, KeyError, TypeError):
                    continue
                if sn not in best or fs > best[sn][0]:
                    le = r.get("logN_FeII_err")
                    best[sn] = (fs, float(r["logN_FeII"]), float(le) if le not in ("", None) else np.nan)
    for sn, (fs, ln, le) in best.items():
        m.setdefault(sn, (ln, le, "single-epoch NUV"))
    return m


def _fuv_diag_plot(sn, g, ph, res, outdir):
    items = sorted(res.items(), key=lambda kv: kv[0][1])
    n = len(items)
    if n == 0:
        return None
    ncol = min(3, n); nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.6 * ncol, 2.4 * nrow), squeeze=False)
    for ax, ((ion, lam), d) in zip(axes.ravel(), items):
        v_p = d.get("v_plot", d["v"])
        norm_p = d.get("norm_plot", d["f"] / np.where(d["cont"] > 0, d["cont"], np.nan))
        v_lo, v_hi = d.get("v_bounds", (-150.0, 150.0))
        ax.axhline(1.0, color="0.6", ls=":", lw=0.8); ax.axvline(0.0, color="0.6", ls=":", lw=0.8)
        ax.plot(v_p, norm_p, "k", lw=0.85, drawstyle="steps-mid")
        ax.axvspan(v_lo, v_hi, color="gold", alpha=0.14)
        tag = d["flag"] or "="
        ln_str = f"{tag}logN={d['logN']:.2f}" if np.isfinite(d["logN"]) else "emis_contam"
        ax.set_title(f"{ion} {lam:.1f}  {ln_str} ({d['status']}, {d['sig']:.0f}$\\sigma$)", fontsize=6.6)
        ax.set_xlim(-400, 400); ax.set_ylim(-0.1, 1.6)
        ax.set_xlabel(r"$v$ [km s$^{-1}$]", fontsize=7); ax.set_ylabel(r"$I/I_0$", fontsize=7)
        ax.tick_params(labelsize=6)
    for ax in axes.ravel()[n:]:
        ax.set_visible(False)
    fig.suptitle(f"{sn} {g} d{ph:.0f} FUV AOD", fontsize=9)
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"{sn}_{g}_day{ph:.0f}_aod.png")
    fig.tight_layout(); fig.savefig(out, dpi=110); plt.close(fig)
    return out


def run_fuv(vwin=150.0):
    # clean stale *_fuv_aod.json and *_aod.* files first so orphan files (e.g. TESS-SN) never persist
    for old_f in glob.glob(os.path.join(OUT, "*", "*_fuv_aod.json")) + \
                 glob.glob(os.path.join(OUT, "*", "absorption", "*_aod.csv")) + \
                 glob.glob(os.path.join(OUT, "*", "absorption", "*_aod.png")):
        try:
            os.remove(old_f)
        except OSError:
            pass

    cat = load_catalog()
    fuv_lines = load_fuv_lines()
    nuv_fe = _nuv_feii_lookup()
    sne = sorted(d for d in os.listdir(OUT) if os.path.isdir(os.path.join(OUT, d)) and d.upper() in cat)
    rows = []
    for sn in sne:
        z = float(cat[sn.upper()]["z"])
        prods = []
        for g in FUV_GRATINGS:
            prods += glob.glob(f"{OUT}/{sn}/**/{g}/{sn}_*_{g}_native.txt", recursive=True)
        sn_epochs = []
        for p in sorted(set(prods)):
            g = next((g for g in FUV_GRATINGS if f"_{g}_native" in p), "?")
            try:
                res = analyze_fuv(*load_spec(p, z), fuv_lines, z=z, vwin=vwin)
            except Exception as ex:
                print(f"  {sn} {os.path.basename(p)}: {ex}")
                continue
            if not res:
                continue
            ph = phase_of(p, cat)
            ismdir = os.path.join(OUT, sn, "absorption")
            os.makedirs(ismdir, exist_ok=True)
            with open(os.path.join(ismdir, f"{sn}_{g}_day{ph:.0f}_aod.csv"), "w", newline="") as fh:
                wri = csv.writer(fh); wri.writerow(["ion", "lam", "logN", "logN_err", "status", "flag", "sig", "blend", "tau_int", "npix"])
                for (ion, lam), d in sorted(res.items(), key=lambda kv: kv[0][1]):
                    wri.writerow([ion, f"{lam:.3f}", f"{d['logN']:.3f}" if np.isfinite(d["logN"]) else "",
                                  f"{d['logN_err']:.3f}" if np.isfinite(d["logN_err"]) else "", d["status"], d["flag"],
                                  f"{d['sig']:.1f}", "yes" if d["blend"] else "", f"{d['tau_int']:.2f}", d["npix"]])
            png = _fuv_diag_plot(sn, g, ph, res, ismdir)
            jlines = [{"ion": ion, "lam": round(lam, 3),
                       "logN_aod": round(d["logN"], 3) if np.isfinite(d["logN"]) else None,
                       "logN_aod_err": round(d["logN_err"], 3) if np.isfinite(d["logN_err"]) else None,
                       "status": d["status"], "flag": d["flag"], "sig": round(d["sig"], 1),
                       "blend": bool(d["blend"])} for (ion, lam), d in sorted(res.items(), key=lambda kv: kv[0][1])]
            ep_rec = {"grating": g, "phase": round(ph, 1), "lines": jlines}
            if png:
                ep_rec["diag_plot"] = os.path.relpath(png, OUT).replace("\\", "/")
            sn_epochs.append(ep_rec)

            for (ion, lam), d in sorted(res.items(), key=lambda kv: kv[0][1]):
                rows.append({"sn": sn, "grating": g, "phase": round(ph, 1), "ion": ion, "lam": round(lam, 3),
                             "logN_aod": round(d["logN"], 3) if np.isfinite(d["logN"]) else "",
                             "logN_aod_err": round(d["logN_err"], 3) if np.isfinite(d["logN_err"]) else "",
                             "status": d["status"], "flag": d["flag"], "sig": round(d["sig"], 1),
                             "blend": "yes" if d["blend"] else "", "npix": d["npix"]})
            fe = res.get(("Fe II", 1608.451))
            if fe is not None and np.isfinite(fe["logN"]):
                nu = nuv_fe.get(sn.upper())
                tag = (f" | NUV(FeII)={nu[0]:.2f}+-{nu[1]:.2f} [{nu[2]}] d={fe['logN']-nu[0]:+.2f}") if nu else " | NUV=n/a"
                print(f"  {sn:14} {g:6} day{ph:6.1f}  FeII1608 {fe['flag'] or '='}{fe['logN']:5.2f} ({fe['status']}, sig={fe['sig']:.1f}){tag}")
            else:
                det = sum(1 for d in res.values() if d["status"] == "detected")
                print(f"  {sn:14} {g:6} day{ph:6.1f}  {len(res)} FUV lines ({det} detected)")

        # write ONE complete per-SN JSON preserving ALL gratings and epochs (fixes 82.5% loop-overwrite bug!)
        if sn_epochs:
            jrec = {
                "sn": sn.upper(),
                "generated": datetime.date.today().isoformat(),
                "method": "apparent optical depth (Savage&Sembach 1991), host rest frame, neighbor-deblended flanks",
                "n_spectra": len(sn_epochs),
                "epochs": sn_epochs,
                # preserve top-level convenience fields from highest-coverage spectrum
                "grating": sn_epochs[0]["grating"],
                "phase": sn_epochs[0]["phase"],
                "lines": [ln for ep in sn_epochs for ln in ep["lines"]],
            }
            with open(os.path.join(OUT, sn, f"{sn}_fuv_aod.json"), "w") as fh:
                json.dump(jrec, fh, indent=2)

    with open(FUV_SUMMARY, "w", newline="") as fh:
        wri = csv.DictWriter(fh, fieldnames=["sn", "grating", "phase", "ion", "lam", "logN_aod", "logN_aod_err",
                                             "status", "flag", "sig", "blend", "npix"])
        wri.writeheader()
        for r in rows:
            wri.writerow(r)
    ndet = sum(1 for r in rows if r["status"] == "detected")
    print(f"\n{len(rows)} FUV AOD line-columns ({ndet} detected, rest upper/lower/emission_contam) -> {FUV_SUMMARY}")
    return rows


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--nmc", type=int, default=150)
    ap.add_argument("--min-fe", type=int, default=3)
    ap.add_argument("--sn", default=None)
    ap.add_argument("--finalize", action="store_true")
    ap.add_argument("--update-hi", action="store_true", dest="update_hi")
    ap.add_argument("--fuv", action="store_true")
    a = ap.parse_args()
    if a.finalize:
        finalize_and_write(_load_summ_csv(), load_catalog())
        print(f"re-finalized -> {ISM_SUMMARY}")
    elif a.update_hi:
        nhi = load_nhi()
        n_updated = 0
        for sn_dir in sorted(os.listdir(OUT)):
            absdir = os.path.join(OUT, sn_dir, "absorption")
            if not os.path.isdir(absdir):
                continue
            hi = nhi.get(sn_dir.upper())
            for cog_path in sorted(glob.glob(os.path.join(absdir, f"{sn_dir}_*_cog.csv"))):
                rows = []
                with open(cog_path, newline="") as fh:
                    for row in csv.reader(fh):
                        if row and row[0] == "H I":
                            continue
                        rows.append(row)
                if hi:
                    hi_err = f"{hi[1]:.3f}" if np.isfinite(hi[1]) else ""
                    rows.append(["H I", f"{hi[0]:.3f}", hi_err, "", "", "", ""])
                with open(cog_path, "w", newline="") as fh:
                    csv.writer(fh).writerows(rows)
                n_updated += 1
        print(f"H I rows synchronized in {n_updated} *_cog.csv files")
    elif a.fuv:
        run_fuv()
    elif a.sn:
        cat = load_catalog(); ism = load_lines(); z = float(cat[a.sn.upper()]["z"]); curated_sns = load_curated_sns()
        ismdir = os.path.join(OUT, a.sn, "absorption")
        for old in glob.glob(os.path.join(ismdir, f"{a.sn}_*_day*_cog.csv")) + \
                   glob.glob(os.path.join(ismdir, f"{a.sn}_*_day*_lines.csv")) + \
                   glob.glob(os.path.join(ismdir, f"{a.sn}_*_day*_cog.png")) + \
                   glob.glob(os.path.join(ismdir, f"{a.sn}_*_day*_cont.png")):
            os.remove(old)
        for g in NUV_GRATINGS:
            for p in sorted(glob.glob(f"{OUT}/{a.sn}/**/{g}/{a.sn}_*_{g}_native.txt", recursive=True)):
                r = analyze(*load_spec(p, z), ism, z=z, n_mc=a.nmc)
                if r:
                    ph = phase_of(p, cat)
                    print(f"{a.sn} {g} day{ph:.0f}: b={r['b']:.1f} logN(FeII)={r['logN_fe']:.2f} feSNR={r['fe_snr']:.1f}")
                    os.makedirs(ismdir, exist_ok=True)
                    _write_ism_csv(a.sn, g, ph, r, ismdir, cat, curated_sns)
                    try:
                        _write_diag(a.sn, g, ph, r["w_used"], r["f_used"], r["inr"], r["deb"], r["b"],
                                    r["logN_fe"], r["Ncol"], ismdir, r["fits"], cerr=r["cerr"])
                    except Exception as ex:
                        print(f"  WARNING diag {g} day{ph:.0f}: {ex}")
    else:
        run_catalog(n_mc=a.nmc, min_fe=a.min_fe)
