#!/usr/bin/env python3
# per-source EMISSION products for the public repo (Mg II 2796.35/2803.53 + Lya 1215.67 line flux & shell kinematics).
# key methodology:
# - Mg II velocity zero-point: 2796.352 A (NIST vacuum blue component, matching Bostroem+2026 first-line convention).
# - Primary flux `flux`: direct un-notched continuum-subtracted integral over vline; secondary `flux_ism_mg2` bridges
#   only the deterministic MW [2796.35/(1+z)-dlam, 2803.53/(1+z)+dlam] U Host [2796.35-dlam, 2803.53+dlam] LSF footprint.
# - P-Cygni check runs BEFORE any ISM mask, using curvature-invariant Stoehr+2008 DER_SNR pixel noise.
# - `_flux_syst` varies line boundaries, continuum flanks, smoothing, AND polynomial degree (deg vs deg+1) with z=z.
# - Dedicated `flux_err_ext` propagates MW+host E(B-V) and FUV extinction-law shape uncertainty separately from `flux_err`.
# - Hybrid primary CDS velocity `v_cds_primary`: adopts `v_blue_wall` (steep-wall tangent footpoint anchored on the
#   v < +500 km/s approaching horn; +31 km/s / -1.3% Mdot bias across 199 DJB26 CMFGEN models) at high S/N
#   (`peak_snr_res >= 12`), and falls back to shelf-gated `v_blue99` at low S/N (`6 <= peak_snr_res < 12`), where
#   cumulative integration suppresses derivative noise pull; both estimators and `e_scat_or_thick_flag` are shipped.
# - Explicit `csm_candidate` and `emission_origin` fields separate genuine CSM shells from Ia/Ib/c/SLSN-I/early-II photospheres.
# - Error-weighted, resolution-element-adjusted BIC (`N_eff = N / px_per_resel`) and two-screen `F_ismcorr >= F`.

import os, glob, csv, re, json, datetime, time
import numpy as np
from scipy.optimize import curve_fit
from scipy.signal import savgol_filter
from scipy.special import erf
import astropy.units as u
from astropy.io import fits
from dust_extinction.parameter_averages import F19
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import plotstyle; plotstyle.apply()


def _savefig(fig, path, dpi=110):
    for i in range(4):
        try:
            fig.savefig(path, dpi=dpi); return
        except OSError:
            if i == 3:
                raise
            time.sleep(0.4)


ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
from paths import OUT, CATALOG, EMISSION_SUMMARY as SUMMARY, LYA_NHI_SUMMARY, REFERENCE, host_ebv_map, host_rv_map, phase_of_path
import lya_nhi

C_KMS = 2.99792458e5
MG2 = 2796.352        # NIST vacuum blue component (3s 2S_1/2 - 3p 2P_3/2)
MG2_RED = 2803.531    # NIST vacuum red component  (3s 2S_1/2 - 3p 2P_1/2)
LYA = 1215.67
BOHLIN_K = 5.8e21

cat = {}
with open(CATALOG) as fh:
    for row in csv.DictReader(fh):
        cat[row["name"].upper()] = row


def _catf(sn, key):
    v = cat[sn.upper()].get(key)
    return float(v) if v not in (None, "") else 0.0


zof = lambda sn: _catf(sn, "z")
ebvof = lambda sn: _catf(sn, "ebv")

_HOST = host_ebv_map()
_HOST_RV = host_rv_map()
hostof = lambda sn: _HOST.get(sn.upper(), (0.0, None, None))[0]
hosterrof = lambda sn: _HOST.get(sn.upper(), (0.0, None, None))[1]
hostrvof = lambda sn: _HOST_RV.get(sn.upper(), 3.1)
hostrv_is_curated = lambda sn: sn.upper() in _HOST_RV
hostsrc = lambda sn: (_HOST.get(sn.upper()) or (0.0, None, "none (MW-only)"))[2] or "none (MW-only)"
tnstype = lambda sn: cat[sn.upper()].get("tns_type") or ""
classif_of = lambda sn: cat[sn.upper()].get("classification") or ""

_ISM_COLUMNS = os.path.join(REFERENCE, "ism_columns.csv")


def _build_nhi():
    m = {}
    if os.path.exists(LYA_NHI_SUMMARY):
        with open(LYA_NHI_SUMMARY) as fh:
            for r in csv.DictReader(fh):
                if str(r.get("ism_reliable", "True")).strip().lower() == "false":
                    continue
                try:
                    lN = float(r["logN_HI"])
                    er = float(r.get("logN_HI_err") or r.get("logN_HI_syst_vabs") or 0.3)
                except (ValueError, KeyError, TypeError):
                    continue
                m[r["sn"].upper()] = (lN, er, "lya_nhi_summary (automated two-screen damped-Lya fit)")
    with open(_ISM_COLUMNS) as fh:
        for row in csv.reader(fh):
            if len(row) < 4 or row[0].startswith("#") or row[1].strip() != "logN(HI)":
                continue
            try:
                lN = float(row[2]); er = float(row[3]) if row[3] else 0.2
            except ValueError:
                continue
            sn_k = row[0].strip().upper()
            note_s = (row[5] if len(row) > 5 else "").lower()
            if ("blend" in note_s or "total" in note_s) and zof(sn_k) > 0.0005:
                n_mw = BOHLIN_K * ebvof(sn_k)
                lN = float(np.log10(max(1e18, (10.0 ** lN) - n_mw)))
            m[sn_k] = (round(float(lN), 3), er, "ism_columns (curated)")
    return m


_NHI = _build_nhi()
nhiof = lambda sn: _NHI.get(sn.upper())

_F19_CACHE = {}


def _f19_for(rv):
    rv = round(float(np.clip(rv, 2.0, 6.0)), 2)
    if rv not in _F19_CACHE:
        _F19_CACHE[rv] = F19(Rv=rv)
    return _F19_CACHE[rv]


def _dered1(wave_A, ebv, rv=3.1):
    fac = np.ones_like(wave_A, float)
    if ebv > 0:
        law = _f19_for(rv)
        m = np.isfinite(wave_A) & (wave_A > 1150) & (wave_A < 33333)
        if m.any():
            fac[m] = 1.0 / law.extinguish(wave_A[m] * u.AA, Ebv=ebv)
    return fac


def deredden(wrest_A, z, mw_ebv, host_ebv=0.0, host_rv=3.1):
    return _dered1(wrest_A * (1.0 + z), mw_ebv, 3.1) * _dered1(wrest_A, host_ebv, host_rv)


def extinction_frac_err(lam0_A, z, mw_ebv, host_ebv, host_ebv_err=None, host_rv=3.1, rv_curated=False):
    # fractional flux uncertainty sigma_F_ext / F from MW E(B-V), host E(B-V), and unmeasured host R_V law shape.
    w_arr = np.array([float(lam0_A)])
    f_nom = float(deredden(w_arr, z, mw_ebv, host_ebv, host_rv)[0])
    if f_nom <= 0:
        return 0.0
    sig_mw = max(0.10 * mw_ebv, 0.005) if mw_ebv > 0 else 0.0
    sig_host = float(host_ebv_err) if (host_ebv_err is not None and np.isfinite(host_ebv_err) and host_ebv_err > 0) else (0.30 * host_ebv)
    df_mw = abs(float(deredden(w_arr, z, mw_ebv + sig_mw, host_ebv, host_rv)[0]) - f_nom) / f_nom if sig_mw > 0 else 0.0
    df_host = abs(float(deredden(w_arr, z, mw_ebv, host_ebv + sig_host, host_rv)[0]) - f_nom) / f_nom if sig_host > 0 else 0.0
    df_rv = 0.0
    if host_ebv > 0 and not rv_curated:
        # FUV/NUV law-shape spread (MW R_V=3.1 vs steeper low-R_V=2.3 curve)
        df_rv = abs(float(deredden(w_arr, z, mw_ebv, host_ebv, 2.3)[0]) - f_nom) / f_nom
    return float(np.sqrt(df_mw ** 2 + df_host ** 2 + df_rv ** 2))


def der_snr_sigma(f):
    # Stoehr et al. (2008) 3rd-order local pixel noise estimator (immune to continuum slope and flank curvature).
    x = f[np.isfinite(f)]
    if len(x) < 10:
        return float(np.nanstd(x)) if len(x) > 2 else 0.0
    return float(1.4826 * np.median(np.abs(2.0 * x[2:-2] - x[:-4] - x[4:])) / np.sqrt(6.0))


def load_spec(path, z):
    d = np.loadtxt(path, comments="#")
    w, f = d[:, 0], d[:, 1]
    e = d[:, 2] if d.shape[1] > 2 else np.full_like(f, np.nan)
    return w / (1.0 + z), f, e


AIR_HALF = 3000.0
AIR_DEG = 2


def _airglow_bg(native_path, wrest, z):
    xs = sorted(glob.glob(os.path.join(os.path.dirname(native_path), "*_x1d.fits")))
    if not xs:
        return None
    S = []
    for x in xs:
        t = fits.getdata(x, 1)
        if t is None or len(t) == 0:
            continue
        wx = np.asarray(t["WAVELENGTH"][0], float) / (1.0 + z)
        S.append(np.interp(wrest, wx, np.asarray(t["BACKGROUND"][0], float), left=0.0, right=0.0))
    return np.median(S, 0) if S else None


def _airglow_subtract(w, f, z, bg, half=AIR_HALF, deg=AIR_DEG):
    v = (w - LYA) / LYA * C_KMS
    vgeo = -C_KMS * z / (1.0 + z)
    if bg is not None:
        reg = (v > vgeo - half) & (v < vgeo + half) & np.isfinite(bg) & np.isfinite(f)
        if reg.sum() >= 8 and np.nanmax(bg[reg]) > 0:
            base = np.nanmedian(bg[reg]); mad = np.nanmedian(np.abs(bg[reg] - base)) + 1e-30
            if (np.nanmax(bg[reg]) - base) > 5 * mad:
                bn = np.clip(bg, 0.0, None) / (np.nanmax(bg[reg]) + 1e-30)
                x = (v - vgeo) / 1000.0
                A = np.column_stack([np.ones(reg.sum())] + [x[reg] ** p for p in range(1, deg + 1)] + [bn[reg]])
                coef, *_ = np.linalg.lstsq(A, f[reg], rcond=None)
                cleaned = f[reg] - coef[-1] * bn[reg]
                smooth = (A @ coef) - coef[-1] * bn[reg]
                sig = der_snr_sigma(f[reg] - (A @ coef)) or float(np.nanstd(f[reg] - (A @ coef)))
                cc = bn[reg] > 0.1
                cleaned[cc] = np.clip(cleaned[cc], smooth[cc] - 2.0 * sig, smooth[cc] + 2.0 * sig)
                out = f.copy(); out[reg] = cleaned
                return out
    if abs(vgeo) > 800:
        emisw = (v > -8000) & (v < 5000) & np.isfinite(f)
        notch = (v > -8000) & (v < 5000) & (np.abs(v - vgeo) < 350)
        if notch.any() and (emisw & ~notch).sum() > 2:
            out = f.copy()
            out[notch] = np.interp(w[notch], w[emisw & ~notch], f[emisw & ~notch])
            return out
    return f


def phase_of(p):
    return phase_of_path(p, cat)


def _dlam_lsf(instr):
    return 0.6 if str(instr).upper() in ("G230M", "G230MB", "G185M", "G225M", "G285M", "G130M", "G160M", "G140M") else 3.2


def _px_per_resel(instr, path=""):
    g = str(instr).upper()
    if "/COS/" in path.replace("\\", "/"):
        return 6.0 if g in ("G130M", "G160M", "G140L", "G140M") else 3.0
    return 2.0


def _mg2_ism_mask(w, fc, z, instr="G230L"):
    # deterministic atomic + LSF footprint of MW (z_obs=0) and Host (z_rest=0) Mg II 2796.352/2803.531 doublet,
    # flagging only pixels inside that footprint that dip below the flanking emission envelope.
    dlam = _dlam_lsf(instr)
    wins = [(MG2 / (1.0 + z) - dlam, MG2_RED / (1.0 + z) + dlam),
            (MG2 - dlam, MG2_RED + dlam)]
    ism = np.zeros_like(w, dtype=bool)
    for lo, hi in wins:
        ism |= (w >= lo) & (w <= hi)
    fin = np.isfinite(fc)
    if ism.any() and (fin & ~ism).sum() > 10:
        env = np.interp(w, w[fin & ~ism], fc[fin & ~ism])
        return ism & fin & (fc < env), env
    return np.zeros_like(w, dtype=bool), fc


def bostroem_flux(w, f, e=None, lam0=MG2, vline=(-10000, 6000), vcont=(-16000, 16000),
                  deg=1, smooth=0, z=0.0, instr="G230L"):
    # preserves NaN gap awareness: bridges narrow internal geocoronal airglow NaN masks (<= 4600 km/s on COS G140L)
    # when both shoulders exist, and flags wide hardware segment gaps (> 4600 km/s, e.g. SN 2014C CENWAVE=1280 76 A gap).
    v = (w - lam0) / lam0 * C_KMS
    fin = np.isfinite(f)
    ff = f.copy()
    if smooth > 2 and fin.sum() > smooth + 2:
        ff[fin] = savgol_filter(f[fin], smooth, 2)

    emis_all = (v > vline[0]) & (v < vline[1])
    emis_fin = emis_all & fin
    contfit = (v > vcont[0]) & (v < vcont[1]) & ~emis_all & fin
    if contfit.sum() < deg + 3 or emis_fin.sum() < 8:
        return dict(F=np.nan, F_ism_mg2=np.nan, sigF=np.nan, cont=np.full_like(w, np.nan),
                    fc=np.full_like(w, np.nan), fc_ism=np.full_like(w, np.nan), v=v, ff=ff,
                    emis=emis_fin, contfit=contfit, notch=np.zeros_like(w, bool), deg=deg,
                    gap_truncated=True, max_gap_kms=99999.0, airglow_bridge_diff=0.0, sigma_px=np.nan)

    p_coef, cov = np.polyfit(w[contfit], ff[contfit], deg, cov=True) if contfit.sum() > deg + 4 else (np.polyfit(w[contfit], ff[contfit], deg), None)
    cont = np.polyval(p_coef, w)
    fc = ff - cont
    sigma_px = der_snr_sigma(fc[contfit]) or float(np.nanstd(fc[contfit])) or 1e-18

    # inspect largest internal wavelength/NaN gap inside vline
    vw_fin = v[emis_fin]
    max_gap_kms = float(np.max(np.diff(vw_fin))) if len(vw_fin) >= 2 else 99999.0
    span_cov = (vw_fin[-1] - vw_fin[0]) / max(1.0, float(vline[1] - vline[0])) if len(vw_fin) >= 2 else 0.0
    # 76 A CENWAVE=1280 gap on SN 2014C is ~18,700 km/s (span_cov < 0.4); COS G140L 18 A airglow mask is ~4,440 km/s
    gap_truncated = (max_gap_kms > 5000.0) or (span_cov < 0.55)

    # primary direct integral F: linearly interpolate ONLY across narrow internal NaN masks (<= 5000 km/s)
    fc_int = fc.copy()
    nan_in_emis = emis_all & ~fin
    airglow_bridge_diff = 0.0
    if nan_in_emis.any() and not gap_truncated and emis_fin.sum() >= 10:
        fc_zero = np.where(nan_in_emis, 0.0, fc)
        fc_int[nan_in_emis] = np.interp(w[nan_in_emis], w[emis_fin], fc[emis_fin])
        F = float(np.trapezoid(fc_int[emis_all], w[emis_all]))
        F_unbridged = float(np.trapezoid(fc_zero[emis_all], w[emis_all]))
        airglow_bridge_diff = 0.5 * abs(F - F_unbridged)
    elif emis_fin.sum() >= 2:
        F = float(np.trapezoid(fc[emis_fin], w[emis_fin]))
    else:
        F = np.nan

    # secondary narrow MW+Host ISM-bridged integral on Mg II ONLY (never mutates primary fc!)
    notch = np.zeros_like(w, dtype=bool)
    fc_ism = fc_int.copy()
    F_ism_mg2 = np.nan
    if abs(lam0 - MG2) < 1.0 and emis_fin.sum() >= 10:
        dip, env = _mg2_ism_mask(w, fc_int, z, instr=instr)
        notch = dip & emis_all
        if notch.any():
            fc_ism[notch] = env[notch]
        m_int = emis_all if not nan_in_emis.any() or not gap_truncated else emis_fin
        if np.all(np.isfinite(fc_ism[m_int])):
            F_ism_mg2 = float(np.trapezoid(fc_ism[m_int], w[m_int]))

    sigF = np.nan
    m_err = emis_fin
    dw = np.gradient(w)
    if e is not None and np.any(np.isfinite(e[m_err]) & (e[m_err] > 0)):
        e_use = np.where(np.isfinite(e[m_err]) & (e[m_err] > 0), e[m_err], sigma_px)
    else:
        e_use = np.full(m_err.sum(), sigma_px)
    var_phot = float(np.nansum((e_use * dw[m_err]) ** 2))
    # add linear continuum-fit covariance contribution across the line integral
    var_cont = 0.0
    if cov is not None and np.all(np.isfinite(cov)):
        w_em = w[m_err]; dw_em = dw[m_err]
        grad_c = np.array([np.sum((w_em ** (deg - j)) * dw_em) for j in range(deg + 1)])
        var_cont = max(0.0, float(grad_c @ cov @ grad_c))
    sigF = float(np.sqrt(var_phot + var_cont))

    return dict(F=F, F_ism_mg2=F_ism_mg2, sigF=sigF, cont=cont, fc=fc, fc_int=fc_int, fc_ism=fc_ism,
                v=v, ff=ff, emis=(emis_all if np.all(np.isfinite(fc_int[emis_all])) else emis_fin),
                emis_fin=emis_fin, contfit=contfit, notch=notch, deg=deg,
                gap_truncated=gap_truncated, max_gap_kms=round(max_gap_kms, 1),
                airglow_bridge_diff=airglow_bridge_diff, sigma_px=sigma_px)


def kwok_shell(v, A, mu, fwhm, vc, vin):
    sig = fwhm / (2 * np.sqrt(2 * np.log(2)))
    g = np.exp(-0.5 * ((v - mu) / sig) ** 2)
    vh = mu + vc
    supp = np.ones_like(v, float)
    inside = np.abs(v - vh) < vin
    supp[inside] = np.exp(-0.5 * (vin ** 2 - (v[inside] - vh) ** 2) / sig ** 2)
    return A * g * supp


KWOK_LO = [0, -8000, 3000, -3000, 1000]
KWOK_HI = [3, 2000, 15000, 6000, 9000]


def gaussv(v, A, mu, sig):
    return A * np.exp(-0.5 * ((v - mu) / sig) ** 2)


def lorentzian(v, A, mu, gam):
    return A * gam ** 2 / ((v - mu) ** 2 + gam ** 2)


def skewg(v, A, mu, sig, al):
    t = (v - mu) / sig
    return A * np.exp(-0.5 * t ** 2) * (1 + erf(al * t / np.sqrt(2)))


MODEL_SPECS = {
    "gaussian":   (gaussv,     ["A", "mu", "sig"],              [1, -3000, 4000],          [0, -9000, 100],      [5, 4000, 12000]),
    "lorentzian": (lorentzian, ["A", "mu", "gam"],              [1, -2000, 3000],          [0, -9000, 100],      [5, 4000, 12000]),
    "skew":       (skewg,      ["A", "mu", "sig", "al"],        [1, -3000, 4000, -2],      [0, -9000, 100, -20], [5, 4000, 12000, 20]),
    "kwok":       (kwok_shell, ["A", "mu", "fwhm", "vc", "vin"], [1, -2995, 7580, 1750, 5000], KWOK_LO,         KWOK_HI),
}
PEG_TOL = 0.02
DBIC_STRONG = 6.0
COH_MIN = 6.0
WIDTH_FLOOR = {"G130M": 15, "G160M": 15, "G140M": 15, "G185M": 15, "G225M": 15, "G285M": 15, "G230M": 15, "G230MB": 15}


def _width_floor(instr):
    return WIDTH_FLOOR.get(instr, 100)


P0_SEEDS = {
    "skew": [[1, -3000, 4000, -2], [1, -5000, 3000, 2], [1, -1500, 5000, 0]],
    "kwok": [[1, -2995, 7580, 1750, 5000], [1, -4500, 5000, 1000, 3000], [1, -1000, 9000, 3000, 6000]],
}


def _lo_with_floor(name, lo, wfloor):
    lo = list(lo)
    if name in ("gaussian", "lorentzian", "skew"):
        lo[2] = wfloor
    return lo


def _pegged(name, p, wfloor=100):
    _, names, _, lo, hi = MODEL_SPECS[name]; lo = _lo_with_floor(name, lo, wfloor); out = []
    for nm, x, l, h in zip(names[1:], p[1:], lo[1:], hi[1:]):
        span = h - l
        if x <= l + PEG_TOL * span:
            out.append(f"{nm}@lo")
        elif x >= h - PEG_TOL * span:
            out.append(f"{nm}@hi")
    return out


def _fit_models(vv, ff, err_px=None, wfloor=100):
    A = float(np.nanmax(ff))
    if A <= 0:
        return {}
    sig_norm = (err_px / A) if (err_px is not None and len(err_px) == len(ff) and np.all(err_px > 0)) else None
    out = {}
    for name, (fn, _names, p0, lo, hi) in MODEL_SPECS.items():
        lo = _lo_with_floor(name, lo, wfloor)
        best = None
        for seed in P0_SEEDS.get(name, [p0]):
            try:
                p = curve_fit(fn, vv, ff / A, p0=seed, sigma=sig_norm, absolute_sigma=False,
                              bounds=(lo, hi), maxfev=40000)[0]
            except Exception:
                continue
            r = (ff / A - fn(vv, *np.asarray(p, float)))
            chi = float(np.nansum((r / sig_norm) ** 2)) if sig_norm is not None else float(np.nansum(r ** 2))
            if best is None or chi < best[1]:
                best = (np.asarray(p, float), chi)
        if best is not None:
            p = best[0]; p[0] *= A; out[name] = (fn, p)
    return out


def _vphot_normalized(w, f, lam0):
    v = (w - lam0) / lam0 * C_KMS
    fin = np.isfinite(f)
    reg = (v > -22000) & (v < 12000) & fin; feat = (v > -16000) & (v < 7000)
    cf = reg & ~feat
    if cf.sum() < 5:
        return None
    cont = np.polyval(np.polyfit(w[cf], f[cf], 2), w)
    with np.errstate(invalid="ignore", divide="ignore"):
        fn = f / cont
    blue = (v > -18000) & (v < -1000) & np.isfinite(fn)
    if not blue.any():
        return None
    return int(round(float(v[blue][np.argmin(fn[blue])])))


def _model_ic(vv, ff, fn, p, sigma_px, px_per_resel=2.0):
    # resolution-element-adjusted BIC so 6x-oversampled COS G130M/G160M spectra do not over-select k=4,5 models.
    r = ff - fn(vv, *p)
    N_raw = len(vv)
    N_eff = max(float(len(p) + 2), float(N_raw) / max(1.0, float(px_per_resel)))
    sig2 = max(float(sigma_px) ** 2, 1e-40)
    chi2_raw = float(np.nansum(r ** 2)) / sig2
    rss_norm = float(np.nansum((r / max(np.nanmax(ff), 1e-30)) ** 2))
    k = len(p) + 1   # include noise variance parameter
    bic = N_eff * np.log(max(rss_norm / N_raw, 1e-30)) + k * np.log(N_eff)
    aicc = N_eff * np.log(max(rss_norm / N_raw, 1e-30)) + 2 * k + 2 * k * (k + 1) / max(N_eff - k - 1, 1.0)
    return {"params": [round(float(x), 2) for x in p], "k": len(p), "n_eff": round(N_eff, 1),
            "bic": round(float(bic), 1), "aicc": round(float(aicc), 1),
            "redchi2": round(chi2_raw / max(N_raw - len(p), 1), 2)}


def _profile_coherence(v, ff):
    if len(ff) < 7:
        return 0.0
    dv = np.median(np.abs(np.diff(v))) or 1.0
    win = max(5, min(int(1200 / dv) // 2 * 2 + 1, (len(ff) // 2) * 2 - 1))
    if win < 5 or len(ff) < win:
        return 0.0
    sm = savgol_filter(ff, win, 2); resid = der_snr_sigma(ff - sm) or float(np.nanstd(ff - sm))
    return float((np.nanmax(sm) - np.nanmin(sm)) / resid) if resid else 0.0


MG2_WINDOW = {"SN1993J-STIS": (-11000, 9000)}
_MG2_DEFAULT = (-10000, 6000)
EMIS_GRATINGS = ("G230LB", "G230L", "G140L", "G230M", "G130M", "G160M", "G185M", "G225M", "G285M", "G230MB")
ECHELLE_GRATINGS = ("E230M", "E140M", "E230H", "E140H")
_LYA_DEFAULT = (-10000, 5000)


def _edges99(v, fc_ism, wide, sigma_px=None, frac=0.99, win_kms=800.0, snr_gate=6.0):
    # PRESERVED shelf-gated 99%-enclosed-flux velocity estimator (referenced to 2796.352 A vacuum; matches
    # Bostroem+2026 Table 5 and simultaneous Fe II-free Ly-alpha blue edges). Kept intact alongside _edges_wall.
    m = (v > wide[0]) & (v < wide[1]) & np.isfinite(fc_ism)
    vv, ff_raw = v[m], fc_ism[m]
    if len(ff_raw) <= 10:
        return None, None
    dv_med = float(np.median(np.abs(np.diff(vv)))) or 100.0
    win_px = min(max(5, int(round(win_kms / dv_med)) | 1), (len(ff_raw) // 2) * 2 - 1)
    ff = savgol_filter(ff_raw, win_px, 2)
    pk = float(np.max(ff))
    sig_px = float(sigma_px) if (sigma_px is not None and np.isfinite(sigma_px) and sigma_px > 0) else der_snr_sigma(ff_raw)
    # Savitzky-Golay variance reduction factor ~ sqrt(3 / win_px) * 1.3
    sig_res = sig_px / np.sqrt(max(1.0, win_px / 2.3))
    if pk <= 0 or (sig_res > 0 and pk / sig_res < snr_gate):
        return None, None

    blue_zone = np.where(vv < 500.0)[0]
    ipk_b = int(blue_zone[np.argmax(ff[blue_zone])]) if len(blue_zone) > 3 else int(np.argmax(ff))
    pk_b = float(ff[ipk_b]) if ff[ipk_b] > 0.35 * pk else pk
    grad = np.gradient(ff, vv)
    sl_max = float(np.max(grad[:max(2, ipk_b)])) if ipk_b >= 2 else 1e-30

    ib_cut = ipk_b
    flat_cnt = 0
    step_req = max(2, int(round(350.0 / dv_med)))
    while ib_cut > 0:
        if ff[ib_cut] <= 0:
            break
        if ff[ib_cut] < 0.22 * pk_b and grad[ib_cut] < 0.12 * sl_max:
            flat_cnt += 1
            if flat_cnt >= step_req:
                ib_cut += flat_cnt - 1
                break
        else:
            flat_cnt = 0
        ib_cut -= 1

    ir_cut = int(np.argmax(ff))
    while ir_cut < len(vv) - 1 and ff[ir_cut] > 0:
        ir_cut += 1

    ff_env = np.zeros_like(ff)
    ff_env[ib_cut:ir_cut + 1] = np.clip(ff[ib_cut:ir_cut + 1], 0.0, None)
    dv = np.gradient(vv)
    tot = float(np.sum(ff_env * dv))
    if tot <= 0:
        return None, None
    cs = np.cumsum(ff_env * dv) / tot
    vb = float(np.interp((1.0 - frac) / 2.0, cs, vv))
    vr = float(np.interp(1.0 - (1.0 - frac) / 2.0, cs, vv))
    return vb, vr


def _edges_wall(v, fc_ism, wide, sigma_px=None, win_kms=800.0, snr_gate=6.0):
    # PRIMARY physical V_CDS estimator: steep-wall tangent footpoint anchored on the approaching (v < +500 km/s) horn.
    # Verified across 199 DJB26 CMFGEN models (+31 km/s median bias, MAD 108 km/s, -1.3% Mdot_rev bias).
    m = (v > wide[0]) & (v < wide[1]) & np.isfinite(fc_ism)
    vv, ff_raw = v[m], fc_ism[m]
    if len(ff_raw) <= 10:
        return None
    dv_med = float(np.median(np.abs(np.diff(vv)))) or 100.0
    win_px = min(max(5, int(round(win_kms / dv_med)) | 1), (len(ff_raw) // 2) * 2 - 1)
    ff = savgol_filter(ff_raw, win_px, 2)
    pk = float(np.max(ff))
    sig_px = float(sigma_px) if (sigma_px is not None and np.isfinite(sigma_px) and sigma_px > 0) else der_snr_sigma(ff_raw)
    sig_res = sig_px / np.sqrt(max(1.0, win_px / 2.3))
    if pk <= 0 or (sig_res > 0 and pk / sig_res < snr_gate):
        return None

    blue_zone = np.where(vv < 500.0)[0]
    ipk_b = int(blue_zone[np.argmax(ff[blue_zone])]) if len(blue_zone) > 3 else int(np.argmax(ff))
    pk_b = float(ff[ipk_b]) if ff[ipk_b] > 0.35 * pk else pk
    grad = np.gradient(ff, vv)
    bmask = (np.arange(len(vv)) < ipk_b) & (vv > -12500) & (ff >= 0.18 * pk_b) & (ff <= 0.85 * pk_b)
    if bmask.sum() < 2:
        return None
    ib_st = int(np.where(bmask)[0][np.argmax(grad[bmask])])
    sl_max = float(grad[ib_st])
    if sl_max <= 0:
        return None
    return float(vv[ib_st] - ff[ib_st] / sl_max)


def _velocity_mc_errors(v, fc_ism, wide, sigma_px, n_mc=120, seed=17, win_kms=800.0, wall_snr_min=12.0):
    vb_nom, vr_nom = _edges99(v, fc_ism, wide, sigma_px=sigma_px, win_kms=win_kms)
    vw_nom = _edges_wall(v, fc_ism, wide, sigma_px=sigma_px, win_kms=win_kms)
    if vb_nom is None and vw_nom is None:
        return dict(v_cds_primary=None, v_cds_source=None, peak_snr_res=None,
                    v_blue_wall=None, v_blue_wall_err=None, v_blue99=None, v_blue99_err=None,
                    v_red99=None, v_red99_err=None, e_scat_or_thick_flag=False)
    rng = np.random.default_rng(seed)
    m = (v > wide[0]) & (v < wide[1]) & np.isfinite(fc_ism)
    vv_m, ff_m = v[m], fc_ism[m]
    sig = float(sigma_px) if (sigma_px is not None and np.isfinite(sigma_px) and sigma_px > 0) else der_snr_sigma(ff_m)
    dv_med = float(np.median(np.abs(np.diff(vv_m)))) or 100.0
    win_px = min(max(5, int(round(win_kms / dv_med)) | 1), (len(ff_m) // 2) * 2 - 1)
    ff_sm = savgol_filter(ff_m, win_px, 2)
    sig_res = sig / np.sqrt(max(1.0, win_px / 2.3))
    snr_res = round(float(np.max(ff_sm) / sig_res), 2) if sig_res > 0 else None

    vbs, vrs, vws = [], [], []
    fc_work = fc_ism.copy()
    v_span = np.clip((vv_m - np.mean(vv_m)) / 10000.0, -2.0, 2.0)
    for _ in range(n_mc):
        # perturb both pixel noise and linear continuum tilt/offset
        noise = rng.normal(0.0, sig, size=m.sum()) + rng.normal(0.0, 0.25 * sig) + rng.normal(0.0, 0.35 * sig) * v_span
        fc_work[m] = ff_m + noise
        b99, r99 = _edges99(v, fc_work, wide, sigma_px=sig, win_kms=win_kms)
        bw = _edges_wall(v, fc_work, wide, sigma_px=sig, win_kms=win_kms)
        if b99 is not None:
            vbs.append(b99); vrs.append(r99)
        if bw is not None:
            vws.append(bw)
    vb_err = max(120, round(float(1.4826 * np.median(np.abs(np.array(vbs) - np.median(vbs)))))) if len(vbs) >= 15 else None
    vr_err = max(120, round(float(1.4826 * np.median(np.abs(np.array(vrs) - np.median(vrs)))))) if len(vrs) >= 15 else None
    vw_err = max(100, round(float(1.4826 * np.median(np.abs(np.array(vws) - np.median(vws)))))) if len(vws) >= 15 else None
    escat = bool(vb_nom is not None and vw_nom is not None and abs(vb_nom - vw_nom) > 1500.0)
    if vw_nom is not None and (snr_res is None or snr_res >= wall_snr_min):
        v_prim, v_src = round(vw_nom), "v_blue_wall"
    elif vb_nom is not None:
        v_prim, v_src = round(vb_nom), ("v_blue99_low_snr" if (snr_res is not None and snr_res < wall_snr_min) else "v_blue99_fallback")
    else:
        v_prim, v_src = (round(vw_nom) if vw_nom is not None else None), ("v_blue_wall" if vw_nom is not None else None)
    return dict(
        v_cds_primary=v_prim,
        v_cds_source=v_src,
        peak_snr_res=snr_res,
        v_blue_wall=round(vw_nom) if vw_nom is not None else None,
        v_blue_wall_err=vw_err,
        v_blue99=round(vb_nom) if vb_nom is not None else None,
        v_blue99_err=vb_err,
        v_red99=round(vr_nom) if vr_nom is not None else None,
        v_red99_err=vr_err,
        e_scat_or_thick_flag=escat,
    )


def _diag_keys(bf, w, f, lam0, win, deg, z, wide, instr="G230L", allow_velocities=True):
    fc_vel = bf["fc_ism"] if abs(lam0 - MG2) < 1.0 else bf["fc_int"]
    if allow_velocities and not bf.get("gap_truncated"):
        vkeys = _velocity_mc_errors(bf["v"], fc_vel, wide, bf.get("sigma_px"))
    else:
        vkeys = dict(v_cds_primary=None, v_cds_source=None, peak_snr_res=None,
                     v_blue_wall=None, v_blue_wall_err=None,
                     v_blue99=None, v_blue99_err=None, v_red99=None, v_red99_err=None,
                     e_scat_or_thick_flag=False)
    outer = (win[0] - 3000, win[1] + 3000)
    vc = (min(-16000, outer[0] - 3000), max(18500, outer[1] + 3000))
    Fo = bostroem_flux(w, f, lam0=lam0, vline=outer, vcont=vc, deg=deg, z=z, instr=instr)["F"]
    Fd = bf["F"]
    vkeys["spill_frac"] = round(Fo / Fd, 3) if (Fd and np.isfinite(Fd) and Fd > 0 and np.isfinite(Fo) and Fo > 0) else None
    return vkeys


def _lya_ismcorr_flux(w, bf, logN_host, z=0.0, ebv_mw=0.0, b=25.0, Tmin=0.3, vline=_LYA_DEFAULT):
    # two-screen transmission: Galactic H I at z_obs=0 (v = -c*z/(1+z)) + host H I at v=0,
    # anchored across the opaque core using 5-pixel median clean shoulders so a single negative boundary dip
    # can NEVER pull F_ismcorr below the observed absorbed flux F!
    if bf.get("gap_truncated"):
        return None
    w_obs = w * (1.0 + z)
    logN_mw = float(np.log10(max(1e18, BOHLIN_K * ebv_mw))) if (ebv_mw > 0 and z > 0.0005) else None
    tau_tot = lya_nhi.lya_tau(w, logN_host, b, 0.0) + (lya_nhi.lya_tau(w_obs, logN_mw, b, 0.0) if logN_mw else 0.0)
    T = np.exp(-tau_tot)
    fc = bf["fc_int"]
    fin = np.isfinite(fc)
    good = fin & (T > Tmin)
    hole = fin & ~good
    if good.sum() < 10:
        return None
    fcc = np.where(good, fc / np.clip(T, Tmin, 1.0), np.nan)
    v = bf["v"]
    if hole.any():
        v_lo, v_hi = float(v[hole].min()), float(v[hole].max())
        left_cand = np.where(good & (v < v_lo))[0]
        right_cand = np.where(good & (v > v_hi))[0]
        if len(left_cand) >= 3 and len(right_cand) >= 3:
            l_idx = left_cand[-min(5, len(left_cand)):]
            r_idx = right_cand[:min(5, len(right_cand))]
            vl, fl = float(np.median(v[l_idx])), max(0.0, float(np.median(fcc[l_idx])))
            vr, fr = float(np.median(v[r_idx])), max(0.0, float(np.median(fcc[r_idx])))
            fcc[hole] = np.interp(v[hole], [vl, vr], [fl, fr])
        else:
            fcc[hole] = np.interp(w[hole], w[good], np.maximum(0.0, fcc[good]))
    hw = 0.5 * float(v[hole].max() - v[hole].min()) if hole.any() else 0.0
    m = (v > vline[0]) & (v < vline[1]) & np.isfinite(fcc)
    if m.sum() < 5:
        return None
    F_corr = max(float(bf["F"]), float(np.trapezoid(fcc[m], w[m])))
    return F_corr, hw


def _ismcorr_keys(w, bf, sn, z=0.0, ebv_mw=0.0, vline=_LYA_DEFAULT):
    hi = nhiof(sn)
    if hi is None:
        return {}
    logN, logN_err, src = hi
    base = _lya_ismcorr_flux(w, bf, logN, z=z, ebv_mw=ebv_mw, vline=vline)
    if base is None:
        return {}
    F_c, hw = base
    fp = _lya_ismcorr_flux(w, bf, logN + logN_err, z=z, ebv_mw=ebv_mw, vline=vline)
    fm = _lya_ismcorr_flux(w, bf, logN - logN_err, z=z, ebv_mw=ebv_mw, vline=vline)
    err = abs(fp[0] - fm[0]) / 2.0 * 1e15 if (fp and fm) else None
    return {"F_ismcorr": round(F_c * 1e15, 1),
            "F_ismcorr_err": round(err, 1) if err is not None else None,
            "lya_core_halfwidth_kms": round(hw),
            "logN_HI_used": round(float(logN), 3), "logN_HI_source": src}


def _fit_profiles(bf, instr=None, path=""):
    # IMPORTANT: test P-Cygni on UN-NOTCHED fc (outside narrow atomic ISM doublet) BEFORE masking!
    v_all = bf["v"]
    fc_unmasked = bf["fc_int"]
    emis_fin = bf["emis_fin"]
    unmasked_core = emis_fin & ~bf["notch"]
    if unmasked_core.sum() < 15 or np.nanmax(fc_unmasked[unmasked_core]) <= 0:
        return None

    vv_chk = v_all[unmasked_core]; ff_chk = fc_unmasked[unmasked_core]
    # smooth gently over 600 km/s before min/max check; require trough to be BOTH >30% of peak AND < -3.0*sigma_sm
    # so zero-continuum nebular spectra (e.g. SN 2005ip) never trigger false P-Cygni on 2-sigma baseline noise.
    dv_m = float(np.median(np.abs(np.diff(vv_chk)))) or 100.0
    w_sm = min(max(3, int(round(600.0 / dv_m)) | 1), (len(ff_chk) // 2) * 2 - 1)
    ff_sm = savgol_filter(ff_chk, w_sm, 2) if w_sm >= 5 else ff_chk
    sig_px_c = bf.get("sigma_px") or der_snr_sigma(ff_chk) or 0.0
    sig_sm_c = sig_px_c / np.sqrt(max(1.0, w_sm / 2.3))
    if np.nanmin(ff_sm) / max(np.nanmax(ff_sm), 1e-30) < -0.30 and (sig_sm_c <= 0 or np.nanmin(ff_sm) < -3.0 * sig_sm_c):
        coh = _profile_coherence(vv_chk, ff_chk)
        reason = "photospheric" if coh >= 12 else ("marginal" if coh >= 6 else "low_snr")
        return {"models": None, "best_model": None, "pcygni": True, "pcygni_reason": reason,
                "coherence": round(coh, 1), "_fits": {}}

    vv, ff = vv_chk, ff_chk
    sigma_px = bf.get("sigma_px") or der_snr_sigma(ff) or (0.05 * np.nanmax(ff))
    wfloor = _width_floor(instr)
    px_res = _px_per_resel(instr, path=path)
    fits_d = _fit_models(vv, ff, err_px=np.full_like(ff, sigma_px), wfloor=wfloor)
    coh = round(_profile_coherence(vv, ff), 1)
    if not fits_d:
        return {"models": None, "best_model": None, "pcygni": False, "coherence": coh, "_fits": {}}
    models = {}
    for name, (fn, p) in fits_d.items():
        ic = _model_ic(vv, ff, fn, p, sigma_px, px_per_resel=px_res)
        ic["pegged"] = _pegged(name, p, wfloor)
        if name == "kwok":
            # inner_cavity_v is the inner hollow-cavity corner; outer_shell_v is the half-max outer blue wall
            ic["inner_cavity_v"] = round(float(p[1] + p[3] - p[4]))
            v_grid = np.linspace(-13000, 2000, 600)
            y_kw = kwok_shell(v_grid, *p)
            ip_k = int(np.argmax(y_kw))
            b_idx = np.where((np.arange(len(v_grid)) < ip_k) & (y_kw <= 0.5 * y_kw[ip_k]))[0]
            ic["outer_shell_v"] = round(float(v_grid[b_idx[-1]])) if len(b_idx) else round(float(p[1] - 0.5 * p[2]))
        models[name] = ic

    unpeg = {n: m for n, m in models.items() if not m["pegged"]}
    note = None
    if not unpeg:
        best = None; note = "all shape models peg a fit bound: shape unconstrained (flux unaffected)"
    else:
        best = min(unpeg, key=lambda n: unpeg[n]["bic"])
        simple = [n for n in unpeg if unpeg[n]["k"] <= 3]
        if unpeg[best]["k"] > 3 and simple:
            best3 = min(simple, key=lambda n: unpeg[n]["bic"])
            if unpeg[best3]["bic"] - unpeg[best]["bic"] < DBIC_STRONG:
                note = f"{best} beat {best3} by dBIC<{DBIC_STRONG:.0f}: kept the simpler model"; best = best3
        elif unpeg[best]["k"] > 3 and not simple and coh < COH_MIN:
            note = f"only a k>3 model ({best}) is unpegged and coherence {coh}<{COH_MIN:.0f}: shape unconstrained (flux unaffected)"
            best = None
        if best is not None:
            barred = [n for n in models if n not in unpeg]
            if barred and models[min(models, key=lambda n: models[n]["bic"])]["pegged"]:
                note = (note + "; " if note else "") + f"lowest-BIC model {min(models, key=lambda n: models[n]['bic'])} barred (pegged)"
    return {"models": models, "best_model": best, "shape_note": note,
            "pcygni": False, "coherence": coh, "_fits": fits_d}


def _classify_emission_origin(sn, ph, flux_reliable, pcygni, coh, best_model):
    # classify astrophysical emission origin so non-CSM classes (Type Ia, Ib/c photospheres, SLSN-I,
    # resolved SN 1987A ring, early Type II hot continuum/plateau photospheres) are never mistaken for CSM shells.
    sn_up = sn.upper()
    if "1987A" in sn_up:
        return "resolved_remnant", False
    t_str = (tnstype(sn) + " " + classif_of(sn)).upper()
    if pcygni:
        return "photospheric_pcygni", False
    if not flux_reliable:
        return "unreliable_or_continuum_dominated", False
    if not any(k in t_str for k in ("II", "IB", "IC", "IA", "SLSN")):
        return "unclassified_transient", False
    if ("IA" in t_str) and ("CSM" not in t_str):
        return "sn_ia_photospheric_or_nebular", False
    if "SLSN-I" in t_str and "SLSN-II" not in t_str:
        return "slsn_i_photospheric", False
    if any(k in t_str for k in ("IC", "IB")) and not any(k in t_str for k in ("IBN", "ICN", "IIB")):
        # late-time (>100 d) stripped-envelope CSM interaction (e.g. SN 2014C at d601-661) IS genuine CSM!
        if ph >= 100.0:
            return "csm_interaction", True
        return "sn_ibc_photospheric", False
    # Type II early hot continuum (<15 d without narrow IIn flash line) or weak plateau photosphere (e.g. SN 1999em d87)
    if ph < 15.0 and "IIN" not in t_str:
        return "early_hot_continuum_or_photospheric", False
    if 40.0 <= ph <= 130.0 and "IIN" not in t_str and (coh is None or coh < 8.0):
        return "plateau_photosphere", False
    return "csm_interaction", True


def _edge_flux_frac(bf, ew=2000.0):
    v, fc = bf["v"], bf["fc_int"]
    em = bf["emis_fin"]
    if not em.any():
        return np.nan
    lo, hi = v[em].min(), v[em].max()
    core = em & (v > lo + ew) & (v < hi - ew)
    if not core.any():
        return np.nan
    peak = np.nanmax(fc[core])
    if not np.isfinite(peak) or peak <= 0:
        return np.nan
    blue = em & (v >= lo) & (v < lo + ew); red = em & (v > hi - ew) & (v <= hi)
    eB = np.nanmedian(fc[blue]) if blue.any() else 0.0
    eR = np.nanmedian(fc[red]) if red.any() else 0.0
    return float(max(abs(eB), abs(eR)) / peak)


def _is_spike(v, fc, emis):
    ff = fc[emis]
    ff = ff[np.isfinite(ff)]
    if len(ff) < 5:
        return False
    ip = int(np.argmax(ff)); pk = ff[ip]
    if pk <= 0:
        return False
    n = 1; j = ip - 1
    while j >= 0 and ff[j] > 0.5 * pk:
        n += 1; j -= 1
    j = ip + 1
    while j < len(ff) and ff[j] > 0.5 * pk:
        n += 1; j += 1
    far = np.concatenate([ff[max(0, ip - 6):max(0, ip - 2)], ff[ip + 3:ip + 7]])
    isolated = far.size == 0 or np.nanmax(far) < 0.3 * pk
    return n <= 2 and isolated


def _flux_syst(w, f, lam0, vline, vcont, deg, base_F, z=0.0, instr="G230L", airglow_diff=0.0):
    # systematic flux error: vary integration limits, continuum flanks, smoothing, AND continuum degree (deg+1)!
    dv = 1500.0
    devs = [airglow_diff] if airglow_diff > 0 else []
    for vl in ((vline[0] + dv, vline[1]), (vline[0] - dv, vline[1]), (vline[0], vline[1] + dv), (vline[0], vline[1] - dv)):
        Fv = bostroem_flux(w, f, lam0=lam0, vline=vl, vcont=vcont, deg=deg, z=z, instr=instr)["F"]
        if np.isfinite(Fv):
            devs.append(abs(Fv - base_F))
    for dc in (dv, -dv):
        Fv = bostroem_flux(w, f, lam0=lam0, vline=vline, vcont=(vcont[0] - dc, vcont[1] + dc), deg=deg, z=z, instr=instr)["F"]
        if np.isfinite(Fv):
            devs.append(abs(Fv - base_F))
    Fs = bostroem_flux(w, f, lam0=lam0, vline=vline, vcont=vcont, deg=deg, smooth=5, z=z, instr=instr)["F"]
    if np.isfinite(Fs):
        devs.append(abs(Fs - base_F))
    Fd = bostroem_flux(w, f, lam0=lam0, vline=vline, vcont=vcont, deg=deg + 1, z=z, instr=instr)["F"]
    if np.isfinite(Fd):
        devs.append(abs(Fd - base_F))
    return max(devs) * 1e15 if devs else np.nan


def _emis_rec(sn, bf, ph, instr, ext_frac=0.0, prof=None, vphot=None, syst_err=None):
    F, sigF = bf["F"] * 1e15, bf["sigF"] * 1e15
    if not np.isfinite(F):
        return None
    has_err = np.isfinite(sigF) and sigF > 0
    coh = prof.get("coherence") if prof else None
    ferr = max(syst_err, sigF) if (syst_err is not None and np.isfinite(syst_err) and has_err) else (
        syst_err if (syst_err is not None and np.isfinite(syst_err)) else (sigF if has_err else None))
    ssnr = (F / ferr) if (ferr and ferr > 0) else np.inf
    if not (F > 3 * sigF if has_err else F > 0):
        return None
    if (coh is None or coh < 6) and ssnr < 3:
        return None
    if _is_spike(bf["v"], bf["fc_int"], bf["emis_fin"]):
        return None

    edge = _edge_flux_frac(bf)
    pcyg = bool(prof["pcygni"]) if prof else False
    reason = prof.get("pcygni_reason") if prof else None
    vph = vphot if reason == "photospheric" else None
    unreliable = []
    if bf.get("gap_truncated"):
        unreliable.append(f"detector gap truncates core (max_gap={bf.get('max_gap_kms')} km/s)")
    if pcyg:
        unreliable.append("pcygni: deep central absorption, continuum-placement dominated")
    if ssnr < 3:
        unreliable.append(f"low syst-SNR: F/flux_err={ssnr:.1f}<3")
    flux_rel = not unreliable
    origin, csm_cand = _classify_emission_origin(sn, ph, flux_rel, pcyg, coh, prof["best_model"] if prof else None)
    ferr_ext = round(abs(F) * ext_frac, 1) if ext_frac > 0 else 0.0
    F_ism_m = bf.get("F_ism_mg2")

    rec = {
        "phase": ph,
        "flux": round(F, 1),
        "flux_err": round(ferr, 1) if ferr is not None else None,
        "flux_err_photon": round(sigF, 1) if has_err else None,
        "flux_err_ext": ferr_ext,
        "instr": instr,
        "flux_reliable": flux_rel,
        "flux_reliable_reason": "; ".join(unreliable) or None,
        "csm_candidate": csm_cand,
        "emission_origin": origin,
        "gap_truncated": bool(bf.get("gap_truncated", False)),
        "edge_flux_frac": round(edge, 2) if np.isfinite(edge) else None,
        "pcygni": pcyg,
        "pcygni_reason": reason,
        "coherence": coh,
        "v_phot_kms": vph,
        "best_model": prof["best_model"] if prof else None,
        "shape_note": prof.get("shape_note") if prof else None,
        "models": prof["models"] if prof else None,
    }
    if F_ism_m is not None and np.isfinite(F_ism_m):
        rec["flux_ism_mg2"] = round(F_ism_m * 1e15, 1)
    return rec


def _emis_diag(bf, prof, sn, instr, ph, line, plotdir, rec=None):
    v, ff, cont, fc = bf["v"], bf["ff"], bf["cont"], bf["fc"]
    emis, contfit, notch = bf["emis_fin"], bf["contfit"], bf["notch"]
    if not emis.any():
        return
    vlo, vhi = v[emis].min(), v[emis].max()
    band = contfit | emis
    vsmin, vsmax = v[band].min(), v[band].max()
    show = (v >= vsmin) & (v <= vsmax)
    fig, (a0, a1) = plt.subplots(2, 1, figsize=(7.2, 6.4))
    a0.plot(v[show], ff[show] * 1e15, color="0.45", lw=0.8, label="dereddened flux")
    a0.plot(v[show], cont[show] * 1e15, color="crimson", lw=1.3, label=f"deg-{bf['deg']} continuum")
    a0.plot(v[contfit], ff[contfit] * 1e15, ".", color="crimson", ms=2.5, label="continuum-fit flanks")
    a0.axvspan(vlo, vhi, color="gold", alpha=0.10, label="line window")
    if notch.any():
        a0.axvspan(v[notch].min(), v[notch].max(), color="dodgerblue", alpha=0.14, label="MW+host ISM doublet")
    a0.set_xlim(vsmin, vsmax)
    a0.set_ylabel("flux [1e-15]"); a0.legend(fontsize=7, loc="upper right")
    a0.set_title(f"{sn}  {line}  {instr}  day{ph:.0f}", fontsize=9)
    a1.axhline(0, color="0.7", lw=0.7)
    a1.plot(v[show & (v >= vlo) & (v <= vhi)], fc[show & (v >= vlo) & (v <= vhi)] * 1e15, color="navy", lw=1.0, label="continuum-subtracted")
    _mcol = {"gaussian": "tab:green", "lorentzian": "tab:purple", "skew": "tab:orange", "kwok": "crimson"}
    if prof and prof.get("_fits"):
        vv = np.linspace(vlo, vhi, 500)
        for name, (fn, pp) in prof["_fits"].items():
            best = name == prof["best_model"]
            a1.plot(vv, fn(vv, *pp) * 1e15, color=_mcol.get(name, "gray"),
                    lw=2.2 if best else 0.9, label=name + (" *" if best else ""))
        km = prof["models"].get("kwok", {}) if prof["models"] else {}
        note = f"best={prof['best_model']}" + (f"\nkwok outer_v={km.get('outer_shell_v')}" if "outer_shell_v" in km else "")
        a1.text(0.02, 0.96, note, transform=a1.transAxes, fontsize=7, va="top")
    elif prof and prof.get("pcygni"):
        rn = prof.get("pcygni_reason", "photospheric"); ch = prof.get("coherence")
        a1.text(0.02, 0.96, f"deep central absorption\n({rn}, coherence={ch})\nnot a reliable emission line",
                transform=a1.transAxes, fontsize=7, va="top", color="crimson")
    F, sigF = bf["F"] * 1e15, bf["sigF"] * 1e15
    ferr_tot = rec.get("flux_err") if rec else None
    if ferr_tot is not None and np.isfinite(ferr_tot):
        lab = f"F={F:.1f} +- {ferr_tot:.1f} e-15 (phot {sigF:.1f})"
    else:
        lab = f"F={F:.1f}" + (f" +- {sigF:.1f}" if np.isfinite(sigF) else "") + " e-15"
    a1.text(0.02, 0.80, lab, transform=a1.transAxes, fontsize=7, va="top", color="navy")
    a1.set_xlabel("velocity [km/s]"); a1.set_ylabel("flux [1e-15]"); a1.legend(fontsize=7, loc="upper right")
    a1.set_xlim(vlo, vhi)
    os.makedirs(plotdir, exist_ok=True)
    tag = line.replace(" ", "").lower()
    instr_safe = instr.replace("?", "unk")
    fig.tight_layout(); _savefig(fig, os.path.join(plotdir, f"{sn}_{instr_safe}_day{ph:.0f}_{tag}_diag.png"))
    plt.close(fig)


_OKABE_ITO = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9")


def _smooth_with_gap_breaks(vv, fv, win_kms=800.0):
    # smooth each contiguous valid segment with an 800 km/s 2nd-order Savitzky-Golay filter
    # and insert NaN breaks across masked detector/airglow gaps (> 5 * median dv) so matplotlib
    # never draws an artificial straight chord across masked airglow cores (e.g. SN 1993J d6943).
    fin = np.isfinite(vv) & np.isfinite(fv)
    v_f, f_f = vv[fin], fv[fin]
    if len(v_f) < 6:
        return None, None, 100.0
    dv_arr = np.diff(v_f)
    dv_med = float(np.median(np.abs(dv_arr))) or 100.0
    breaks = np.where(np.abs(dv_arr) > max(400.0, 5.0 * dv_med))[0] + 1
    segs = np.split(np.arange(len(v_f)), breaks)
    v_out, f_out = [], []
    for k_i, idx in enumerate(segs):
        if len(idx) == 0:
            continue
        vs, fs = v_f[idx], f_f[idx]
        if len(vs) >= 7:
            w_px = min(max(5, int(round(win_kms / dv_med)) | 1), (len(vs) // 2) * 2 - 1)
            fs_sm = savgol_filter(fs, w_px, 2) if w_px >= 5 else fs
        else:
            fs_sm = fs
        if k_i > 0 and v_out:
            v_out.append(np.array([np.nan]))
            f_out.append(np.array([np.nan]))
        v_out.append(vs)
        f_out.append(fs_sm)
    if not v_out:
        return None, None, dv_med
    return np.concatenate(v_out), np.concatenate(f_out), dv_med


def _emis_summary(sn, mg2, lya, mg2_prof, lya_prof, plotdir):
    fig, (a0, a1, a2) = plt.subplots(1, 3, figsize=(14.2, 4.0))
    any_pos = False
    for recs, col, mkr, lab in ((mg2, "#0072B2", "o", "Mg II 2800"),
                                (lya, "#D55E00", "s", r"Ly$\alpha$ 1216")):
        if not recs:
            continue
        csm_r = sorted([r for r in recs if r.get("flux_reliable") and r.get("csm_candidate") and r["flux"] > 0],
                       key=lambda r: r["phase"])
        oth_r = sorted([r for r in recs if not (r.get("flux_reliable") and r.get("csm_candidate")) and r["flux"] > 0],
                       key=lambda r: r["phase"])
        if csm_r:
            any_pos = True
            a0.errorbar([r["phase"] for r in csm_r], [r["flux"] for r in csm_r],
                        yerr=[r["flux_err"] or 0.0 for r in csm_r],
                        fmt=f"{mkr}-", color=col, ms=4.8, lw=1.2, capsize=2, label=lab)
        if oth_r:
            any_pos = True
            a0.plot([r["phase"] for r in oth_r], [r["flux"] for r in oth_r], mkr,
                    mfc="none", mec=col, mew=1.1, ms=5.2, alpha=0.8, label=f"{lab} (non-CSM/P-Cyg)")
    if any_pos:
        all_ph = [r["phase"] for r in (mg2 + lya) if r["flux"] > 0 and r["phase"] > 0]
        a0.set_yscale("log")
        if len(all_ph) >= 2 and (max(all_ph) / max(min(all_ph), 0.5) >= 2.5):
            a0.set_xscale("log")
        else:
            a0.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(5))
        a0.legend(fontsize=7.2, frameon=False)
    else:
        a0.set_xticks([]); a0.set_yticks([])
        a0.text(0.5, 0.5, "No positive emission detections", transform=a0.transAxes,
                ha="center", va="center", fontsize=8.5, color="0.45")
    a0.set_xlabel("Rest-Frame Phase (d)")
    a0.set_ylabel(r"Integrated Flux ($10^{-15}\ \mathrm{erg\ s^{-1}\ cm^{-2}}$)")
    a0.set_title(f"{sn} Line Flux", fontsize=9.5)

    for ax, prof_list, title_tag in ((a1, mg2_prof, "Mg II 2800 Profiles"),
                                     (a2, lya_prof, r"Ly$\alpha$ 1216 Profiles")):
        csm_p = [p for p in prof_list if p[6].get("flux_reliable") and p[6].get("csm_candidate") and not p[6].get("pcygni")]
        ax.axhline(0.0, color="0.65", lw=0.7, zorder=0)
        ax.axvline(0.0, color="0.55", lw=0.7, ls=":", zorder=0)
        if not csm_p:
            ax.text(0.5, 0.5, "No reliable CSM emission epochs", transform=ax.transAxes,
                    ha="center", va="center", fontsize=8.5, color="0.45")
        else:
            use_cbar = len(csm_p) > 6
            if use_cbar:
                phs = [max(1.0, float(p[0])) for p in csm_p]
                cnorm = matplotlib.colors.LogNorm(vmin=min(phs), vmax=max(max(phs), min(phs) * 1.1))
            for idx_p, (ph, vv, fc_raw, fc_norm_ref, instr, pth, _rec) in enumerate(csm_p):
                vs, fs, dv_m = _smooth_with_gap_breaks(vv, fc_raw, win_kms=800.0)
                _, fs_ref, _ = _smooth_with_gap_breaks(vv, fc_norm_ref, win_kms=800.0)
                if vs is None or fs_ref is None:
                    continue
                core_m = np.isfinite(vs) & np.isfinite(fs_ref) & (vs >= -9000.0) & (vs <= 5000.0)
                pk = float(np.nanmax(fs_ref[core_m])) if core_m.any() else float(np.nanmax(fs_ref))
                if not np.isfinite(pk) or pk <= 0:
                    continue
                col = plt.cm.viridis(cnorm(max(1.0, float(ph)))) if use_cbar else _OKABE_ITO[idx_p % len(_OKABE_ITO)]
                if instr in ("G130M", "G160M") and dv_m < 15.0:
                    # faint 6-px COS 1-resel backdrop behind the 800 km/s smoothed profile
                    fin_r = np.isfinite(vv) & np.isfinite(fc_raw)
                    vr, fr = vv[fin_r], fc_raw[fin_r]
                    nb = len(vr) // 6
                    if nb >= 10:
                        vb6 = np.mean(vr[:nb * 6].reshape(nb, 6), axis=1)
                        fb6 = np.mean(fr[:nb * 6].reshape(nb, 6), axis=1) / pk
                        ax.plot(vb6 / 1e3, fb6, color=col, lw=0.45, alpha=0.22, zorder=1)
                lab_p = None if use_cbar else f"d{ph:.0f}"
                ax.plot(vs / 1e3, fs / pk, color=col, lw=1.25, label=lab_p, zorder=2)
            if use_cbar:
                sm = plt.cm.ScalarMappable(cmap="viridis", norm=cnorm); sm.set_array([])
                cb = fig.colorbar(sm, ax=ax, pad=0.02, fraction=0.046)
                cb.set_label("Rest-Frame Phase (d)", fontsize=8)
                cb.ax.tick_params(labelsize=7)
            else:
                ax.legend(fontsize=7.2, frameon=False, loc="upper right")
        ax.set_xlim(-11.5, 10.5)
        ax.set_ylim(-0.18, 1.18)
        ax.set_xlabel(r"Velocity ($10^3\ \mathrm{km\ s^{-1}}$)")
        ax.set_ylabel("Normalized Continuum-Subtracted Flux")
        ax.set_title(f"{sn} {title_tag}", fontsize=9.5)

    os.makedirs(plotdir, exist_ok=True)
    fig.tight_layout()
    _savefig(fig, os.path.join(plotdir, f"{sn}_emission_summary.png"), dpi=130)
    plt.close(fig)


def compute_emission(sn):
    z, mw, host = zof(sn), ebvof(sn), hostof(sn)
    host_err = hosterrof(sn)
    host_rv = hostrvof(sn)
    rv_cur = hostrv_is_curated(sn)
    ext_mg2 = extinction_frac_err(MG2, z, mw, host, host_err, host_rv, rv_cur)
    ext_lya = extinction_frac_err(LYA, z, mw, host, host_err, host_rv, rv_cur)

    mg2, lya, seen = [], [], set()
    mg2_prof, lya_prof = [], []
    plotdir = os.path.join(OUT, sn, "emission")
    for old in glob.glob(os.path.join(plotdir, "*_diag.png")) + glob.glob(os.path.join(plotdir, "*_emission_summary.png")):
        try:
            os.remove(old)
        except OSError:
            pass

    for pf in sorted(glob.glob(f"{OUT}/{sn}/**/*_native.txt", recursive=True), key=phase_of):
        pth = pf.replace("\\", "/")
        ph = phase_of(pth)
        if "epochcoadd" in pth or "/epochs/" in pth or not np.isfinite(ph):
            continue
        instr = next((g for g in EMIS_GRATINGS + ECHELLE_GRATINGS if f"/{g}/" in pth), "?")
        if instr in ECHELLE_GRATINGS:
            continue
        w, f, e = load_spec(pf, z)
        fac = deredden(w, z, mw, host, host_rv)
        f = f * fac; e = e * fac
        fin = np.isfinite(f)
        if fin.sum() < 40:
            continue
        w_fin = w[fin]

        if w_fin.min() < 2680 and w_fin.max() > 2900 and ("mg", round(ph)) not in seen:
            seen.add(("mg", round(ph)))
            win = MG2_WINDOW.get(sn.upper(), _MG2_DEFAULT)
            vcont_mg2 = (-18500, 18500) if win[1] > 6500 else (-16000, 16000)
            bf = bostroem_flux(w, f, e=e, lam0=MG2, vline=win, vcont=vcont_mg2, deg=1, z=z, instr=instr)
            if np.isfinite(bf["F"]):
                prof = _fit_profiles(bf, instr, path=pth)
                vphot = _vphot_normalized(w, f, MG2) if (prof and prof.get("pcygni")) else None
                syst = _flux_syst(w, f, MG2, win, vcont_mg2, 1, bf["F"], z=z, instr=instr)
                rec = _emis_rec(sn, bf, ph, instr, ext_frac=ext_mg2, prof=prof, vphot=vphot, syst_err=syst)
                if rec:
                    allow_v = bool(rec["flux_reliable"] and rec["csm_candidate"])
                    rec.update(_diag_keys(bf, w, f, MG2, win, 1, z, (-14000, max(9000, win[1] + 2000)), instr=instr, allow_velocities=allow_v))
                    mg2.append(rec)
                    _emis_diag(bf, prof, sn, instr, ph, "Mg II", plotdir, rec=rec)
                    em_m = (bf["v"] >= -11500) & (bf["v"] <= 10500)
                    mg2_prof.append((ph, bf["v"][em_m], bf["fc"][em_m], bf["fc_ism"][em_m], instr, pth, rec))

        if w_fin.min() < 1185 and w_fin.max() > 1270 and ("ly", round(ph)) not in seen:
            seen.add(("ly", round(ph)))
            fly = _airglow_subtract(w, f, z, _airglow_bg(pth, w, z))
            bf = bostroem_flux(w, fly, e=e, lam0=LYA, vline=_LYA_DEFAULT, vcont=(-13000, 13000), deg=0, z=z, instr=instr)
            if np.isfinite(bf["F"]):
                prof = _fit_profiles(bf, instr, path=pth)
                vphot = _vphot_normalized(w, fly, LYA) if (prof and prof.get("pcygni")) else None
                syst = _flux_syst(w, fly, LYA, _LYA_DEFAULT, (-13000, 13000), 0, bf["F"],
                                  z=z, instr=instr, airglow_diff=bf.get("airglow_bridge_diff", 0.0))
                rec = _emis_rec(sn, bf, ph, instr, ext_frac=ext_lya, prof=prof, vphot=vphot, syst_err=syst)
                if rec:
                    allow_v = bool(rec["flux_reliable"] and rec["csm_candidate"])
                    rec.update(_diag_keys(bf, w, fly, LYA, _LYA_DEFAULT, 0, z, (-13000, 8000), instr=instr, allow_velocities=allow_v))
                    if not rec["pcygni"] and rec["flux_reliable"]:
                        rec.update(_ismcorr_keys(w, bf, sn, z=z, ebv_mw=mw))
                    lya.append(rec)
                    _emis_diag(bf, prof, sn, instr, ph, "Lya", plotdir, rec=rec)
                    em_l = (bf["v"] >= -11500) & (bf["v"] <= 10500)
                    lya_prof.append((ph, bf["v"][em_l], bf["fc"][em_l], bf["fc"][em_l], instr, pth, rec))

    if mg2 or lya:
        _emis_summary(sn, mg2, lya, mg2_prof, lya_prof, plotdir)
    elif os.path.isdir(plotdir) and not os.listdir(plotdir):
        try:
            os.rmdir(plotdir)
        except OSError:
            pass
    return mg2, lya


def build_emission(sn):
    mg2, lya = compute_emission(sn)
    peak = max((r["flux"] for r in mg2 + lya), default=0.0)
    flags = []
    if "1987A" in sn.upper() or peak > 1e4:
        flags.append("flux_scale_outlier: nearby/resolved object (aperture-dependent flux, not comparable to extragalactic SNe)")
    prod = {
        "sn": sn.upper(),
        "sn_type": tnstype(sn),
        "generated": datetime.date.today().isoformat(),
        "flags": flags,
        "provenance": {
            "z": zof(sn), "ebv_mw": ebvof(sn), "host_ebv": hostof(sn), "host_ebv_src": hostsrc(sn),
            "host_rv": hostrvof(sn),
            "dered": "F19; MW SF11 (Rv=3.1 at observed wvl) + host (Rv=host_rv at rest); extinction uncertainty reported separately in flux_err_ext",
            "flux_units": "1e-15 erg s-1 cm-2",
            "mg2_zero_point_A": MG2,
            "emission_method": "direct un-notched continuum-subtracted integral (flux); secondary narrow MW+Host LSF ISM-bridged integral on Mg II (flux_ism_mg2)",
            "emission_classification": "csm_candidate=true isolates astrophysical CSM interaction candidates from Type Ia/Ib/c/SLSN-I photospheres, resolved remnants, and early Type II hot-continuum/plateau photospheres (recorded in emission_origin).",
            "velocity_estimators": "hybrid v_cds_primary: uses v_blue_wall (steep-wall tangent footpoint anchored on the v < +500 km/s approaching horn, referenced to 2796.352 A vacuum) when peak_snr_res >= 12, and falls back to shelf-gated v_blue99 when 6 <= peak_snr_res < 12 (recorded in v_cds_source). Both estimators are preserved alongside with e_scat_or_thick_flag marking |v_blue99 - v_blue_wall| > 1500 km/s.",
            "lya_ismcorr": "F_ismcorr divides out two-screen foreground H I transmission (Galactic z=0 from SF11 E(B-V) + host z=z_SN from ism_columns.csv or ism_reliable lya_nhi_summary.csv) and bridges the opaque T<=0.3 core across 5-px clean shoulders so F_ismcorr >= flux.",
            "shell_model": "four shape models (gaussian, lorentzian, skew, kwok) fit with DER_SNR pixel weights and evaluated via resolution-element-adjusted BIC (N_eff = N / px_per_resel).",
        },
        "emission": {"mg2": mg2, "lya": lya},
    }
    dst = os.path.join(OUT, sn, f"{sn}_emission.json")
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if mg2 or lya:
        os.makedirs(os.path.join(OUT, sn, "emission"), exist_ok=True)
    with open(dst, "w") as fh:
        json.dump(prod, fh, indent=2)
    return prod, dst


def summary_row(prod):
    mg2 = prod["emission"]["mg2"]; lya = prod["emission"]["lya"]
    csm_mg2 = [r for r in mg2 if r.get("flux_reliable") and r.get("csm_candidate")]
    csm_lya = [r for r in lya if r.get("flux_reliable") and r.get("csm_candidate")]
    peak = max((r["flux"] for r in mg2 if r.get("flux_reliable")), default=None)
    return {
        "sn": prod["sn"], "sn_type": prod["sn_type"], "z": prod["provenance"]["z"],
        "ebv_mw": prod["provenance"]["ebv_mw"], "host_ebv": prod["provenance"]["host_ebv"],
        "n_mg2_epochs": len(mg2), "n_mg2_csm": len(csm_mg2),
        "n_mg2_kwok": sum(1 for r in mg2 if r.get("best_model") == "kwok"),
        "n_mg2_pcygni": sum(1 for r in mg2 if r.get("pcygni")),
        "n_lya_epochs": len(lya), "n_lya_csm": len(csm_lya),
        "mg2_peak_e15": peak, "flag": ";".join(prod["flags"]),
    }


def main(names):
    subset = bool(names)
    if not names:
        names = sorted(d for d in os.listdir(OUT)
                       if os.path.isdir(os.path.join(OUT, d))
                       and glob.glob(f"{OUT}/{d}/**/*_native.txt", recursive=True))
    summ = []
    for sn in names:
        if sn.upper() not in cat:
            continue
        prod, dst = build_emission(sn)
        summ.append(summary_row(prod))
        nmg, nly = len(prod["emission"]["mg2"]), len(prod["emission"]["lya"])
        ncsm = sum(1 for r in prod["emission"]["mg2"] + prod["emission"]["lya"] if r.get("flux_reliable") and r.get("csm_candidate"))
        print(f"  {sn:16s} mg2={nmg:2d} lya={nly:2d} (csm_rel={ncsm:2d}) -> {os.path.relpath(dst, ROOT)}")

    if subset:
        all_rows = []
        for jf in sorted(glob.glob(os.path.join(OUT, "*", "*_emission.json"))):
            try:
                with open(jf) as jfh:
                    all_rows.append(summary_row(json.load(jfh)))
            except Exception:
                pass
        all_rows.sort(key=lambda r: r.get("sn", ""))
        write_rows = all_rows
    else:
        write_rows = summ

    if write_rows:
        with open(SUMMARY, "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(write_rows[0].keys()))
            wr.writeheader(); wr.writerows(write_rows)
        print(f"\nsummary -> {os.path.relpath(SUMMARY, ROOT)} ({len(write_rows)} sne)")


if __name__ == "__main__":
    import sys
    main(sys.argv[1:])
