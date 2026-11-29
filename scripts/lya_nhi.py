#!/usr/bin/env python3
# automated N(HI) measurement from two-screen (MW z=0 + host z=z_SN) damped Lya absorption
# on early (phase < 50 d) photospheric-backlight G140L spectra.
# model: F(w_rest) = (c0 + c1*(w_rest - 1215.67)) * exp(-tau_MW(w_obs) - tau_host(w_rest, logN_host, b=25, vabs))
# where logN_MW is fixed from Galactic E(B-V)_SF11 via Bohlin+1978 N(HI) = 5.8e21 * E(B-V).
# masks observed-frame geocoronal airglow (1210-1221 A and O I 1298-1310 A), keeps all finite pixels
# (including f <= 0 in black troughs to avoid upward noise rectification) weighted by calibrated error,
# requires >= 5 unmasked pixels inside the Lya core (preventing gap fits when redshifted Lya lands in O I 1304),
# and flags Type IIn emission contamination and young-SN photospheric P-Cygni / gas-to-dust outliers.

import os, csv, glob, re, json, datetime
import numpy as np
from scipy.optimize import curve_fit
from scipy.special import wofz
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import plotstyle; plotstyle.apply()

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
from paths import OUT, CATALOG, LYA_NHI_SUMMARY as SUMMARY, host_ebv_map, phase_of_path

LYA0 = 1215.67
C_KMS = 2.99792458e5
F_LYA = 0.4164
GAMMA_LYA = 6.265e8
BOHLIN_K = 5.8e21       # atoms cm^-2 mag^-1 (Bohlin, Savage & Drake 1978)

FLUX_GATE = 0.1e-15
PHASE_MAX_CLEAN = 50
LOG_N_LO = 18.0
LOG_N_HI = 22.5
VABS_SYST_RANGE = 300.0

cat = {}
with open(CATALOG) as fh:
    for row in csv.DictReader(fh):
        cat[row["name"].upper()] = row
_HOST = host_ebv_map()


def _zof(sn):
    v = cat.get(sn.upper(), {}).get("z")
    return float(v) if v not in (None, "") else 0.0


def _ebv_mw(sn):
    v = cat.get(sn.upper(), {}).get("ebv")
    return float(v) if v not in (None, "") else 0.0


def _ebv_host(sn):
    return float(_HOST.get(sn.upper(), (0.0, None, ""))[0])


def _tnstype(sn):
    return cat.get(sn.upper(), {}).get("tns_type") or ""


def _der_snr_sig(f, w=None):
    fin = np.isfinite(f)
    if w is not None:
        fin &= np.isfinite(w)
    x = f[fin]
    if len(x) < 10:
        return 0.0
    d3 = np.abs(2.0 * x[2:-2] - x[:-4] - x[4:])
    if w is not None:
        wx = w[fin]
        dw_med = float(np.median(np.abs(np.diff(wx)))) or 1.0
        # exclude stencil triplets spanning masked airglow or segment gaps (> 3 * median pixel step)
        contiguous = (np.abs(wx[4:] - wx[:-4]) <= 6.5 * dw_med)
        d3 = d3[contiguous]
        if len(d3) < 6:
            return 0.0
    return float(1.4826 * np.median(d3) / np.sqrt(6.0))


def load_spec(path, z):
    d = np.loadtxt(path, comments="#")
    w_obs = d[:, 0]
    w_rest = w_obs / (1.0 + z)
    f = d[:, 1]
    e = d[:, 2] if d.shape[1] > 2 else np.full_like(f, np.nan)
    return w_rest, w_obs, f, e


def find_g140l(sn_dir):
    return sorted(
        [p.replace("\\", "/") for p in glob.glob(f"{OUT}/{sn_dir}/**/G140L/*_native.txt", recursive=True)
         if "epochcoadd" not in p and "/epochs/" not in p],
        key=lambda p: _phase_of(p) or 1e9
    )


def _phase_of(path):
    ph = phase_of_path(path, cat)
    return float(ph) if np.isfinite(ph) else None


def backlight_flux(path, z):
    try:
        w, _, f, _ = load_spec(path, z)
        mask = (w > 1225) & (w < 1290) & np.isfinite(f) & (f > 0)
        return float(np.nanmedian(f[mask])) if mask.sum() >= 5 else None
    except Exception:
        return None


def lya_tau(w, logN, b=25.0, vabs=0.0):
    if logN is None or not np.isfinite(logN) or logN <= 10.0:
        return np.zeros_like(w, dtype=float)
    lam0 = LYA0 * (1.0 + vabs / C_KMS)
    dlD = lam0 * b / C_KMS
    x = (w - lam0) / dlD
    a = GAMMA_LYA * (lam0 * 1e-8) / (4.0 * np.pi * (b * 1e5))
    return 1.4973e-15 * (10.0 ** logN) * F_LYA * lam0 / b * np.real(wofz(x + 1j * a))


def _valid_fit_mask(w_rest, w_obs, f, wlo, whi, maskcore=None):
    # keep ALL finite pixels (including f <= 0 inside black troughs); mask observed geocoronal airglow
    # and rest-frame N V 1232-1248 A P-Cygni emission shoulder.
    m = (w_rest > wlo) & (w_rest < whi) & np.isfinite(f)
    m &= ~((w_obs >= 1210.0) & (w_obs <= 1221.0))
    m &= ~((w_obs >= 1298.0) & (w_obs <= 1310.0))
    m &= ~((w_rest >= 1232.0) & (w_rest <= 1248.0))
    if maskcore is not None:
        m &= ~((w_rest > maskcore[0]) & (w_rest < maskcore[1]))
    return m


def fit_nhi(w, f, e=None, z=0.0, logN_mw=None, logN0=20.3, b=25.0, vabs=0.0, wlo=1188, whi=1252, maskcore=None):
    w_obs = w * (1.0 + z)
    mask = _valid_fit_mask(w, w_obs, f, wlo, whi, maskcore=maskcore)
    # mandatory core + flank pixel coverage check (prevents fitting across a 16 A geocoronal O I mask hole)
    if maskcore is None:
        n_core = int(((w > 1204.0) & (w < 1227.0) & mask).sum())
        if n_core < 5:
            return None, None
    n_blue = int(((w >= wlo) & (w <= 1204.0) & mask).sum())
    n_red = int(((w >= 1227.0) & (w <= whi) & mask).sum())
    if mask.sum() < 15 or n_blue < 5 or n_red < 5:
        return None, None

    wm, w_obsm, fm = w[mask], w_obs[mask], f[mask]
    A0 = float(np.nanpercentile(fm[fm > 0], 95)) if (fm > 0).any() else 0.0
    if A0 <= 0:
        return None, None

    # compute Stoehr+2008 DER_SNR noise strictly on the continuum flanks (excluding the black damped core)
    flank_m = ((wm < 1202.0) | (wm > 1228.0)) & np.isfinite(fm)
    if flank_m.sum() < 8:
        return None, None
    dsig = _der_snr_sig(fm[flank_m], w=wm[flank_m]) or _der_snr_sig(fm, w=wm) or (0.1 * A0)
    # require continuum backlight median SNR >= 2.2 per pixel (prevents fitting zero-bounded noise across airglow gaps)
    if dsig > 0 and float(np.nanmedian(fm[flank_m])) / dsig < 2.2:
        return None, None
    if e is not None and np.any(np.isfinite(e[mask]) & (e[mask] > 0)):
        em = np.where(np.isfinite(e[mask]) & (e[mask] > 0), e[mask], dsig)
        em = np.maximum(em, 0.25 * dsig)
    else:
        em = np.full_like(fm, dsig)

    tau_mw = lya_tau(w_obsm, logN_mw, b=25.0, vabs=0.0) if (logN_mw is not None and z > 0.0005) else 0.0

    def model(w_, c0, c1, c2, logN_):
        cont = c0 + c1 * (w_ - LYA0) + c2 * (w_ - LYA0) ** 2
        return cont * np.exp(-tau_mw - lya_tau(w_, logN_, b, vabs))

    # nearly linear local continuum (|c2| <= 4e-5 A^-2) so c2 cannot arch upward into N V / photospheric bumps
    p0 = [max(0.2, float(np.nanmedian(fm[fm > 0]) / A0)), 0.0, 0.0, np.clip(logN0, LOG_N_LO + 0.2, LOG_N_HI - 0.2)]
    bounds = ([0.05, -0.05, -4.0e-5, LOG_N_LO], [2.5, 0.05, 4.0e-5, LOG_N_HI])
    try:
        popt, _ = curve_fit(model, wm, fm / A0, p0=p0, sigma=em / A0, absolute_sigma=False,
                            bounds=bounds, maxfev=80000)
    except Exception:
        return None, None

    logN_fit = float(popt[3])
    pred = model(wm, *popt)
    resid = fm / A0 - pred
    rms_resid = float(np.sqrt(np.nanmean(resid ** 2)))
    return logN_fit, rms_resid


def _check_pcygni_or_dust_outlier(w, w_obs, f, z, logN_host, logN_mw, ebv_tot, sn_type):
    # flag broad SN photospheric P-Cygni troughs (Si III 1206 + Lya P-Cygni in young Type II/Ib/c/SLSN)
    # that masquerade as extreme foreground DLAs far above the sightline dust column.
    n_tot = (10.0 ** logN_host) + (10.0 ** logN_mw if (logN_mw and z > 0.0005) else 0.0)
    ebv_eff = max(ebv_tot, 0.015)
    gdr_ratio = (n_tot / ebv_eff) / BOHLIN_K    # multiple of standard Bohlin+1978 gas-to-dust ratio
    # check blue-vs-red asymmetry: a symmetric damped Voigt wing depresses [1195, 1207] and [1224, 1236] equally,
    # whereas a Blueshifted SN P-Cygni trough (v ~ -8000 to -12000 km/s -> 1167-1183 A / Si III 1206) carves the blue side.
    m_b = (w >= 1192) & (w <= 1207) & np.isfinite(f) & ~((w_obs >= 1210) & (w_obs <= 1221))
    m_r = (w >= 1224) & (w <= 1236) & np.isfinite(f) & ~((w_obs >= 1298) & (w_obs <= 1310))
    asym = 1.0
    if m_b.sum() >= 3 and m_r.sum() >= 3:
        fb = max(0.0, float(np.nanmedian(f[m_b])))
        fr = max(1e-30, float(np.nanmedian(f[m_r])))
        asym = fb / fr
    t_up = sn_type.upper()
    is_slsn_or_ic = ("SLSN" in t_up) or ("IC" in t_up) or ("IBN" in t_up)
    pcyg = (gdr_ratio > 6.0 and asym < 0.55) or (gdr_ratio > 10.0) or (is_slsn_or_ic and logN_host > 21.0 and gdr_ratio > 4.0)
    return bool(pcyg), round(float(gdr_ratio), 2), round(float(asym), 2)


def _diag_plot(sn, w, w_obs, f, e, z, logN_host, logN_mw, syst, ph, outdir, reliable, flag_reason=""):
    mask = _valid_fit_mask(w, w_obs, f, 1175, 1275)
    if mask.sum() < 15:
        return None
    wm, w_obsm, fm = w[mask], w_obs[mask], f[mask]
    A0 = float(np.nanpercentile(fm[fm > 0], 95)) if (fm > 0).any() else 1.0
    tau_mw_m = lya_tau(w_obsm, logN_mw, 25.0, 0.0) if (logN_mw and z > 0.0005) else 0.0

    def model_c(w_, c0, c1, c2):
        return (c0 + c1 * (w_ - LYA0) + c2 * (w_ - LYA0) ** 2) * np.exp(-tau_mw_m - lya_tau(w_, logN_host, 25.0, 0.0))

    try:
        popt, _ = curve_fit(model_c, wm, fm / A0, p0=[0.8, 0.0, 0.0],
                            bounds=([0.05, -0.05, -4.0e-5], [2.5, 0.05, 4.0e-5]), maxfev=40000)
    except Exception:
        return None
    cont = (popt[0] + popt[1] * (w - LYA0) + popt[2] * (w - LYA0) ** 2) * A0
    tau_mw_all = lya_tau(w_obs, logN_mw, 25.0, 0.0) if (logN_mw and z > 0.0005) else 0.0
    full = cont * np.exp(-tau_mw_all - lya_tau(w, logN_host, 25.0, 0.0))
    sel = (w > 1165) & (w < 1285)
    fig, ax = plt.subplots(figsize=(9, 4))
    ax.plot(w[sel], f[sel] * 1e15, "k", lw=0.8, label=f"{sn} G140L d{ph:.0f}")
    ax.plot(w[sel], cont[sel] * 1e15, "--", color="tab:blue", lw=1.2, label="fitted continuum")
    tag = "" if reliable else f" [FLAGGED: {flag_reason or 'unreliable'}]"
    ax.plot(w[sel], full[sel] * 1e15, "-", color="crimson", lw=1.8,
            label=f"MW+host Voigt logN_host={logN_host:.2f}+-{syst:.2f}{tag}")
    ax.axvline(LYA0, color="0.6", ls=":")
    ax.axvspan(1188, 1252, color="gold", alpha=0.06, label="fit window")
    fin = f[sel & np.isfinite(f)] * 1e15
    hi_y = float(np.nanpercentile(fin, 98)) * 1.2 if len(fin) else 5.0
    ax.set_xlim(1165, 1285); ax.set_ylim(min(-0.5, -0.1 * hi_y), max(0.5, hi_y))
    ax.set_xlabel(r"rest $\lambda$ [$\AA$]"); ax.set_ylabel(r"$F_\lambda$ [$10^{-15}$]"); ax.legend(fontsize=7)
    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, f"{sn}_lya_nhi_fit.png")
    fig.tight_layout(); fig.savefig(out, dpi=110); plt.close(fig)
    return out


def run_catalog(names=None):
    if not names:
        # clean stale *_lya_nhi.json and *_lya_nhi_fit.png orphans before rebuilding
        for old_j in glob.glob(os.path.join(OUT, "*", "*_lya_nhi.json")) + \
                     glob.glob(os.path.join(OUT, "*", "absorption", "*_lya_nhi_fit.png")):
            try:
                os.remove(old_j)
            except OSError:
                pass

    sne_dirs = sorted(d for d in os.listdir(OUT) if os.path.isdir(os.path.join(OUT, d)) and d.upper() in cat)
    if names:
        names_up = {n.upper() for n in names}
        sne_dirs = [d for d in sne_dirs if d.upper() in names_up]

    summ = []
    for sn_dir in sne_dirs:
        sn_up = sn_dir.upper()
        if "1987A" in sn_up:
            continue
        z = _zof(sn_dir)
        ebv_mw = _ebv_mw(sn_dir)
        ebv_host = _ebv_host(sn_dir)
        logN_mw = float(np.log10(max(1e18, BOHLIN_K * ebv_mw))) if ebv_mw > 0 else 18.0
        paths_g = find_g140l(sn_dir)
        if not paths_g:
            continue

        result = None
        for p in paths_g:
            ph = _phase_of(p)
            if ph is None or ph > PHASE_MAX_CLEAN:
                continue
            bl = backlight_flux(p, z)
            if bl is None or bl < FLUX_GATE:
                continue
            w, w_obs, f, e = load_spec(p, z)
            logN, rms = fit_nhi(w, f, e=e, z=z, logN_mw=logN_mw, vabs=0.0)
            if logN is None or not (LOG_N_LO + 0.1 < logN < LOG_N_HI - 0.1):
                continue
            if rms is not None and rms > 0.45:
                continue

            logN_lo, _ = fit_nhi(w, f, e=e, z=z, logN_mw=logN_mw, logN0=logN, vabs=-VABS_SYST_RANGE)
            logN_hi, _ = fit_nhi(w, f, e=e, z=z, logN_mw=logN_mw, logN0=logN, vabs=+VABS_SYST_RANGE)
            syst_v = 0.5 * abs((logN_lo if logN_lo is not None else logN) - (logN_hi if logN_hi is not None else logN))
            # scale core mask half-width to the Voigt saturated core (FWHM_sat ~ 1.6 A * sqrt(N / 1e20))
            # so weak-damping columns (logN < 20) retain their wings instead of pegging at LOG_N_LO=18.0.
            core_hw = float(np.clip(1.2 * np.sqrt((10.0 ** logN) / 1e20), 0.7, 3.5))
            logN_w, _ = fit_nhi(w, f, e=e, z=z, logN_mw=logN_mw, logN0=logN, wlo=1170, whi=1280,
                                maskcore=(LYA0 - core_hw, LYA0 + core_hw))
            syst_win = abs((logN_w if logN_w is not None else logN) - logN)
            syst = max(0.08, float(np.hypot(syst_v, syst_win)))

            sntype = _tnstype(sn_dir)
            iin = "IIN" in sntype.upper().replace(" ", "")
            pcyg_flag, gdr_ratio, asym = _check_pcygni_or_dust_outlier(w, w_obs, f, z, logN, logN_mw, ebv_mw + ebv_host, sntype)
            unconstrained = syst > 0.85
            ism_rel = (not iin) and (not pcyg_flag) and (not unconstrained)
            reasons = []
            if iin:
                reasons.append("IIn emission")
            if pcyg_flag:
                reasons.append("P-Cygni/GDR")
            if unconstrained:
                reasons.append("unconstrained")
            flag_reason = "+".join(reasons)
            n_tot = (10.0 ** logN) + ((10.0 ** logN_mw) if z > 0.0005 else 0.0)
            logN_tot = float(np.log10(n_tot))
            grating_src = "COS_G140L" if "/COS/" in p else "G140L"

            result = {
                "sn": sn_up,
                "sn_type": sntype,
                "generated": datetime.date.today().isoformat(),
                "grating": grating_src,
                "phase": ph,
                "logN_HI": round(logN, 3),
                "logN_HI_mw": round(logN_mw, 3),
                "logN_HI_tot": round(logN_tot, 3),
                "logN_HI_err": round(syst, 3),
                "logN_HI_syst_vabs": round(syst_v, 3),
                "logN_HI_syst_window": round(syst_win, 3),
                "emission_contam": bool(iin),
                "pcygni_contam": bool(pcyg_flag),
                "unconstrained": bool(unconstrained),
                "ism_reliable": bool(ism_rel),
                "flag_reason": flag_reason or None,
                "gas_to_dust_vs_mw": gdr_ratio,
                "wing_asymmetry": asym,
                "backlight_flux_e15": round(bl * 1e15, 3),
                "rms_resid": round(rms, 4) if rms is not None else None,
                "method": "two-screen (MW z=0 fixed from SF11 E(B-V) + host vabs=0) error-weighted damped Lya Voigt fit; geocoronal airglow masked",
                "note": "ism_reliable=false marks Type IIn emission contamination, young-SN photospheric P-Cygni / gas-to-dust outliers, or unconstrained wings.",
            }
            break

        if result is None:
            if names:
                for stale in (os.path.join(OUT, sn_dir, f"{sn_dir}_lya_nhi.json"),
                              os.path.join(OUT, sn_dir, "absorption", f"{sn_up}_lya_nhi_fit.png")):
                    if os.path.exists(stale):
                        os.remove(stale)
            continue

        sn_out = os.path.join(OUT, sn_dir, f"{sn_dir}_lya_nhi.json")
        os.makedirs(os.path.dirname(sn_out), exist_ok=True)
        png = _diag_plot(sn_up, w, w_obs, f, e, z, result["logN_HI"], logN_mw, result["logN_HI_err"],
                         ph, os.path.join(OUT, sn_dir, "absorption"), result["ism_reliable"], flag_reason=flag_reason)
        if png:
            result["diag_plot"] = os.path.relpath(png, OUT).replace("\\", "/")
        with open(sn_out, "w") as fh:
            json.dump(result, fh, indent=2)
        summ.append(result)
        rel_tag = "OK" if result["ism_reliable"] else f"FLAGGED({flag_reason})"
        print(f"  {sn_dir:16s} d{result['phase']:5.0f}  logN_host={result['logN_HI']:.2f} (tot={result['logN_HI_tot']:.2f}) +- {result['logN_HI_err']:.2f}  [{rel_tag}]")

    # when invoked for specific SNe, rebuild SUMMARY from all *_lya_nhi.json sidecars so other SNe are preserved
    if names:
        all_rows = []
        for jf in sorted(glob.glob(os.path.join(OUT, "*", "*_lya_nhi.json"))):
            try:
                with open(jf) as jfh:
                    all_rows.append(json.load(jfh))
            except Exception:
                pass
        all_rows.sort(key=lambda r: r.get("sn", ""))
        write_rows = all_rows
    else:
        write_rows = summ

    cols = ["sn", "sn_type", "grating", "phase", "logN_HI", "logN_HI_mw", "logN_HI_tot", "logN_HI_err",
            "logN_HI_syst_vabs", "logN_HI_syst_window", "emission_contam", "pcygni_contam", "unconstrained",
            "ism_reliable", "gas_to_dust_vs_mw", "backlight_flux_e15", "rms_resid", "generated"]
    with open(SUMMARY, "w", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        wr.writeheader()
        if write_rows:
            wr.writerows(write_rows)
    print(f"\nsummary -> {os.path.relpath(SUMMARY, ROOT)} ({len(write_rows)} sne, {sum(bool(r.get('ism_reliable')) for r in write_rows)} ism_reliable)")
    return summ


if __name__ == "__main__":
    import sys
    run_catalog(sys.argv[1:] or None)
