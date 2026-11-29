#!/usr/bin/env python3
# per-source ABSORPTION / ISM products for the public repo (foreground metal columns + metallicity).
# fixes: uses multi-epoch adopted mean(N) columns (logN_FeII_adopted, b_adopted, and multi-epoch ion averages),
# filters automated lya_nhi_summary to ism_reliable rows, preserves full logN_HI_err, and propagates
# hypot(err_ion, err_HI) into automated [X/H] uncertainties.

import os, csv, glob, re, json, datetime
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
from paths import OUT, CATALOG, ISM_SUMMARY
from paths import ABSORPTION_SUMMARY as SUMMARY
ABS_TAB = os.path.join(ROOT, "reference", "ism_columns.csv")
NHI_SUM = os.path.join(ROOT, "catalog", "lya_nhi_summary.csv")

_SOLAR_REF = {"Fe II": -4.50, "Zn II": -7.44, "Mn II": -6.57, "Cr II": -6.36}
_ION_ERR_GATE = 0.5

cat = {}
with open(CATALOG) as fh:
    for row in csv.DictReader(fh):
        cat[row["name"].upper()] = row


def _catf(sn, key):
    v = cat[sn.upper()].get(key)
    return float(v) if v not in (None, "") else 0.0


zof = lambda sn: _catf(sn, "z")
tnstype = lambda sn: cat[sn.upper()].get("tns_type") or ""


def load_nhi_summary():
    d = {}
    try:
        with open(NHI_SUM) as fh:
            for row in csv.DictReader(fh):
                if str(row.get("ism_reliable", "True")).strip().lower() == "false":
                    continue
                d[row["sn"].upper()] = row
    except FileNotFoundError:
        pass
    return d


def load_cog_summary():
    adopted = {}
    try:
        with open(ISM_SUMMARY) as fh:
            for row in csv.DictReader(fh):
                a = row.get("adopted") or ""
                if a == "yes" or a.startswith("mean"):
                    adopted[row["sn"]] = row
    except FileNotFoundError:
        pass
    return adopted


def _read_one_cog_csv(pat):
    ions = {}
    with open(pat) as fh:
        for row in csv.DictReader(fh):
            if row["ion"] == "H I":
                continue
            ions[row["ion"]] = {
                "logN": float(row["logN"]) if row.get("logN") else None,
                "logN_err": float(row["logN_err"]) if row.get("logN_err") else None,
                "n_lines": int(row["n_lines"]) if row.get("n_lines") else 0,
                "limit": row.get("limit", "").strip() == ">",
                "eligible": row.get("adopted_eligible", "") == "yes",
            }
    return ions


def load_cog_ions(sn_dir, cog_row):
    ismdir = os.path.join(OUT, sn_dir, "absorption")
    if not os.path.isdir(ismdir):
        return {}
    ad_mode = str(cog_row.get("adopted") or "")
    all_csvs = sorted(glob.glob(os.path.join(ismdir, f"{sn_dir}_*_day*_cog.csv")))
    if not all_csvs:
        return {}

    # if mean(N) multi-epoch adoption, average across all eligible *_cog.csv epochs!
    if ad_mode.startswith("mean"):
        elig_tabs = []
        for cp in all_csvs:
            t = _read_one_cog_csv(cp)
            if t.get("Fe II", {}).get("eligible"):
                elig_tabs.append(t)
        if len(elig_tabs) >= 2:
            merged = {}
            all_ions = sorted({ion for t in elig_tabs for ion in t})
            for ion in all_ions:
                recs = [t[ion] for t in elig_tabs if ion in t and t[ion]["logN"] is not None]
                if not recs:
                    continue
                lim = any(r["limit"] for r in recs)
                vals = [r["logN"] for r in recs]
                errs = [r["logN_err"] for r in recs if r["logN_err"] is not None and np.isfinite(r["logN_err"])]
                mean_v = float(np.mean(vals))
                if lim:
                    err_v = None
                else:
                    scat = float(np.std(vals, ddof=1)) if len(vals) >= 3 else (abs(vals[0] - vals[1]) / 2.0 if len(vals) == 2 else 0.0)
                    flr = float(np.sqrt(np.sum(np.square(errs))) / len(vals)) if len(errs) == len(vals) else (float(np.mean(errs)) if errs else 0.0)
                    err_v = max(scat, flr) if (scat > 0 or flr > 0) else None
                merged[ion] = {
                    "logN": mean_v,
                    "logN_err": err_v,
                    "n_lines": max(r["n_lines"] for r in recs),
                    "limit": lim,
                }
            # enforce exact agreement on Fe II with ism_cog_summary.csv
            if "Fe II" in merged and cog_row.get("logN_FeII_adopted") not in (None, ""):
                merged["Fe II"]["logN"] = float(cog_row["logN_FeII_adopted"])
                if cog_row.get("logN_FeII_adopted_err") not in (None, ""):
                    merged["Fe II"]["logN_err"] = float(cog_row["logN_FeII_adopted_err"])
            return merged

    grating = cog_row["grating"]
    phase = cog_row["phase"]
    ph_int = int(round(float(phase)))
    for pat in [
        os.path.join(ismdir, f"{sn_dir}_{grating}_day{ph_int}_cog.csv"),
        os.path.join(ismdir, f"{sn_dir}_{grating}_day{float(phase):.1f}_cog.csv"),
    ]:
        if os.path.exists(pat):
            break
    else:
        candidates = glob.glob(os.path.join(ismdir, f"{sn_dir}_{grating}_day*_cog.csv")) or all_csvs
        def _ph(p):
            m = re.search(r"_day([0-9.]+)_cog", p)
            return abs(float(m.group(1)) - float(phase)) if m else 1e9
        pat = min(candidates, key=_ph)
    raw = _read_one_cog_csv(pat)
    for v in raw.values():
        v.pop("eligible", None)
    return raw


def load_absorption_table():
    d = {}
    with open(ABS_TAB) as fh:
        lines = [ln for ln in fh if not ln.lstrip().startswith("#")]
    for row in csv.DictReader(lines):
        d.setdefault(row["sn"].upper(), []).append(row)
    return d


def _curated_block(rows):
    if not rows:
        return None
    cols, met = {}, {}
    b = nhi = dep = None
    for r in rows:
        q = r["quantity"].strip()
        val = float(r["value"]) if r.get("value") else None
        err = float(r["err"]) if r.get("err") else None
        note = r.get("note", "").strip()
        meth = r.get("method", "").strip()
        m = re.fullmatch(r"logN\((.+)\)", q)
        if q == "b_kms":
            b = val
        elif q == "logN(HI)" or (m and m.group(1) == "HI"):
            nhi = {"logN": val, "err": err, "method": meth, "note": note}
        elif q == "[Fe/Zn]":
            dep = {"value": val, "method": meth, "note": note}
        elif m:
            cols[m.group(1)] = {"logN": val, "logN_err": err, "method": meth, "note": note}
        elif q.startswith("[") and q.endswith("]"):
            met[q] = {"value": val, "err": err, "method": meth, "note": note}
    return {"b_kms": b, "columns": cols or None, "N_HI": nhi, "metallicity": met or None, "depletion": dep}


def build_absorption(sn_dir, cog_row, cog_ions, curated_rows, nhi_row=None, has_diag_only=False):
    has_cog = cog_row is not None
    curated = _curated_block(curated_rows) if curated_rows else None
    has_curated = curated is not None
    has_nhi_auto = nhi_row is not None

    if not has_cog and not has_curated and not has_nhi_auto:
        if not has_diag_only:
            return None, None
        block = {"note": "per-epoch diagnostic products in absorption/ dir; no adopted column",
                 "columns": None, "b_kms": None}
        prov = {"z": zof(sn_dir), "data_tier": "diagnostic_only",
                "method": "per-epoch CoG/AOD products in absorption/ dir; see individual *_cog.csv or *_aod.csv",
                "screen": "foreground ISM diagnostics available but adoption gate not met"}
        prod = {"sn": sn_dir.upper(), "sn_type": tnstype(sn_dir),
                "generated": datetime.date.today().isoformat(),
                "provenance": prov, "absorption": block}
        dst = os.path.join(OUT, sn_dir, f"{sn_dir}_absorption.json")
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        with open(dst, "w") as fh:
            json.dump(prod, fh, indent=2)
        return prod, dst

    block = {"note": "foreground MW+host ISM screen, blended at low-res"}

    if has_cog:
        b_use = cog_row.get("b_adopted") if cog_row.get("b_adopted") not in (None, "") else cog_row["b"]
        block["b_kms"] = round(float(b_use), 1)
        block["b_err"] = round(float(cog_row["b_err"]), 1) if cog_row.get("b_err") else None
        block["adopted_mode"] = cog_row.get("adopted") or "yes"
        block["anchored"] = True
        block["columns"] = {
            ion: {
                "logN": round(v["logN"], 3) if v["logN"] is not None else None,
                "logN_err": round(v["logN_err"], 3) if (v["logN_err"] is not None and np.isfinite(v["logN_err"])) else None,
                "n_lines": v["n_lines"],
                "limit": v["limit"],
            }
            for ion, v in cog_ions.items() if v["logN"] is not None
        }

    if has_curated:
        # only use curated b_kms / metal columns when automated multi-epoch CoG was not adopted,
        # so b_kms, b_err, adopted_mode, and columns stay self-consistent with ism_cog_summary.csv.
        if not has_cog:
            if curated["b_kms"] is not None:
                block["b_kms"] = curated["b_kms"]
                block["b_err"] = None
            if curated["columns"]:
                block["columns"] = curated["columns"]
        if curated["N_HI"]:
            block["N_HI"] = curated["N_HI"]
        # recompute [X/H] and [Fe/Zn] against adopted columns + N_HI so curated & CoG never drift
        cols_eff = block.get("columns") or {}
        nhi_eff = block.get("N_HI")
        if nhi_eff and nhi_eff.get("logN") is not None and cols_eff:
            logN_H = float(nhi_eff["logN"])
            err_H = float(nhi_eff.get("err") or 0.2)
            met_c = {}
            for ion, vals in cols_eff.items():
                if ion not in _SOLAR_REF or vals.get("logN") is None or vals.get("limit"):
                    continue
                e_ion = vals.get("logN_err")
                if e_ion is not None and float(e_ion) >= _ION_ERR_GATE:
                    continue
                xh = round(float(vals["logN"]) - logN_H - _SOLAR_REF[ion], 2)
                exh = round(float(np.hypot(float(e_ion or 0.0), err_H)), 2)
                met_c[f"[{ion.split()[0]}/H]"] = {
                    "value": xh, "err": exh,
                    "method": "logN(X)-logN(HI)-solar; quadrature(sigma_X, sigma_HI)",
                    "note": "MW+host sightline blend at low resolution",
                }
            if met_c:
                block["metallicity"] = met_c
        elif curated["metallicity"]:
            block["metallicity"] = curated["metallicity"]
        if "Fe II" in cols_eff and "Zn II" in cols_eff and not cols_eff["Fe II"].get("limit") and not cols_eff["Zn II"].get("limit"):
            ez = cols_eff["Zn II"].get("logN_err")
            if ez is None or float(ez) < _ION_ERR_GATE:
                fezn = round((float(cols_eff["Fe II"]["logN"]) - _SOLAR_REF["Fe II"]) - (float(cols_eff["Zn II"]["logN"]) - _SOLAR_REF["Zn II"]), 2)
                block["depletion"] = {"value": fezn, "method": "[Fe/H]-[Zn/H]", "note": "iron dust depletion relative to undepleted Zn"}
        elif curated["depletion"]:
            block["depletion"] = curated["depletion"]

    if has_nhi_auto and "N_HI" not in block:
        logN_HI = float(nhi_row.get("logN_HI_tot") or nhi_row["logN_HI"])
        err_HI = float(nhi_row["logN_HI_err"]) if nhi_row.get("logN_HI_err") not in (None, "") else float(nhi_row.get("logN_HI_syst_vabs") or 0.2)
        block["N_HI"] = {
            "logN": round(logN_HI, 3),
            "logN_host": float(nhi_row["logN_HI"]),
            "err": round(err_HI, 3),
            "logN_HI_syst_vabs": float(nhi_row["logN_HI_syst_vabs"]),
            "method": nhi_row.get("method", "automated damped Lya"),
            "source": "automated",
        }
        cols = block.get("columns") or {}
        met = {}
        for ion, vals in cols.items():
            if ion not in _SOLAR_REF:
                continue
            logN_ion = vals.get("logN")
            err_ion = vals.get("logN_err") if vals.get("logN_err") is not None else vals.get("err")
            if logN_ion is None or vals.get("limit"):
                continue
            if err_ion is not None and float(err_ion) >= _ION_ERR_GATE:
                continue
            xh = round(logN_ion - logN_HI - _SOLAR_REF[ion], 2)
            err_xh = round(float(np.hypot(float(err_ion or 0.0), err_HI)), 2)
            met[f"[{ion.split()[0]}/H]"] = {
                "value": xh,
                "err": err_xh,
                "method": "logN(X)-logN(HI)-solar; quadrature(sigma_X, sigma_HI)",
                "note": "MW+host sightline blend at low resolution",
            }
        if met:
            block["metallicity"] = met

    has_deep = has_curated and (curated.get("N_HI") or curated.get("metallicity"))
    has_nhi = "N_HI" in block
    if has_cog and has_deep:
        tier = "cog_plus_metallicity"
    elif has_cog and has_nhi:
        tier = "cog_plus_nhi_auto"
    elif has_cog:
        tier = "cog_automated"
    elif has_curated:
        tier = "curated_only"
    elif has_nhi_auto:
        tier = "nhi_auto_only"
    else:
        tier = "curated_only"

    prov = {
        "z": zof(sn_dir),
        "method": "EW -> curve-of-growth metal columns; automated pipeline (ism.py), adopted value",
        "screen": "foreground MW+host ISM, blended at low-res (host-dominated where noted)",
        "cog_engine": "scripts/ism.py (per-epoch EW/CoG batch)",
        "data_tier": tier,
    }
    if has_cog:
        prov["adopted_epoch"] = {
            "grating": cog_row["grating"],
            "phase": float(cog_row["phase"]),
            "adopted_mode": cog_row.get("adopted") or "yes",
            "n_epochs_adopted": int(cog_row["n_epochs_adopted"]) if cog_row.get("n_epochs_adopted") not in (None, "") else 1,
            "fe_snr": float(cog_row["fe_snr"]) if cog_row.get("fe_snr") else None,
            "n_fe": int(cog_row["n_fe"]) if cog_row.get("n_fe") else None,
        }
    if has_deep:
        prov["metallicity_method"] = "N(HI) from damped Lya joint fit; [X/H] vs Asplund09 solar"
    if has_nhi_auto and not has_deep:
        prov["nhi_auto_epoch"] = {
            "grating": nhi_row["grating"],
            "phase": float(nhi_row["phase"]),
        }

    prod = {
        "sn": sn_dir.upper(),
        "sn_type": tnstype(sn_dir),
        "generated": datetime.date.today().isoformat(),
        "provenance": prov,
        "absorption": block,
    }

    dst = os.path.join(OUT, sn_dir, f"{sn_dir}_absorption.json")
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    with open(dst, "w") as fh:
        json.dump(prod, fh, indent=2)
    return prod, dst


def summary_row(prod):
    ab = prod["absorption"] or {}
    prov = prod["provenance"] or {}
    ep = prov.get("adopted_epoch") or {}
    cols = ab.get("columns") or {}
    fe = cols.get("Fe II") or {}
    nhi = (ab.get("N_HI") or {}).get("logN")
    nhi_err = (ab.get("N_HI") or {}).get("err")
    zh = ((ab.get("metallicity") or {}).get("[Zn/H]") or {}).get("value")
    dep = (ab.get("depletion") or {}).get("value")
    return {
        "sn": prod["sn"],
        "sn_type": prod["sn_type"],
        "z": prov.get("z"),
        "data_tier": prov.get("data_tier"),
        "b_kms": ab.get("b_kms"),
        "b_err": ab.get("b_err"),
        "logN_FeII": fe.get("logN"),
        "logN_FeII_err": fe.get("logN_err") if fe.get("logN_err") is not None else fe.get("err"),
        "n_columns": len(cols),
        "fe_snr": ep.get("fe_snr"),
        "adopted_grating": ep.get("grating"),
        "adopted_phase": ep.get("phase"),
        "logN_HI": nhi,
        "logN_HI_err": nhi_err,
        "Zn_H": zh,
        "Fe_Zn": dep,
    }


def main(names):
    if not names:
        for old_a in glob.glob(os.path.join(OUT, "*", "*_absorption.json")):
            try:
                os.remove(old_a)
            except OSError:
                pass

    cog_summary = load_cog_summary()
    nhi_summary = load_nhi_summary()
    tab = load_absorption_table()
    dir_map = {d.upper(): d for d in os.listdir(OUT) if os.path.isdir(os.path.join(OUT, d))}

    if not names:
        cog_keys = set(cog_summary.keys())
        cur_keys = {dir_map[k] for k in tab if k in dir_map}
        nhi_keys = {dir_map[k] for k in nhi_summary if k in dir_map}
        abs_keys = set()
        for d_upper, d in dir_map.items():
            absdir = os.path.join(OUT, d, "absorption")
            if os.path.isdir(absdir):
                if any(f.endswith(("_cog.csv", "_aod.csv")) for f in os.listdir(absdir)):
                    abs_keys.add(d)
        candidates_dirs = sorted(cog_keys | cur_keys | nhi_keys | abs_keys)
    else:
        candidates_dirs = [dir_map[n.upper()] for n in names if n.upper() in dir_map]

    summ = []
    for sn_dir in candidates_dirs:
        if sn_dir.upper() not in cat:
            continue
        cog_row = cog_summary.get(sn_dir)
        cog_ions = load_cog_ions(sn_dir, cog_row) if cog_row else {}
        cur_rows = tab.get(sn_dir.upper(), [])
        nhi_row = nhi_summary.get(sn_dir.upper())
        absdir = os.path.join(OUT, sn_dir, "absorption")
        has_diag = (os.path.isdir(absdir) and any(f.endswith(("_cog.csv", "_aod.csv")) for f in os.listdir(absdir)))
        prod, dst = build_absorption(sn_dir, cog_row, cog_ions, cur_rows, nhi_row, has_diag_only=has_diag)
        if prod is None:
            continue
        summ.append(summary_row(prod))
        ab = prod["absorption"]
        tier = prod["provenance"]["data_tier"]
        print(f"  {sn_dir:16s} b={ab.get('b_kms')} cols={len(ab.get('columns') or {})} [{tier}]  -> {os.path.relpath(dst, ROOT)}")

    if names:
        all_rows = []
        for jf in sorted(glob.glob(os.path.join(OUT, "*", "*_absorption.json"))):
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
