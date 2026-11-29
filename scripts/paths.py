import os

# single source of truth for where things live. bump CANONICAL to promote a newly-validated reduction;
# every analysis script reads OUT so they all follow automatically. reduction scripts still take
# --outroot (target a fresh candidate tree each iteration) but default to OUT so a bare run can never
# land in a stale dir. old trees get archived under output_backups/ (see backup_output.py), not left around.

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

CANONICAL = "output"                          # <-- the ONE line to bump when promoting a new reduction
OUT = os.path.join(ROOT, CANONICAL)           # current reduced-spectra tree; analysis READS this

# catalog + catalog-level products live outside any versioned tree so they survive tree bumps and can't
# be nuked with a stale output dir.
CATDIR = os.path.join(ROOT, "catalog")
CATALOG = os.path.join(CATDIR, "uv_sn_catalog_clean.csv")
CATALOG_RAW = os.path.join(CATDIR, "uv_sn_catalog.csv")
ISM_SUMMARY        = os.path.join(CATDIR, "ism_cog_summary.csv")
EMISSION_SUMMARY   = os.path.join(CATDIR, "emission_summary.csv")
ABSORPTION_SUMMARY = os.path.join(CATDIR, "absorption_summary.csv")
LYA_NHI_SUMMARY    = os.path.join(CATDIR, "lya_nhi_summary.csv")
XMATCH_CACHE = os.path.join(CATDIR, ".xmatch_cache")
TNS_CACHE = os.path.join(CATDIR, ".tns_cache")

# curated inputs (hand-maintained, read by scripts) already live in dedicated top-level dirs
REFERENCE = os.path.join(ROOT, "reference")
LINELISTS = os.path.join(ROOT, "linelists")
HOST_EBV = os.path.join(REFERENCE, "host_ebv.csv")     # AUTHORITATIVE host reddening (the catalog only mirrors it)

# current work marker: which function (pipeline/analysis) and phase we are on. read by backup_output.py
# and any tooling that names outputs by phase. edit project_phase.json to advance the phase.
PHASE_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "project_phase.json")
BACKUPS = os.path.join(ROOT, "output_backups")


def project_phase():
    # returns (function, phase) e.g. ("analysis", 5). single source for the current work marker.
    import json
    with open(PHASE_FILE) as fh:
        d = json.load(fh)
    return d["function"], int(d["phase"])


def host_ebv_map():
    # read the AUTHORITATIVE curated host reddening straight from reference/host_ebv.csv. products call this
    # instead of trusting the catalog's host_ebv column, which is a derived mirror that goes stale whenever the
    # (network-heavy) catalog_clean.py isn't re-run after an edit here. reading the source removes that failure mode.
    import csv
    out = {}
    if not os.path.exists(HOST_EBV):
        return out
    with open(HOST_EBV) as fh:
        for row in csv.DictReader(ln for ln in fh if not ln.lstrip().startswith("#")):
            try:
                out[row["name"].upper()] = (float(row["host_ebv"]),
                                            float(row["host_ebv_err"]) if row.get("host_ebv_err") else None,
                                            row.get("host_ebv_src") or "")
            except (KeyError, ValueError):
                pass
    return out


def narrow_line_object(sn):
    # shared protect flag: IIn/Ibn/remnant (and SN1987A) have real narrow emission lines a 1d despike would
    # eat, so the unflagged-spike clean is skipped for them. single source used by both the reduction
    # (reduce_stis_batch._protect_sn) and the product build (build_products._narrow_line_object) so the two
    # stages can never disagree on which SNe to protect.
    import csv
    try:
        with open(CATALOG) as fh:
            for row in csv.DictReader(fh):
                if row.get("name", "").upper() == sn.upper():
                    t = (str(row.get("tns_type", "")) + " " + str(row.get("classification", ""))).upper().replace(" ", "")
                    return ("IIN" in t) or ("IBN" in t) or ("REMNANT" in t) or ("1987A" in sn.upper()) or \
                        str(row.get("is_remnant", "")).strip().lower() in ("true", "1")
    except Exception:
        pass
    return False


# Curated explosion MJDs where TNS discovery date lags or precedes explosion by >= 6 days:
# - SN2023IXF: Zimmerman+2024 (60082.79)
# - SN2010JL: Stoll+2011 / Fransson+2014 first-light t0 (55478.0 vs TNS IAU report 55503.0)
# - SN2009IP: Margutti+2014 / Fraser+2013 2012B SN rise (56193.0 vs 2009 LBV eruption 55069.0)
# - SN2014C: Margutti+2017 explosion epoch (56656.0 vs 56662.0)
# - SN-2005IP: Smith+2009 explosion epoch (53669.0 vs 53679.0)
EXPL_MJD = {
    "SN2023IXF": 60082.79,
    "SN2010JL": 55478.0,
    "SN2009IP": 56193.0,
    "SN2014C": 56656.0,
    "SN-2005IP": 53669.0,
}

# Pre-explosion MJD cutoff (days before explosion/discovery): excludes archival host-galaxy visits
# observed years prior to the transient (e.g. NGC 4414 archival STIS visit 19.7 yr before AT 2021J).
PRE_EXPL_DAYS = 20.0

# Pre-reduced early-time 1D spectra directories included by build_products.py without re-extraction.
EARLY_SKIP = {
    "SN2023IXF": os.path.join(ROOT, "data", "earlytime_2023ixf"),
}


def expl_mjd_of(sn, row=None):
    # authoritative explosion/reference MJD for phase computation: EXPL_MJD override -> catalog tns_disc_mjd.
    key = str(sn).upper()
    if key in EXPL_MJD:
        return float(EXPL_MJD[key])
    if row is not None:
        dm = row.get("tns_disc_mjd")
        if dm not in (None, "", "nan", "None"):
            try:
                return float(dm)
            except (TypeError, ValueError):
                pass
    return None


def phase_of_path(path, cat=None):
    # shared phase parser supporting negative/decimal day tags and EXPL_MJD-aware date fallback.
    import re, datetime
    import numpy as np
    m = re.search(r"day(-?[0-9]+(?:\.[0-9]+)?)", path)
    if m:
        return float(m.group(1))
    m_date = re.search(r"(\d{4}-\d{2}-\d{2})", path)
    if m_date and cat:
        sn = os.path.basename(path).split("_")[0].upper()
        emjd = expl_mjd_of(sn, cat.get(sn, {}))
        if emjd is not None:
            obs = datetime.date.fromisoformat(m_date.group(1))
            disc = datetime.date(1858, 11, 17) + datetime.timedelta(days=float(emjd))
            return float((obs - disc).days)
    return np.nan


def host_rv_map():
    # per-SN host extinction R_V, curated from the SN's paper the same way host_ebv is. blank -> 3.1 (MW-like
    # default). only set a non-3.1 value where the literature explicitly argues one for the host screen.
    import csv
    out = {}
    if not os.path.exists(HOST_EBV):
        return out
    with open(HOST_EBV) as fh:
        for row in csv.DictReader(ln for ln in fh if not ln.lstrip().startswith("#")):
            rv = row.get("host_rv")
            if rv not in (None, ""):
                try:
                    out[row["name"].upper()] = float(rv)
                except ValueError:
                    pass
    return out
