#!/usr/bin/env python3
# Builds web/data/catalog.json: one compact record per catalog SN, joining the master target table
# (catalog/uv_sn_catalog_clean.csv) with each reduced SN's product index (output/<SN>/<SN>_products.json)
# and the survey emission summary. The static site loads this one file to drive the searchable table and
# filters, then fetches each SN's own products.json on demand for the full download list and viewer.
import os, sys, csv, json, glob, re, datetime

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "scripts"))
from paths import OUT, CATALOG, EMISSION_SUMMARY  # noqa: E402


def read_csv_by_name(path, key="name"):
    rows = {}
    if not os.path.exists(path):
        return rows
    with open(path, newline="") as fh:
        for row in csv.DictReader(ln for ln in fh if not ln.lstrip().startswith("#")):
            k = (row.get(key) or "").strip().upper()
            if k:
                rows[k] = row
    return rows


def split_list(val):
    return [x for x in (val or "").replace(",", ";").split(";") if x.strip()]


def fnum(val):
    try:
        f = float(val)
        return f if f == f else None  # drop NaN
    except (TypeError, ValueError):
        return None


def clean_type(tns_type, classification):
    # prefer the clean TNS class ("SN Ia"); otherwise recover a tidy subtype from the messy
    # catalog classification string (e.g. "EXT-STAR;SUPERNOVA TYPE IA" -> "SN Ia") instead of
    # shipping the raw survey string to the table.
    t = (tns_type or "").strip()
    if t:
        return t
    c = (classification or "").upper()
    m = re.search(r"TYPE\s+([IV]+[ABCN/-]*[A-Z]*)", c)
    if m:
        sub = m.group(1)
        i = 0
        while i < len(sub) and sub[i] in "IV":
            i += 1
        return "SN " + sub[:i] + sub[i:].lower()
    if "SUPERNOVA" in c:
        return "SN"
    return ""


def main():
    cat = read_csv_by_name(CATALOG)
    emis = read_csv_by_name(EMISSION_SUMMARY, key="sn")
    out_dirs = {d.upper(): d for d in os.listdir(OUT)
                if os.path.isdir(os.path.join(OUT, d)) and d.lower() != "logs"}

    raw_dir = os.path.join(HERE, "data", "raw")
    os.makedirs(raw_dir, exist_ok=True)
    n_raw = 0

    sne = []
    for key in sorted(set(cat) | set(out_dirs)):
        row = cat.get(key, {})
        dname = out_dirs.get(key)
        rec = {
            "name": dname or row.get("name") or key,
            "display": (row.get("tns_name") or row.get("canonical") or dname or key).strip(),
            "type": clean_type(row.get("tns_type"), row.get("classification")),
            "ra": fnum(row.get("ra")),
            "dec": fnum(row.get("dec")),
            "z": fnum(row.get("z")),
            "ebv_mw": fnum(row.get("ebv")),
            "host_ebv": fnum(row.get("host_ebv")),
            "host_rv": fnum(row.get("host_rv")),
            "instruments": split_list(row.get("instr")),
            "gratings": split_list(row.get("gratings")),
            "n_spec": fnum(row.get("n_spec")),
            "has_uv": str(row.get("has_uv", "")).strip().lower() == "true",
            "disc_date": (row.get("tns_disc_date") or "").split(" ")[0],
            "host": (row.get("host") or "").strip(),
            "threads": [], "n_epochs": 0, "has_data": False, "csm_detected": False,
            "has_raw": False,
        }
        # keep the host-galaxy / archive designation searchable when the SN name is the headline
        canon = (row.get("canonical") or "").strip()
        if canon and canon != rec["display"]:
            rec["alias"] = canon

        if dname:
            pj = os.path.join(OUT, dname, f"{dname}_products.json")
            if os.path.exists(pj):
                with open(pj) as fh:
                    prod = json.load(fh)
                rec["threads"] = prod.get("available_threads", [])
                rec["n_epochs"] = len(prod.get("products", {})
                                      .get("reduced_spectra", {}).get("epoch_native", []))
                rec["has_data"] = bool(rec["n_epochs"]) or bool(rec["threads"])

            raw = {}
            for det in ("STIS", "COS"):
                fits = sorted(glob.glob(os.path.join(OUT, dname, det, "**", "*.fits"), recursive=True))
                if fits:
                    raw[det.lower()] = [[os.path.relpath(p, OUT).replace("\\", "/"),
                                         os.path.getsize(p)] for p in fits]
            if raw:
                rec["has_raw"] = True
                n_raw += 1
                with open(os.path.join(raw_dir, f"{dname}.json"), "w") as fh:
                    json.dump(raw, fh, separators=(",", ":"))

        em = emis.get(key)
        if em:
            nmg = fnum(em.get("n_mg2_csm")) or 0
            nly = fnum(em.get("n_lya_csm")) or 0
            rec["csm_detected"] = (nmg + nly) > 0
            rec["mg2_peak_e15"] = fnum(em.get("mg2_peak_e15"))

        sne.append(rec)
    payload = {
        "generated": datetime.date.today().isoformat(),
        "n_sn": len(sne),
        "n_with_data": sum(1 for s in sne if s["has_data"]),
        "sne": sne,
    }
    data_dir = os.path.join(HERE, "data")
    os.makedirs(data_dir, exist_ok=True)
    with open(os.path.join(data_dir, "catalog.json"), "w") as fh:
        json.dump(payload, fh, separators=(",", ":"))

    # report join gaps so the catalog and the reduced tree can be kept in sync
    only_cat = sorted(set(cat) - set(out_dirs))
    only_out = sorted(set(out_dirs) - set(cat))
    print(f"wrote data/catalog.json: {len(sne)} SNe, {payload['n_with_data']} with data; "
          f"{n_raw} raw FITS indexes")
    if only_cat:
        print(f"  cataloged but no output dir ({len(only_cat)}): {', '.join(only_cat)}")
    if only_out:
        print(f"  output dir but not in catalog ({len(only_out)}): {', '.join(only_out)}")


if __name__ == "__main__":
    main()
