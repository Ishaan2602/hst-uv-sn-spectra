# HST UV Supernova Spectra

Uniformly re-reduced UV spectra of supernovae observed by the Hubble Space Telescope (STIS and COS). Unofficial data release from a Caltech SURF 2026 project; pipeline and products are updated as the survey expands.

---

## Layout

| Path | Contents |
|------|----------|
| `scripts/` | Reduction pipeline and analysis code (`scripts/schema.json` indexes all modules) |
| `catalog/` | Cleaned 98-SN target catalog and survey-wide emission, ISM, and reddening summary tables |
| `reference/` | Curated lookup tables: host reddening (`host_ebv.csv`), host distances (`sn_distances.csv`), and reference ISM columns (`ism_columns.csv`) |
| `linelists/` | NUV/FUV ISM and CSM atomic line wavelength and oscillator-strength tables |
| `output/` | Canonical reduced spectra and per-SN science data products |

Raw HST FITS exposures (`data/`, `crds_cache/`) and published CMFGEN radiative-transfer model archives (`models/`: Dessart & Hillier 2022; Dessart et al. 2023; Dessart, Jacobson-Galan & Bostroem 2026) are stored locally outside git; raw HST frames are publicly available on MAST and can be fetched with `scripts/download_all.py`.

---

## Spectra Format

Coadded grating and epoch spectrum files (`*_native.txt`, `*_resel.txt`) are 3-column whitespace-delimited ASCII:

```
# obs_wvl  flux  error
1663.0  9.88e-14  2.12e-14
```

Per-exposure STIS extractions (`*_1d.txt`) carry 7 columns (`rest_wvl obs_wvl flux error net dq mask`) preserving `calstis` `NET` and `DQ` bitmasks alongside a provenance header.

- **wavelength**: observer-frame vacuum Angstroms
- **flux / error**: erg s^-1 cm^-2 A^-1, 1-sigma statistical (uncorrected for dust so sightline reddening stays explicit downstream)
- **gap rows**: masked geocoronal airglow cores (`COS G140L`), `NUVC` artifact zones, and physical FUV segment gaps carry explicit `NaN` flux/error rows so downstream plots and line integrators never draw straight bridges across dead zones

Filename suffix `_native` = instrument native pixel sampling (1-exposure STIS/COS spectra retain exact extracted native grids without resampling compression).  
Filename suffix `_resel` = 2-pixel STIS resolution-element binning (or 6-pixel optical LSF resolution-element binning on COS FUV medium-resolution modes: `0.060 A` on `G130M`, `0.073 A` on `G160M`).

---

## Output Tree

```
output/
  {SN}/
    {SN}_products.json                         # index of every product available for this SN (read this first)
    {SN}_manifest.json                         # combined instrument z, per-epoch metadata, and n_epochs
    {SN}_{stis,cos}_manifest.json              # per-instrument extraction manifests and exposure provenance
    {SN}_emission.json                         # Mg II 2796 + Ly-a 1216 fluxes, csm_candidate gate, hybrid v_cds_primary (v_blue_wall / v_blue99), BIC shapes
    {SN}_absorption.json                       # joined NUV CoG + damped Ly-a N(HI) + curated ISM columns and [X/H] metallicities
    {SN}_fuv_aod.json                          # resolved COS FUV apparent-optical-depth ISM columns across visits/gratings
    {SN}_lya_nhi.json                          # two-screen damped Ly-a N(HI) fit
    {SN}_naid_ebv.json                         # resolved R >= 2500 optical Na I D host reddening cross-check
    {SN}_timeseries.png                        # normalized F/F_med multi-panel rest-frame UV time series
    epochs/
      {date}_dayN_native.txt                   # per-epoch cross-grating coadd, native sampling
      {date}_dayN_resel.txt                    # per-epoch cross-grating coadd, resel sampling
    emission/
      {SN}_{grating}_dayN_{mgii,lya}_diag.png  # per-epoch emission-line and profile-fit diagnostics
      {SN}_emission_summary.png                # 3-panel flux light curve + Mg II 2800 + Ly-a 1216 velocity profiles
    absorption/
      {SN}_{grating}_dayN_cog.csv              # per-ion ISM columns (with adopted_eligible + saturation flags)
      {SN}_{grating}_dayN_lines.csv            # deblended NUV equivalent widths
      {SN}_{grating}_dayN_{cog,cont}.png       # curve-of-growth and continuum-fit diagnostics
      {SN}_{grating}_dayN_aod.{csv,png}        # FUV apparent-optical-depth (COS G130M/G160M)
      {SN}_lya_nhi_fit.png                     # damped Ly-a N(HI) fit diagnostic
    reddening/
      {SN}_naid_ew.png                         # resolved R >= 2500 Na I D1/D2 equivalent-width diagnostic
    STIS/  COS/                                # per-detector, per-epoch, per-grating reduction tree (1d, 2d QC, native, resel, epochcoadd)
```

`{SN}_products.json` lists which analysis threads produced a product for the SN and the path to each file; read it first to discover available products.

Survey-wide summary tables live in `catalog/`:
`uv_sn_catalog_clean.csv`, `emission_summary.csv`, `absorption_summary.csv`, `ism_cog_summary.csv`, `lya_nhi_summary.csv`, `fuv_aod_summary.csv`, and `naid_ebv_summary.csv`.

---

## Catalog & Reference Tables

`catalog/uv_sn_catalog_clean.csv` is the master 98-SN target table:

| Column | Description |
|--------|-------------|
| `name` | Canonical catalog target name |
| `ra`, `dec` | J2000 coordinates (degrees) |
| `z` | Host/SN heliocentric redshift |
| `ebv` | Milky Way foreground reddening E(B-V) on the Schlafly & Finkbeiner (2011) scale (`0.86 x SFD98`) |
| `host_ebv`, `host_rv` | Curated host-galaxy internal reddening E(B-V) and total-to-selective `R_V` synced from `reference/host_ebv.csv` |
| `tns_type`, `tns_disc_mjd` | Spectroscopic transient class and discovery MJD |
| `instr`, `gratings`, `n_spec`, `has_uv` | UV instrument/grating coverage summary |

`reference/sn_distances.csv` provides curated Cepheid/TRGB/SN distances (`literature` tier) and redshift-validated Cosmicflows-3 host distances (`cf3` tier, `|dv| <= 1000 km/s`) for 47 nearby (`z < 0.02`) supernovae; more distant targets use Planck18 Hubble-flow distances.

---

## Reproducing the Reduction

Requires WSL/Linux `hstcal` + `calcos` (`surf_uv` conda environment) and a local CRDS cache configured for HST:

```bash
export CRDS_SERVER_URL=https://hst-crds.stsci.edu
export CRDS_PATH=/path/to/crds_cache

python scripts/download_all.py SN2023IXF        # fetch raw post-explosion STIS data for one target
python scripts/run_full_catalog.py              # reduce the full STIS + COS catalog
python scripts/rerun_all.py --skip-reduction    # rebuild all downstream science products
```

Output lands in the directory pointed to by `CANONICAL` in `scripts/paths.py`; all analysis scripts and notebooks import paths from `scripts/paths.py` automatically.

---

## Authors

Ishaan Gurazada, Wynn Jacobson-Galan, Mansi Kasliwal

## License

BSD 3-Clause; see [LICENSE](LICENSE).
