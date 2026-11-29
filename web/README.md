# Data release web page

A small static site that lets anyone search, filter, view, and download the reduced spectra and
science products in this repository, instead of clicking through the raw file tree. No backend: it is
plain HTML, CSS, and JavaScript plus one vendored plotting library, so it runs as-is on GitHub Pages.

## What it does

- Searchable, sortable, filterable table of every catalogued supernova (name, type, redshift, Galactic
  reddening, instruments, gratings, epoch count, and which science products exist).
- Per-SN detail view with an in-browser spectrum viewer (overlay epochs, native or resel sampling,
  linear or log flux, optional error band) built on Plotly.
- Grouped download links: reduced epoch spectra, science JSONs, measurement CSVs, diagnostic figures,
  manifests, and the per-detector FITS reduction tree.

## Files

- [index.html](./index.html) page structure
- [style.css](./style.css) styling
- [app.js](./app.js) table, filters, detail view, and viewer
- [config.js](./config.js) the one place to set data paths and the repo (see below)
- [build_catalog.py](./build_catalog.py) builds the data the page reads
- `data/catalog.json` one record per SN (generated)
- `data/raw/<SN>.json` per-SN FITS listings, loaded on demand (generated)
- `vendor/` the vendored Plotly build

## Rebuilding the data

`data/catalog.json` and `data/raw/` are generated from the catalog table and each SN's
`<SN>_products.json`. Rerun after the reduction or catalog changes:

```
python web/build_catalog.py
```

It reads `OUT` and `CATALOG` from `scripts/paths.py`, so it always follows the current canonical tree.

## Viewing locally

The page fetches JSON and spectra, so it needs to be served over http (not opened as a file). Serve the
repository root so both `web/` and `output/` are reachable:

```
python -m http.server 8000
```

Then open http://127.0.0.1:8000/web/index.html

## Deploying on GitHub Pages

The default assumes Pages serves the whole repository from its root, with this site in `web/`. In the
repository settings, set Pages to deploy from the `main` branch, root folder. The page is then at
`https://<user>.github.io/<repo>/web/`, and it reaches the spectra at `../output/...`.

If you deploy some other way, change `OUT_BASE` in [config.js](./config.js) to wherever the `output/`
tree is reachable from the browser (keep the trailing slash). `REPO` and `BRANCH` there set the
"browse on GitHub" links.

`.nojekyll` tells Pages to skip Jekyll and serve the files as-is. It must sit at the published site
root, so if you serve the whole repository from root, also place an empty `.nojekyll` at the repository
root.

## Authors

Ishaan Gurazada, Wynn Jacobson-Galan, Mansi Kasliwal.
