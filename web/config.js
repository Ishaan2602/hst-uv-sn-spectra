// Single place to configure how this page reaches the data files and the source repository.
// Default assumes GitHub Pages serves the whole repository from its root, with this site living in
// /web/, so the reduced tree sits one level up at ../output/. If you deploy differently (for example
// serving only /web/), point OUT_BASE at wherever the reduced output/ tree is reachable from the
// browser (absolute or relative URL, keep the trailing slash).
//
// Note on size: the output/ tree is large (hundreds of MB to ~1.5 GB), which can exceed the GitHub
// Pages recommended site size. To keep the page on Pages while serving the data straight from the
// repository instead, set OUT_BASE to the raw host, for example:
//   OUT_BASE: 'https://raw.githubusercontent.com/Ishaan2602/hst-uv-sn-spectra/main/output/'
// (raw.githubusercontent.com allows cross-origin fetches, so the viewer and downloads still work.)
window.SITE_CONFIG = {
  OUT_BASE: '../output/',
  REPO: 'Ishaan2602/hst-uv-sn-spectra',
  BRANCH: 'main',
};
