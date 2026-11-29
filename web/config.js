// Single place to configure how this page reaches the data files and the source repository.
//
// The reduced output/ tree is about 1.45 GB, above the GitHub Pages 1 GB site limit, so it is not
// deployed with this site (the Pages artifact is the web/ folder only). When the page is served
// from any remote host (GitHub Pages or a custom domain) the data is fetched straight from the
// repository through the raw host, which allows cross-origin requests. When it is served locally
// (for example `python -m http.server` at the repo root, so ../output/ is reachable) the relative
// tree is used instead. To serve the data from somewhere else, set OUT_BASE directly to an absolute
// or relative URL and keep the trailing slash.
(() => {
  const REPO = 'Ishaan2602/hst-uv-sn-spectra';
  const BRANCH = 'main';
  const host = location.hostname;
  const isLocal = host === 'localhost' || host === '127.0.0.1' || host === '0.0.0.0' || host === '';
  window.SITE_CONFIG = {
    OUT_BASE: isLocal ? '../output/' : `https://raw.githubusercontent.com/${REPO}/${BRANCH}/output/`,
    REPO,
    BRANCH,
  };
})();
