'use strict';

// Single-source walk (SN 2023ixf): TOC scroll-spy, repo link, and the interactive demos for each
// stage. Every demo uses synthetic data to isolate one effect; the surrounding prose carries the
// real SN 2023ixf results. Widgets: exposure-time coadd, two-screen Lyman-alpha, near-UV curve of
// growth, blue-wall velocity, per-pixel noise, Savitzky-Golay smoothing, and the CMFGEN modelling.

const WCFG = window.SITE_CONFIG || { REPO: '', BRANCH: 'main' };

// ---- small math helpers (standard PRNG + draws) -----------------------------
function mulberry32(a) {
  return function () {
    a |= 0; a = a + 0x6D2B79F5 | 0;
    let t = Math.imul(a ^ a >>> 15, 1 | a);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
    return ((t ^ t >>> 14) >>> 0) / 4294967296;
  };
}
function randn(rng) {
  let u = 0, v = 0;
  while (u === 0) u = rng();
  while (v === 0) v = rng();
  return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v);
}
function samplePoisson(lambda, rng) {
  if (lambda <= 0) return 0;
  const L = Math.exp(-lambda);
  let k = 0, p = 1;
  do { k++; p *= rng(); } while (p > L);
  return k - 1;
}

async function ensurePlotly() {
  for (let i = 0; i < 120 && typeof window.Plotly === 'undefined'; i++) await new Promise(r => setTimeout(r, 50));
  return typeof window.Plotly !== 'undefined';
}

// ---- shared paper-style plot config -----------------------------------------
const WT_AX = { ticks: 'inside', mirror: 'ticks', showline: true, linewidth: 1.1, linecolor: '#555', ticklen: 5, tickfont: { size: 11 }, zeroline: false };
function wtLayout(extra) {
  return Object.assign({
    font: { family: 'Georgia, "Times New Roman", serif', size: 12, color: '#1a1a1a' },
    margin: { l: 60, r: 14, t: 30, b: 40 }, paper_bgcolor: '#fff', plot_bgcolor: '#fff',
    showlegend: true, legend: { orientation: 'h', x: 0, y: 1.16, font: { size: 10 }, bgcolor: 'rgba(255,255,255,0)' },
    hovermode: 'closest',
  }, extra || {});
}
const WT_CFG = { responsive: true, displaylogo: false, displayModeBar: false };

// ---- Module 2: exposure-time vs inverse-variance coadd ----------------------
async function updateReduction() {
  if (!(await ensurePlotly())) return;
  const lamPhot = parseFloat(document.getElementById('sl-red-counts').value);
  const nExp = parseInt(document.getElementById('sl-red-nexp').value, 10);
  const injectFail = document.getElementById('chk-red-fail').checked;
  document.getElementById('val-red-counts').textContent = lamPhot.toFixed(1);
  document.getElementById('val-red-nexp').textContent = nExp;

  const xPix = Array.from({ length: 140 }, (_, i) => 2740 + i * (120 / 139));
  const trueCurve = xPix.map(w => 1 + 0.85 * Math.exp(-0.5 * Math.pow((w - 2800) / 14, 2)));

  // single realization across the band for the top plot
  const rng = mulberry32(12345 + nExp * 7 + Math.round(lamPhot * 10));
  const etComb = [], ivarComb = [];
  for (let i = 0; i < xPix.length; i++) {
    let numEt = 0, denEt = 0, numIv = 0, denIv = 0;
    const totalVisits = injectFail ? nExp + 1 : nExp;
    for (let k = 0; k < totalVisits; k++) {
      const isFailed = injectFail && (k === totalVisits - 1);
      const T = isFailed ? 1.2 : 1000.0;
      const expected = isFailed ? 0.02 : lamPhot * trueCurve[i];
      const cts = samplePoisson(expected, rng);
      const flux = cts / (lamPhot * (T / 1000.0));
      const err = Math.max(Math.sqrt(Math.max(cts, 0.7)), 0.85) / (lamPhot * (T / 1000.0));
      if (T >= 5.0) { numEt += flux * T; denEt += T; }     // 5 s gate drops the aborted visit
      const w = 1.0 / (err * err); numIv += flux * w; denIv += w;
    }
    etComb.push(numEt / denEt);
    ivarComb.push(numIv / denIv);
  }

  // stable bias from a 1500-draw ensemble on a continuum pixel (true rate 1.0)
  const rngB = mulberry32(777);
  const nDraw = 1500;
  let sumEt = 0, sumIv = 0;
  for (let d = 0; d < nDraw; d++) {
    let nE = 0, dE = 0, nI = 0, dI = 0;
    const totV = injectFail ? nExp + 1 : nExp;
    for (let k = 0; k < totV; k++) {
      const isFailed = injectFail && (k === totV - 1);
      const T = isFailed ? 1.2 : 1000.0;
      const expected = isFailed ? 0.02 : lamPhot;
      const cts = samplePoisson(expected, rngB);
      const flux = cts / (lamPhot * (T / 1000.0));
      const err = Math.max(Math.sqrt(Math.max(cts, 0.7)), 0.85) / (lamPhot * (T / 1000.0));
      if (T >= 5.0) { nE += flux * T; dE += T; }
      const w = 1.0 / (err * err); nI += flux * w; dI += w;
    }
    sumEt += nE / dE; sumIv += nI / dI;
  }
  const meanEt = sumEt / nDraw, meanIv = sumIv / nDraw;
  document.getElementById('stat-red-et').textContent = meanEt.toFixed(3);
  document.getElementById('stat-red-etbias').textContent = `bias ${((meanEt - 1) * 100).toFixed(1)}%`;
  document.getElementById('stat-red-ivar').textContent = meanIv.toFixed(3);
  document.getElementById('stat-red-ivarbias').textContent = `bias ${((meanIv - 1) * 100).toFixed(1)}%`;

  window.Plotly.react('plot-red-poisson', [
    { x: xPix, y: trueCurve, mode: 'lines', name: 'true flux', line: { color: '#888', width: 1.5, dash: 'dot' } },
    { x: xPix, y: etComb, mode: 'lines', name: 'exptime_combine', line: { color: '#009E73', width: 1.8, shape: 'hv' } },
    { x: xPix, y: ivarComb, mode: 'lines', name: '1/err\u00b2 combine', line: { color: '#D55E00', width: 1.6, shape: 'hv' } },
  ], wtLayout({
    xaxis: Object.assign({ title: { text: 'Observed wavelength (\u00c5)' } }, WT_AX),
    yaxis: Object.assign({ title: { text: 'Normalized flux' } }, WT_AX),
  }), WT_CFG);

  // COS G130M: 6 native bins = 1 resolution element
  const rngCos = mulberry32(2010);
  const wNat = Array.from({ length: 300 }, (_, i) => 1332.5 + i * 0.010);
  const fTrue = wNat.map(w => 1 - 0.86 * Math.exp(-0.5 * Math.pow((w - 1334.53) / 0.085, 2)) - 0.72 * Math.exp(-0.5 * Math.pow((w - 1336.10) / 0.095, 2)));
  const fNat = fTrue.map(y => y + 0.24 * randn(rngCos));
  const wRes = [], fRes = [];
  for (let i = 0; i < wNat.length; i += 6) {
    wRes.push(wNat.slice(i, i + 6).reduce((a, b) => a + b, 0) / 6);
    fRes.push(fNat.slice(i, i + 6).reduce((a, b) => a + b, 0) / 6);
  }
  window.Plotly.react('plot-red-cos', [
    { x: wNat, y: fNat, mode: 'lines', name: 'native (0.010 \u00c5/px)', line: { color: 'rgba(120,120,120,0.5)', width: 0.9, shape: 'hv' } },
    { x: wRes, y: fRes, mode: 'lines', name: 'resel (6 px, \u221a6 S/N)', line: { color: '#0072B2', width: 2.0, shape: 'hv' } },
    { x: wNat, y: fTrue, mode: 'lines', name: 'true ISM doublet', line: { color: '#E69F00', width: 1.3, dash: 'dot' } },
  ], wtLayout({
    xaxis: Object.assign({ title: { text: 'Observed wavelength (\u00c5)' } }, WT_AX),
    yaxis: Object.assign({ title: { text: 'Normalized flux' } }, WT_AX),
  }), WT_CFG);
}

// ---- Module 3a: two-screen damped Lyman-alpha -------------------------------
async function updateLya() {
  if (!(await ensurePlotly())) return;
  const logNhi = parseFloat(document.getElementById('sl-lya-nhi').value);
  const czHost = parseFloat(document.getElementById('sl-lya-z').value);
  const pcygDepth = parseFloat(document.getElementById('sl-lya-pcyg').value);
  document.getElementById('val-lya-nhi').textContent = logNhi.toFixed(1);
  document.getElementById('val-lya-z').textContent = czHost.toFixed(0);
  document.getElementById('val-lya-pcyg').textContent = pcygDepth.toFixed(1);

  const rng = mulberry32(1993);
  const v = [];
  for (let x = -11000; x <= 11000; x += 90) v.push(x);
  const fInt = v.map(x => 1.6 * Math.exp(-0.5 * Math.pow(x / 3100, 2)) - pcygDepth * Math.exp(-0.5 * Math.pow((x + 4200) / 1100, 2)));

  const w0 = 1215.67, nMw = Math.pow(10, 20.3), nHost = Math.pow(10, logNhi);
  const trans = v.map(x => {
    const dwHost = (x / 299792.458) * w0;
    const dwMw = ((x + czHost) / 299792.458) * w0;
    const tauH = 4.26e-20 * nHost / Math.max(1e-4, dwHost * dwHost);
    const tauM = 4.26e-20 * nMw / Math.max(1e-4, dwMw * dwMw);
    return Math.exp(-(tauH + tauM));
  });
  const fObs = fInt.map((y, i) => y * trans[i] + 0.045 * randn(rng));
  const fNaive = fObs.map((y, i) => Math.min(4.5, Math.max(-1.0, y / Math.max(trans[i], 1e-4))));

  const goodIdx = [];
  trans.forEach((t, i) => { if (t >= 0.25) goodIdx.push(i); });
  const fBridge = v.map((_, i) => {
    if (trans[i] >= 0.25) return Math.max(fObs[i], fObs[i] / trans[i]);
    let left = goodIdx[0], right = goodIdx[goodIdx.length - 1];
    for (const gi of goodIdx) { if (gi < i) left = gi; if (gi > i) { right = gi; break; } }
    const frac = right > left ? (i - left) / (right - left) : 0.5;
    const fL = fObs[left] / trans[left], fR = fObs[right] / trans[right];
    return Math.max(fObs[i], fL + frac * (fR - fL));
  });

  const sumInt = fInt.reduce((a, b) => a + Math.max(0, b), 0);
  const sumObs = fObs.reduce((a, b) => a + b, 0);
  const sumCorr = fBridge.reduce((a, b) => a + b, 0);
  const minBlue = Math.min(...fObs.filter((_, i) => v[i] < -1500 && v[i] > -8000));
  const isPcyg = minBlue < -3.0 * 0.045;
  const isCsm = !isPcyg && sumObs > 3.0;
  document.getElementById('stat-lya-obs').textContent = (sumObs / sumInt).toFixed(2);
  document.getElementById('stat-lya-corr').textContent = (Math.max(sumObs, sumCorr) / sumInt).toFixed(2);
  document.getElementById('stat-lya-gate').textContent = isCsm ? 'True' : 'False';
  document.getElementById('stat-lya-gatecard').className = 'wt-stat ' + (isCsm ? 'good' : 'bad');
  document.getElementById('stat-lya-pcygflag').textContent = 'pcygni: ' + isPcyg;

  const vK = v.map(x => x / 1000);
  window.Plotly.react('plot-lya', [
    { x: vK, y: fInt, mode: 'lines', name: 'intrinsic', line: { color: '#888', width: 1.6, dash: 'dot' } },
    { x: vK, y: fNaive, mode: 'lines', name: 'naive F/T', line: { color: 'rgba(213,94,0,0.5)', width: 1.1 } },
    { x: vK, y: fObs, mode: 'lines', name: 'observed', line: { color: '#0072B2', width: 1.8 } },
    { x: vK, y: fBridge, mode: 'lines', name: 'F_ismcorr bridge', line: { color: '#009E73', width: 2.2 } },
    { x: vK, y: trans, mode: 'lines', name: 'transmission', line: { color: '#E69F00', width: 1.3, dash: 'dash' } },
  ], wtLayout({
    xaxis: Object.assign({ title: { text: 'Host-frame velocity (10\u00b3 km/s)' }, range: [-10.5, 10.5] }, WT_AX),
    yaxis: Object.assign({ title: { text: 'Flux / transmission' }, range: [-0.9, 2.5] }, WT_AX),
  }), WT_CFG);
}

// ---- Module 3b: near-UV curve of growth -------------------------------------
function cogWoverL(tau0, bKms) {
  const beta = bKms / 299792.458;
  if (tau0 < 1.2) return Math.sqrt(Math.PI) * beta * tau0 / Math.sqrt(1 + tau0 / (2 * Math.sqrt(2)));
  return 2 * beta * Math.sqrt(Math.log(tau0 / Math.log(2)) + 0.25);
}
async function updateCoG() {
  if (!(await ensurePlotly())) return;
  const logN = parseFloat(document.getElementById('sl-mod-logn').value);
  const bKms = parseFloat(document.getElementById('sl-mod-b').value);
  document.getElementById('val-mod-logn').textContent = logN.toFixed(1);
  document.getElementById('val-mod-b').textContent = bKms.toFixed(0);
  const N = Math.pow(10, logN);
  const calcTau = (wA, fOsc, colN) => (1.497e-2 * colN * fOsc * (wA * 1e-8)) / (bKms * 1e5);
  const feLines = [
    { name: 'Fe II 2249', w: 2249.88, f: 0.001821 },
    { name: 'Fe II 2260', w: 2260.78, f: 0.00244 },
    { name: 'Fe II 2374', w: 2374.46, f: 0.0313 },
    { name: 'Fe II 2586', w: 2586.65, f: 0.0691 },
    { name: 'Fe II 2344', w: 2344.21, f: 0.114 },
    { name: 'Fe II 2600', w: 2600.17, f: 0.239 },
    { name: 'Fe II 2382', w: 2382.77, f: 0.320 },
  ];
  const mgTau = calcTau(2796.35, 0.615, N), feWeakTau = calcTau(2249.88, 0.001821, N);
  document.getElementById('stat-mod-taufe').textContent = feWeakTau.toFixed(1);
  document.getElementById('stat-mod-festate').textContent = feWeakTau <= 5 ? 'unsaturated: pins log N' : 'entering flat branch';
  document.getElementById('stat-cog-fecard').className = 'wt-stat ' + (feWeakTau <= 5 ? 'good' : 'bad');
  document.getElementById('stat-mod-taumg').textContent = mgTau.toFixed(1);
  document.getElementById('stat-mod-mgstate').textContent = mgTau > 5 ? '\u03c4\u2080 > 5: lower limit' : 'unsaturated';
  document.getElementById('stat-cog-mgcard').className = 'wt-stat ' + (mgTau > 5 ? 'bad' : 'good');

  const logTauGrid = Array.from({ length: 100 }, (_, i) => -1.5 + i * 0.055);
  const cogY = logTauGrid.map(lt => Math.log10(cogWoverL(Math.pow(10, lt), bKms)));
  const feX = feLines.map(l => Math.log10(calcTau(l.w, l.f, N)));
  const feY = feX.map(lt => Math.log10(cogWoverL(Math.pow(10, lt), bKms)));
  const mgX = [Math.log10(mgTau), Math.log10(calcTau(2803.53, 0.306, N))];
  const mgY = mgX.map(lt => Math.log10(cogWoverL(Math.pow(10, lt), bKms)));
  window.Plotly.react('plot-cog', [
    { x: logTauGrid, y: cogY, mode: 'lines', name: 'curve of growth', line: { color: '#888', width: 1.8 } },
    { x: feX, y: feY, text: feLines.map(l => l.name), mode: 'markers', name: 'Fe II (7 lines)', marker: { size: 9, color: '#009E73', line: { color: '#333', width: 0.8 } } },
    { x: mgX, y: mgY, text: ['Mg II 2796', 'Mg II 2803'], mode: 'markers', name: 'Mg II doublet', marker: { size: 11, symbol: 'diamond', color: '#D55E00', line: { color: '#333', width: 0.8 } } },
  ], wtLayout({
    xaxis: Object.assign({ title: { text: 'log\u2081\u2080 optical depth \u03c4\u2080' } }, WT_AX),
    yaxis: Object.assign({ title: { text: 'log\u2081\u2080 ( W / \u03bb )' } }, WT_AX),
    shapes: [{ type: 'line', x0: Math.log10(5), x1: Math.log10(5), yref: 'paper', y0: 0, y1: 1, line: { color: '#E69F00', width: 1.3, dash: 'dot' } }],
  }), WT_CFG);
}

// ---- Module 4 shared helpers ------------------------------------------------
function median(arr) {
  const s = arr.filter(Number.isFinite).slice().sort((a, b) => a - b);
  if (!s.length) return NaN;
  const m = Math.floor(s.length / 2);
  return s.length % 2 ? s[m] : 0.5 * (s[m - 1] + s[m]);
}
function percentile(arr, p) {
  const s = arr.filter(Number.isFinite).slice().sort((a, b) => a - b);
  if (!s.length) return NaN;
  const idx = (p / 100) * (s.length - 1);
  const lo = Math.floor(idx), hi = Math.ceil(idx);
  return lo === hi ? s[lo] : s[lo] + (idx - lo) * (s[hi] - s[lo]);
}
function derSnrSigma(f) {
  if (f.length < 7) return NaN;
  const diffs = [];
  for (let i = 2; i < f.length - 2; i++) diffs.push(Math.abs(2.0 * f[i] - f[i - 2] - f[i + 2]));
  return (1.4826 / Math.sqrt(6.0)) * median(diffs);
}
function savgol(y, W, deg) {
  const n = y.length, half = Math.floor(W / 2);
  if (W < 3 || deg >= W) return { smoothed: y.slice(), weights: [1], invMatrix: [[1]] };
  const p = deg + 1;
  const aug = Array.from({ length: p }, (_, i) => {
    const row = Array(p).fill(0);
    return [...row, ...Array.from({ length: p }, (_, j) => (i === j ? 1 : 0))];
  });
  for (let k = -half; k <= half; k++) for (let r = 0; r < p; r++) for (let c = 0; c < p; c++) aug[r][c] += Math.pow(k, r + c);
  for (let i = 0; i < p; i++) {
    let piv = i;
    for (let r = i + 1; r < p; r++) if (Math.abs(aug[r][i]) > Math.abs(aug[piv][i])) piv = r;
    [aug[i], aug[piv]] = [aug[piv], aug[i]];
    const div = aug[i][i];
    for (let j = 0; j < 2 * p; j++) aug[i][j] /= div;
    for (let r = 0; r < p; r++) if (r !== i) { const fac = aug[r][i]; for (let j = 0; j < 2 * p; j++) aug[r][j] -= fac * aug[i][j]; }
  }
  const invRow0 = aug[0].slice(p), weights = [];
  for (let k = -half; k <= half; k++) { let w = 0; for (let r = 0; r < p; r++) w += invRow0[r] * Math.pow(k, r); weights.push(w); }
  const out = new Array(n);
  for (let i = 0; i < n; i++) { let acc = 0; for (let k = -half; k <= half; k++) acc += weights[k + half] * y[Math.min(n - 1, Math.max(0, i + k))]; out[i] = acc; }
  return { smoothed: out, weights, invMatrix: aug.map(r => r.slice(p)) };
}

// ---- Module 4a: DER_SNR noise ruler -----------------------------------------
let derTimer = null;
async function updateDerSnr() {
  if (!(await ensurePlotly())) return;
  const sigTrue = parseFloat(document.getElementById('sl-der-noise').value);
  const curv = parseFloat(document.getElementById('sl-der-curv').value);
  const nSpikes = parseInt(document.getElementById('sl-der-spikes').value, 10);
  const idx = parseInt(document.getElementById('sl-der-idx').value, 10);
  document.getElementById('val-der-noise').textContent = sigTrue.toFixed(2);
  document.getElementById('val-der-curv').textContent = curv.toFixed(2);
  document.getElementById('val-der-spikes').textContent = String(nSpikes);
  document.getElementById('val-der-idx').textContent = 'px ' + idx;

  const rng = mulberry32(1999), N = 180;
  const v = Array.from({ length: N }, (_, i) => -16000 + (32000 * i) / (N - 1));
  const trueCont = v.map(x => 1.2 + 0.00003 * x + curv * (0.55 * Math.sin(x / 3100) + 0.38 * Math.cos(x / 2100)));
  const trueLine = v.map(x => 2.6 * Math.exp(-0.5 * Math.pow((x + 600) / 2600, 2)));
  const yObs = v.map((_, i) => trueCont[i] + trueLine[i] + sigTrue * randn(rng));
  const spikePos = [18, 45, 79, 92, 114, 133, 148, 162, 29, 61, 105, 170];
  for (let s = 0; s < nSpikes; s++) { const sp = spikePos[s]; yObs[sp] += (s % 2 === 0 ? 1 : -1) * (2.6 + 0.5 * (s % 3)); }

  let sx = 0, sy = 0, sxx = 0, sxy = 0, cnt = 0;
  v.forEach((x, i) => { if ((x >= -16000 && x <= -10000) || (x >= 6000 && x <= 16000)) { sx += x; sy += yObs[i]; sxx += x * x; sxy += x * yObs[i]; cnt++; } });
  const slope = (cnt * sxy - sx * sy) / (cnt * sxx - sx * sx), inter = (sy - slope * sx) / cnt;
  const fc = v.map((x, i) => yObs[i] - (inter + slope * x));
  const cfVals = fc.filter((_, i) => (v[i] >= -16000 && v[i] <= -10000) || (v[i] >= 6000 && v[i] <= 16000));
  const meanCf = cfVals.reduce((a, b) => a + b, 0) / cfVals.length;
  const sigOld = Math.sqrt(cfVals.reduce((a, b) => a + Math.pow(b - meanCf, 2), 0) / cfVals.length);
  const sigDer = derSnrSigma(fc);

  document.getElementById('stat-der-true').textContent = sigTrue.toFixed(3);
  document.getElementById('stat-der-est').textContent = sigDer.toFixed(3);
  document.getElementById('stat-der-bias').textContent = (((sigDer - sigTrue) / sigTrue) * 100).toFixed(1) + '% vs true';
  document.getElementById('stat-der-old').textContent = sigOld.toFixed(3);
  document.getElementById('stat-der-infl').textContent = (sigOld / sigTrue).toFixed(2) + 'x vs true';

  const vK = v.map(x => x / 1000), lineX = [], lineY = [];
  v.forEach((x, i) => { if (x >= -10000 && x <= 6000) { lineX.push(x / 1000); lineY.push(fc[i]); } });
  window.Plotly.react('plot-dersnr-main', [
    { x: lineX, y: lineY, fill: 'tozeroy', fillcolor: 'rgba(0,114,178,0.13)', line: { width: 0 }, name: 'line window', hoverinfo: 'skip', showlegend: false },
    { x: vK, y: fc, mode: 'lines', name: 'F - F_cont', line: { color: '#333', width: 1.3, shape: 'hv' } },
    { x: [-16, 16], y: [sigDer, sigDer], mode: 'lines', name: '1 \u03c3 DER_SNR', line: { color: '#009E73', width: 1.8, dash: 'dot' } },
    { x: [-16, 16], y: [3 * sigOld, 3 * sigOld], mode: 'lines', name: '3 \u03c3 continuum-scatter', line: { color: '#D55E00', width: 1.7, dash: 'dash' } },
    { x: [vK[idx - 2], vK[idx], vK[idx + 2]], y: [fc[idx - 2], fc[idx], fc[idx + 2]], mode: 'markers+lines', name: '3-pt stencil', line: { color: '#E69F00', width: 2 }, marker: { size: 9, color: '#E69F00', line: { color: '#333', width: 1 } } },
  ], wtLayout({
    margin: { l: 58, r: 16, t: 54, b: 42 }, legend: { orientation: 'h', x: 0, y: 1.17, font: { size: 9 } },
    xaxis: Object.assign({ title: { text: 'Velocity (10\u00b3 km/s)' }, range: [-16, 16] }, WT_AX),
    yaxis: Object.assign({ title: { text: 'F - F_cont (arb.)' } }, WT_AX),
    shapes: [
      { type: 'rect', x0: -16, x1: -10, y0: 0, y1: 1, yref: 'paper', fillcolor: 'rgba(120,120,120,0.07)', line: { width: 0 } },
      { type: 'rect', x0: 6, x1: 16, y0: 0, y1: 1, yref: 'paper', fillcolor: 'rgba(120,120,120,0.07)', line: { width: 0 } },
    ],
  }), WT_CFG);

  const dX = [], dY = [];
  for (let i = 2; i < N - 2; i++) { dX.push(vK[i]); dY.push(Math.abs(2 * fc[i] - fc[i - 2] - fc[i + 2]) / Math.sqrt(6)); }
  window.Plotly.react('plot-dersnr-stencil', [
    { x: dX, y: dY, mode: 'lines', name: '|2f_i - f_{i-2} - f_{i+2}| / \u221a6', line: { color: '#888', width: 1.2 } },
    { x: [-16, 16], y: [sigDer, sigDer], mode: 'lines', name: '1.4826 x median', line: { color: '#009E73', width: 2 } },
    { x: [vK[idx]], y: [Math.abs(2 * fc[idx] - fc[idx - 2] - fc[idx + 2]) / Math.sqrt(6)], mode: 'markers', name: 'selected px', marker: { size: 9, color: '#E69F00', line: { color: '#333', width: 1 } } },
  ], wtLayout({
    margin: { l: 58, r: 16, t: 30, b: 40 },
    xaxis: Object.assign({ title: { text: 'Velocity (10\u00b3 km/s)' }, range: [-16, 16] }, WT_AX),
    yaxis: Object.assign({ title: { text: 'scaled |\u0394\u00b2 f|' }, range: [0, Math.max(1.2, sigTrue * 5.5)] }, WT_AX),
  }), WT_CFG);
}

// ---- Module 4b: Savitzky-Golay smoothing ------------------------------------
let sgDv = 166;
async function updateSavGol() {
  if (!(await ensurePlotly())) return;
  const winKms = parseFloat(document.getElementById('sl-sg-vkms').value);
  const deg = parseInt(document.getElementById('sl-sg-deg').value, 10);
  const vCenter = parseFloat(document.getElementById('sl-sg-center').value);
  document.getElementById('val-sg-vkms').textContent = winKms.toFixed(0) + ' km/s';
  document.getElementById('val-sg-deg').textContent = deg === 0 ? 'deg = 0 (boxcar)' : 'deg = ' + deg;
  document.getElementById('val-sg-center').textContent = vCenter.toFixed(0) + ' km/s';

  let W = Math.max(5, Math.round(winKms / sgDv) | 1);
  if (W <= deg) W = (deg + 3) | 1;
  const vMin = -14000, vMax = 10000;
  const nPx = Math.min(9800, Math.max(90, Math.round((vMax - vMin) / sgDv)));
  const v = Array.from({ length: nPx }, (_, i) => vMin + (i * (vMax - vMin)) / (nPx - 1));
  const rng = mulberry32(2024);
  const clean = v.map(x => 2.2 / (1 + Math.exp((-x - 7200) / 380)) / (1 + Math.exp((x - 5800) / 550)) + 0.95 * Math.exp(-0.5 * Math.pow((x + 400) / 700, 2)));
  const sigPx = 0.26 * Math.sqrt(166.0 / sgDv);
  const noisy = clean.map(y => y + sigPx * randn(rng));
  const sgRes = savgol(noisy, W, deg), boxRes = savgol(noisy, W, 0);
  const sgClean = savgol(clean, W, deg).smoothed, boxClean = savgol(clean, W, 0).smoothed;
  const nFac = Math.sqrt(sgRes.weights.reduce((s, w) => s + w * w, 0));
  const maxTrue = Math.max(...clean), maxSg = Math.max(...sgClean), maxBox = Math.max(...boxClean);
  document.getElementById('stat-sg-wpx').textContent = W + ' px';
  document.getElementById('stat-sg-actualv').textContent = 'actual: ' + (W * sgDv).toFixed(0) + ' km/s';
  document.getElementById('stat-sg-5pxv').textContent = (5 * sgDv).toFixed(0) + ' km/s';
  document.getElementById('stat-sg-nfac').textContent = nFac.toFixed(3) + ' \u03c3_px';
  document.getElementById('stat-sg-peak').textContent = ((maxSg / maxTrue) * 100).toFixed(1) + '%';
  document.getElementById('stat-sg-boxpeak').textContent = 'boxcar: ' + ((maxBox / maxTrue) * 100).toFixed(1) + '%';

  let cIdx = 0;
  for (let i = 1; i < nPx; i++) if (Math.abs(v[i] - vCenter) < Math.abs(v[cIdx] - vCenter)) cIdx = i;
  const half = Math.floor(W / 2), p = deg + 1, bVec = Array(p).fill(0);
  for (let k = -half; k <= half; k++) { const ii = Math.min(nPx - 1, Math.max(0, cIdx + k)); for (let r = 0; r < p; r++) bVec[r] += noisy[ii] * Math.pow(k, r); }
  const coeffs = Array(p).fill(0);
  for (let r = 0; r < p; r++) for (let c = 0; c < p; c++) coeffs[r] += sgRes.invMatrix[r][c] * bVec[c];
  const locX = [], locY = [];
  for (let k = -half; k <= half; k++) { const ii = cIdx + k; if (ii >= 0 && ii < nPx) { locX.push(v[ii] / 1000); let val = 0; for (let r = 0; r < p; r++) val += coeffs[r] * Math.pow(k, r); locY.push(val); } }

  const vK = v.map(x => x / 1000);
  window.Plotly.react('plot-savgol-main', [
    { x: vK, y: noisy, mode: 'lines', name: 'raw noisy pixels', line: { color: 'rgba(120,120,120,0.4)', width: 1, shape: 'hv' } },
    { x: vK, y: clean, mode: 'lines', name: 'true profile', line: { color: '#888', width: 1.3, dash: 'dot' } },
    { x: vK, y: boxRes.smoothed, mode: 'lines', name: 'boxcar (' + W + ' px)', line: { color: '#D55E00', width: 1.6, dash: 'dash' } },
    { x: vK, y: sgRes.smoothed, mode: 'lines', name: 'Savitzky-Golay', line: { color: '#0072B2', width: 2.2 } },
    { x: locX, y: locY, mode: 'lines', name: 'local polynomial', line: { color: '#E69F00', width: 3 } },
    { x: [v[cIdx] / 1000], y: [sgRes.smoothed[cIdx]], mode: 'markers', name: 'centre (k=0)', marker: { size: 10, color: '#E69F00', line: { color: '#333', width: 1.5 } } },
  ], wtLayout({
    margin: { l: 58, r: 16, t: 46, b: 42 }, legend: { orientation: 'h', x: 0, y: 1.13, font: { size: 9.5 } },
    xaxis: Object.assign({ title: { text: 'Velocity (10\u00b3 km/s)' }, range: [-13.5, 9.5] }, WT_AX),
    yaxis: Object.assign({ title: { text: 'Flux (arb.)' } }, WT_AX),
    shapes: [{ type: 'rect', x0: v[Math.max(0, cIdx - half)] / 1000, x1: v[Math.min(nPx - 1, cIdx + half)] / 1000, y0: 0, y1: 1, yref: 'paper', fillcolor: 'rgba(230,159,0,0.12)', line: { color: 'rgba(230,159,0,0.5)', width: 1, dash: 'dot' } }],
  }), WT_CFG);
}

// ---- Module 4c: blue-wall vs outer-wing velocity ----------------------------
const VEL_ARCHETYPES = {
  ggi41:     { vCds: -8850, vToe: -9750, toeAmp: 0.24, widthWall: 420, shelfDefault: 0.04, snrDefault: 28, escat: 0.12, escatW: 1500 },
  '98s488':  { vCds: -5050, vToe: -6100, toeAmp: 0.10, widthWall: 360, shelfDefault: 0.22, snrDefault: 32, escat: 0.05, escatW: 1500 },
  '10jl107': { vCds: -2100, vToe: -5800, toeAmp: 0.42, widthWall: 280, shelfDefault: 0.02, snrDefault: 36, escat: 0.55, escatW: 3500 },
  '23ixf619':{ vCds: -6960, vToe: -8200, toeAmp: 0.14, widthWall: 340, shelfDefault: 0.06, snrDefault: 24, escat: 0.08, escatW: 1500 },
};
let velPreset = '23ixf619';
const velSeed = 7;

function measureWallAnd99(v, fcRaw, sigPx, maskIsm) {
  const fc = fcRaw.slice();
  if (maskIsm) {
    const goodX = [], goodY = [];
    v.forEach((x, i) => { if (!(Math.abs(x) < 280 || Math.abs(x - 770) < 280 || Math.abs(x - 1350) < 280)) { goodX.push(x); goodY.push(fc[i]); } });
    v.forEach((x, i) => {
      if (Math.abs(x) < 280 || Math.abs(x - 770) < 280 || Math.abs(x - 1350) < 280) {
        let j = 0; while (j < goodX.length - 2 && goodX[j + 1] < x) j++;
        const t = (x - goodX[j]) / (goodX[j + 1] - goodX[j]); fc[i] = goodY[j] + t * (goodY[j + 1] - goodY[j]);
      }
    });
  }
  const dv = v[1] - v[0], W = Math.max(5, Math.round(800.0 / dv) | 1);
  const sm = savgol(fc, W, 2).smoothed;
  let pkIdx = 0, pk = -1e9;
  v.forEach((x, i) => { if (x >= -10000 && x <= 6000 && sm[i] > pk) { pk = sm[i]; pkIdx = i; } });
  const sigRes = sigPx / Math.sqrt(Math.max(1.0, W / 2.3));
  if (pk / sigRes < 6.0) return { vw: NaN, v99: NaN, sm, slope: NaN, vInfl: NaN, yInfl: NaN, pk };
  let ipkB = pkIdx; { let pb = -1e9; v.forEach((x, i) => { if (x < 500 && sm[i] > pb) { pb = sm[i]; ipkB = i; } }); }
  const pkB = sm[ipkB] > 0.35 * pk ? sm[ipkB] : pk;
  let slMax = 1e-30;
  for (let i = 1; i < ipkB; i++) { const g = (sm[i + 1] - sm[i - 1]) / (2 * dv); if (g > slMax) slMax = g; }
  const stepReq = Math.max(2, Math.round(350.0 / dv));
  let gateBlueIdx = 0, flatCnt = 0;
  for (let i = ipkB; i >= 0; i--) {
    if (v[i] < -11500 || sm[i] <= 0) { gateBlueIdx = i; break; }
    const g = (i > 0 && i < sm.length - 1) ? (sm[i + 1] - sm[i - 1]) / (2 * dv) : 0;
    if (sm[i] < 0.22 * pkB && g < 0.12 * slMax) { flatCnt++; if (flatCnt >= stepReq) { gateBlueIdx = i + flatCnt - 1; break; } } else flatCnt = 0;
  }
  let redIdx = v.findIndex(x => x > 6500); if (redIdx < 0) redIdx = v.length - 1;
  const pos = sm.map((y, i) => (i >= gateBlueIdx && i <= redIdx && y > 0 ? y : 0));
  const tot = pos.reduce((a, b) => a + b, 0);
  let cum = 0, v99 = NaN;
  for (let i = gateBlueIdx; i <= redIdx; i++) { cum += pos[i]; if (cum >= 0.01 * tot) { v99 = v[i]; break; } }
  let maxSlope = -1e9, inflIdx = -1;
  for (let i = Math.max(1, gateBlueIdx); i <= ipkB; i++) {
    if (v[i] > -12500 && sm[i] >= 0.18 * pkB && sm[i] <= 0.85 * pkB) { const sl = (sm[i + 1] - sm[i - 1]) / (2 * dv); if (sl > maxSlope) { maxSlope = sl; inflIdx = i; } }
  }
  let vw = NaN;
  if (inflIdx > 0 && maxSlope > 0) vw = v[inflIdx] - sm[inflIdx] / maxSlope;
  return { vw, v99, sm, slope: maxSlope, vInfl: inflIdx >= 0 ? v[inflIdx] : NaN, yInfl: inflIdx >= 0 ? sm[inflIdx] : NaN, pk };
}

async function updateVelocityLab() {
  if (!(await ensurePlotly())) return;
  const arch = VEL_ARCHETYPES[velPreset];
  const snr = parseFloat(document.getElementById('sl-vel-snr').value);
  const shelfAmp = parseFloat(document.getElementById('sl-vel-shelf').value);
  const maskIsm = document.getElementById('chk-vel-ism').checked;
  document.getElementById('val-vel-snr').textContent = snr.toFixed(0);
  document.getElementById('val-vel-shelf').textContent = shelfAmp.toFixed(2);

  const dv = 155.0, v = [];
  for (let x = -14000; x <= 8000; x += dv) v.push(x);
  const buildClean = (blueCenter) => v.map(x => {
    const core = 1.0 / (1 + Math.exp((-x + blueCenter) / arch.widthWall)) / (1 + Math.exp((x + arch.vCds * 0.85) / 520));
    const toe = arch.toeAmp * Math.exp(-Math.abs(x) / (Math.abs(arch.vToe) * 0.42));
    const lorentz = arch.escat * (1.0 / (1 + Math.pow(x / arch.escatW, 2)));
    const shelf = shelfAmp * Math.exp(-0.5 * Math.pow((x + 8600) / 1400, 2));
    const ismDip = 1.0 - 0.55 * Math.exp(-0.5 * Math.pow(x / 130, 2)) - 0.48 * Math.exp(-0.5 * Math.pow((x - 770) / 130, 2)) - 0.42 * Math.exp(-0.5 * Math.pow((x - 1350) / 130, 2));
    return (core + toe + lorentz) * Math.max(0.15, ismDip) + shelf;
  });
  let clean = buildClean(arch.vCds);
  const vw0 = measureWallAnd99(v, clean, Math.max(...clean) * 1e-3, maskIsm).vw;
  if (Number.isFinite(vw0)) clean = buildClean(arch.vCds + (arch.vCds - vw0));
  const pkClean = Math.max(...clean), Wlab = Math.max(5, Math.round(800.0 / dv) | 1);
  const sigRes = pkClean / snr, sigPx = sigRes * Math.sqrt(Math.max(1.0, Wlab / 2.3));
  const rng = mulberry32(velSeed);
  const fcObs = clean.map(y => y + sigPx * randn(rng));
  const res = measureWallAnd99(v, fcObs, sigPx, maskIsm);

  const curWallDraws = [], cur99Draws = [];
  for (let d = 0; d < 80; d++) {
    const r = measureWallAnd99(v, clean.map(y => y + sigPx * randn(rng)), sigPx, maskIsm);
    if (Number.isFinite(r.vw)) curWallDraws.push(Math.abs(r.vw));
    if (Number.isFinite(r.v99)) cur99Draws.push(Math.abs(r.v99));
  }
  const wErr = 0.5 * (percentile(curWallDraws, 84) - percentile(curWallDraws, 16));
  const n99Err = 0.5 * (percentile(cur99Draws, 84) - percentile(cur99Draws, 16));
  const escatFlag = Number.isFinite(res.v99) && Number.isFinite(res.vw) && Math.abs(res.v99 - res.vw) > 1500;
  document.getElementById('stat-vel-true').textContent = arch.vCds + ' km/s';
  document.getElementById('stat-vel-note').textContent = 'outer toe: ' + arch.vToe + ' km/s';
  document.getElementById('stat-vel-wall').textContent = Number.isFinite(res.vw) ? res.vw.toFixed(0) + ' km/s' : 'gated (<6\u03c3)';
  document.getElementById('stat-vel-wallmc').textContent = Number.isFinite(wErr) ? 'MC 1\u03c3: \u00b1' + wErr.toFixed(0) : '';
  document.getElementById('stat-vel-99').textContent = Number.isFinite(res.v99) ? res.v99.toFixed(0) + ' km/s' : 'gated (<6\u03c3)';
  document.getElementById('stat-vel-99mc').textContent = Number.isFinite(n99Err) ? 'MC 1\u03c3: \u00b1' + n99Err.toFixed(0) : '';
  const isHybridWall = snr >= 12.0 && Number.isFinite(res.vw);
  const vPrim = isHybridWall ? res.vw : res.v99;
  document.getElementById('stat-vel-escat').textContent = Number.isFinite(vPrim) ? vPrim.toFixed(0) + ' (' + (isHybridWall ? 'wall' : '99% low S/N') + ')' : 'gated';
  document.getElementById('stat-vel-ratio').textContent = 'S/N=' + snr.toFixed(0) + ' | e_scat=' + escatFlag;

  const vK = v.map(x => x / 1000);
  const tracesMain = [
    { x: vK, y: fcObs, mode: 'lines', name: 'noisy observed', line: { color: 'rgba(120,120,120,0.45)', width: 1.1, shape: 'hv' } },
    { x: vK, y: res.sm, mode: 'lines', name: 'ISM-masked SG', line: { color: '#333', width: 2 } },
    { x: [arch.vCds / 1000, arch.vCds / 1000], y: [-0.2, pkClean * 1.2], mode: 'lines', name: 'true V_CDS', line: { color: '#E69F00', width: 1.6, dash: 'dot' } },
  ];
  if (Number.isFinite(res.vw)) {
    tracesMain.push({ x: [res.vw / 1000, (res.vInfl + (pkClean - res.yInfl) / res.slope) / 1000], y: [0, pkClean], mode: 'lines', name: 'wall tangent', line: { color: '#0072B2', width: 2, dash: 'dash' } });
    tracesMain.push({ x: [res.vw / 1000, res.vw / 1000], y: [-0.2, pkClean * 1.2], mode: 'lines', name: 'v_blue_wall', line: { color: '#0072B2', width: 2.2 } });
  }
  if (Number.isFinite(res.v99)) tracesMain.push({ x: [res.v99 / 1000, res.v99 / 1000], y: [-0.2, pkClean * 1.2], mode: 'lines', name: 'v_blue99', line: { color: '#009E73', width: 2.2, dash: 'dashdot' } });
  window.Plotly.react('plot-velocity-main', tracesMain, wtLayout({
    margin: { l: 58, r: 16, t: 46, b: 42 }, legend: { orientation: 'h', x: 0, y: 1.13, font: { size: 9.5 } },
    xaxis: Object.assign({ title: { text: 'Velocity (10\u00b3 km/s)' }, range: [-13.5, 7.5] }, WT_AX),
    yaxis: Object.assign({ title: { text: 'F - F_cont' }, range: [-0.22, pkClean * 1.25] }, WT_AX),
  }), WT_CFG);

  const snrGrid = [6, 9, 13, 18, 26, 38, 55];
  const wMed = [], wLo = [], wHi = [], nMed = [], nLo = [], nHi = [], rngCurve = mulberry32(909);
  snrGrid.forEach(sVal => {
    const sp = (pkClean / sVal) * Math.sqrt(Math.max(1.0, Wlab / 2.3)), wd = [], nd = [];
    for (let k = 0; k < 50; k++) {
      const r = measureWallAnd99(v, clean.map(y => y + sp * randn(rngCurve)), sp, maskIsm);
      if (Number.isFinite(r.vw)) wd.push(Math.abs(r.vw) / 1000);
      if (Number.isFinite(r.v99)) nd.push(Math.abs(r.v99) / 1000);
    }
    wMed.push(median(wd)); wLo.push(percentile(wd, 16)); wHi.push(percentile(wd, 84));
    nMed.push(median(nd)); nLo.push(percentile(nd, 16)); nHi.push(percentile(nd, 84));
  });
  window.Plotly.react('plot-velocity-mc', [
    { x: [...snrGrid, ...snrGrid.slice().reverse()], y: [...wHi, ...wLo.slice().reverse()], fill: 'toself', fillcolor: 'rgba(0,114,178,0.15)', line: { width: 0 }, name: 'wall 16-84%', showlegend: false },
    { x: [...snrGrid, ...snrGrid.slice().reverse()], y: [...nHi, ...nLo.slice().reverse()], fill: 'toself', fillcolor: 'rgba(0,158,115,0.15)', line: { width: 0 }, name: '99 16-84%', showlegend: false },
    { x: snrGrid, y: wMed, mode: 'lines+markers', name: '|v_blue_wall|', line: { color: '#0072B2', width: 2 } },
    { x: snrGrid, y: nMed, mode: 'lines+markers', name: '|v_blue99|', line: { color: '#009E73', width: 2 } },
    { x: [6, 55], y: [Math.abs(arch.vCds) / 1000, Math.abs(arch.vCds) / 1000], mode: 'lines', name: 'true |V_CDS|', line: { color: '#E69F00', width: 1.4, dash: 'dot' } },
  ], wtLayout({
    margin: { l: 58, r: 16, t: 30, b: 42 },
    xaxis: Object.assign({ title: { text: 'Peak resolution-element S/N' } }, WT_AX),
    yaxis: Object.assign({ title: { text: '|v_blue| (10\u00b3 km/s)' } }, WT_AX),
  }), WT_CFG);
}

// ---- Module 5: CMFGEN efficiency, mass-loss rate, snowplow ------------------
async function updateModeling() {
  if (!(await ensurePlotly())) return;
  const mCds = parseFloat(document.getElementById('sl-mod-mcds').value);
  const vCds = parseFloat(document.getElementById('sl-mod-vcds').value);
  document.getElementById('val-mod-mcds').textContent = mCds.toFixed(1);
  document.getElementById('val-mod-vcds').textContent = vCds.toFixed(0);

  const mGrid = [0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0];
  const effDjb = [0.103, 0.111, 0.105, 0.095, 0.085, 0.075, 0.055, 0.042];  // DJB26 late-time L(Mg II)/P_shock
  let j = 0;
  while (j < mGrid.length - 2 && mGrid[j + 1] < mCds) j++;
  const frac = (mCds - mGrid[j]) / (mGrid[j + 1] - mGrid[j]);
  const effCur = effDjb[j] + frac * (effDjb[j + 1] - effDjb[j]);

  // Bostroem+2026 Eq.1 reverse-shock mass-loss rate
  const mdotFromPshock = (pShock, vRevKms, vWindKms) => (2 * pShock * (vWindKms / 10.0) / (1.13e40 * Math.pow(vRevKms / 1e4, 3))) * 1e-5;
  const lObs = 4.26e39, vWind = 10, vRev = Math.abs(vCds);
  const mdotRev = mdotFromPshock(lObs / effCur, vRev, vWind);
  const snowRatio = 11700.0 / vRev;
  const mdotCurve = mGrid.map((m, i) => mdotFromPshock(lObs / effDjb[i], vRev, vWind));

  document.getElementById('stat-mod-eff').textContent = (effCur * 100).toFixed(1) + '%';
  document.getElementById('stat-mod-mdot').textContent = mdotRev.toExponential(2) + ' M_sun/yr';
  document.getElementById('stat-mod-snow').textContent = 'v0/v = ' + snowRatio.toFixed(2) + 'x';

  window.Plotly.react('plot-modeling-csm', [
    { x: mGrid, y: effDjb.map(e => e * 100), mode: 'lines+markers', name: 'DJB26 efficiency (left)', line: { color: '#7B5EA7', width: 2.2 } },
    { x: [0.1, 2.0], y: [31.7, 31.7], mode: 'lines', name: 'DH22 thin shell (31.7%)', line: { color: '#0072B2', width: 1.6, dash: 'dash' } },
    { x: [mCds], y: [effCur * 100], mode: 'markers', name: 'current', marker: { size: 12, color: '#7B5EA7', line: { color: '#333', width: 2 } }, showlegend: false },
    { x: mGrid, y: mdotCurve, yaxis: 'y2', mode: 'lines', name: 'inferred Mdot_rev (right)', line: { color: '#E69F00', width: 2.4 } },
    { x: [mCds], y: [mdotRev], yaxis: 'y2', mode: 'markers', name: 'current Mdot', marker: { size: 12, color: '#E69F00', line: { color: '#333', width: 2 } }, showlegend: false },
  ], wtLayout({
    margin: { l: 60, r: 66, t: 44, b: 46 },
    legend: { orientation: 'h', x: 0, y: 1.14, font: { size: 9.5 } },
    xaxis: Object.assign({ title: { text: 'Swept shell mass M_CDS (M_sun)' } }, WT_AX),
    yaxis: Object.assign({ title: { text: 'L(Mg II) / P_shock (%)' }, range: [0, 35] }, WT_AX),
    yaxis2: { title: { text: 'Mdot_rev (M_sun/yr)' }, overlaying: 'y', side: 'right', type: 'log', showgrid: false, ticks: 'inside', ticklen: 5, tickfont: { size: 11 }, linewidth: 1.1, linecolor: '#555' },
  }), WT_CFG);
}

// ---- TOC scroll-spy ---------------------------------------------------------
function initScrollSpy() {
  const links = [...document.querySelectorAll('.wt-toc a')];
  const byId = Object.fromEntries(links.map(a => [a.dataset.step, a]));
  const obs = new IntersectionObserver((entries) => {
    entries.forEach(e => {
      if (e.isIntersecting) {
        links.forEach(a => a.classList.remove('active'));
        if (byId[e.target.id]) byId[e.target.id].classList.add('active');
      }
    });
  }, { rootMargin: '-45% 0px -50% 0px', threshold: 0 });
  document.querySelectorAll('.wt-module').forEach(s => obs.observe(s));
}

// ---- init -------------------------------------------------------------------
document.addEventListener('DOMContentLoaded', () => {
  if (WCFG.REPO) document.getElementById('link-repo').href = `https://github.com/${WCFG.REPO}`;
  initScrollSpy();
  ['sl-red-counts', 'sl-red-nexp'].forEach(id => document.getElementById(id).addEventListener('input', updateReduction));
  document.getElementById('chk-red-fail').addEventListener('change', updateReduction);
  ['sl-lya-nhi', 'sl-lya-z', 'sl-lya-pcyg'].forEach(id => document.getElementById(id).addEventListener('input', updateLya));
  ['sl-mod-logn', 'sl-mod-b'].forEach(id => document.getElementById(id).addEventListener('input', updateCoG));

  // Module 4: DER_SNR
  ['sl-der-noise', 'sl-der-curv', 'sl-der-spikes', 'sl-der-idx'].forEach(id => document.getElementById(id).addEventListener('input', updateDerSnr));
  document.getElementById('btn-der-play').addEventListener('click', (e) => {
    const btn = e.currentTarget, sl = document.getElementById('sl-der-idx');
    if (derTimer) { clearInterval(derTimer); derTimer = null; btn.textContent = 'Animate stencil'; btn.classList.remove('active'); }
    else {
      btn.textContent = 'Pause'; btn.classList.add('active');
      derTimer = setInterval(() => { let next = parseInt(sl.value, 10) + 2; if (next > 175) next = 4; sl.value = next; sl.dispatchEvent(new Event('input')); }, 110);
    }
  });
  // Module 4: Savitzky-Golay
  document.querySelectorAll('#sg-grating-btns button').forEach(btn => btn.addEventListener('click', () => {
    document.querySelectorAll('#sg-grating-btns button').forEach(b => b.classList.remove('active'));
    btn.classList.add('active'); sgDv = parseFloat(btn.dataset.dv); updateSavGol();
  }));
  ['sl-sg-vkms', 'sl-sg-deg', 'sl-sg-center'].forEach(id => document.getElementById(id).addEventListener('input', updateSavGol));
  // Module 4: velocity lab
  document.querySelectorAll('#vel-preset-btns button').forEach(btn => btn.addEventListener('click', () => {
    document.querySelectorAll('#vel-preset-btns button').forEach(b => b.classList.remove('active'));
    btn.classList.add('active'); velPreset = btn.dataset.preset;
    const arch = VEL_ARCHETYPES[velPreset];
    document.getElementById('sl-vel-shelf').value = arch.shelfDefault;
    document.getElementById('sl-vel-snr').value = arch.snrDefault;
    updateVelocityLab();
  }));
  ['sl-vel-snr', 'sl-vel-shelf'].forEach(id => document.getElementById(id).addEventListener('input', updateVelocityLab));
  document.getElementById('chk-vel-ism').addEventListener('change', updateVelocityLab);
  // Module 5: modeling
  ['sl-mod-mcds', 'sl-mod-vcds'].forEach(id => document.getElementById(id).addEventListener('input', updateModeling));

  updateReduction();
  updateLya();
  updateCoG();
  updateDerSnr();
  updateSavGol();
  updateVelocityLab();
  updateModeling();
});
