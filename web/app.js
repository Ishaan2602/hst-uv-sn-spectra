'use strict';

// ---- config + small helpers -------------------------------------------------
const CFG = window.SITE_CONFIG || { OUT_BASE: '../output/', REPO: '', BRANCH: 'main' };
const OUT = CFG.OUT_BASE.endsWith('/') ? CFG.OUT_BASE : CFG.OUT_BASE + '/';
const fileURL = (p) => OUT + p;
const ghFolder = (name) => `https://github.com/${CFG.REPO}/tree/${CFG.BRANCH}/output/${name}`;

const THREADS = [
  ['emission', 'Emission (Mg II / Ly\u03b1)', 'EM'],
  ['absorption_ism', 'ISM absorption (CoG)', 'ISM'],
  ['fuv_aod', 'FUV apparent optical depth', 'AOD'],
  ['lya_nhi', 'Damped Ly\u03b1 N(H I)', 'Ly\u03b1'],
  ['naid_reddening', 'Na I D reddening', 'NaID'],
];
const THREAD_LABEL = Object.fromEntries(THREADS.map(t => [t[0], t[1]]));
const THREAD_BADGE = Object.fromEntries(THREADS.map(t => [t[0], t[2]]));
const PALETTE = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9', '#8c564b', '#111111'];
const NUM_KEYS = new Set(['z', 'n_epochs', 'n_spec']);

const $ = (sel) => document.querySelector(sel);
const esc = (s) => String(s == null ? '' : s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));
const norm = (s) => String(s || '').toLowerCase().replace(/[^a-z0-9]/g, '');

function zfmt(z) { return z == null ? '\u2014' : (+z).toLocaleString('en-US', { maximumSignificantDigits: 4 }); }
function efmt(x) { return x == null ? '\u2014' : (+x).toLocaleString('en-US', { maximumSignificantDigits: 3 }); }
function ifmt(x) { return (x == null || x === 0) ? '\u2014' : String(x); }
function fmtBytes(b) {
  if (b == null) return '';
  if (b < 1024) return b + ' B';
  if (b < 1048576) return (b / 1024).toFixed(0) + ' KB';
  return (b / 1048576).toFixed(1) + ' MB';
}

// ---- state ------------------------------------------------------------------
const STATE = {
  all: [], view: [],
  sort: { key: 'n_epochs', dir: -1 },
  prodCache: {}, specCache: {}, rawCache: {},
};

// ---- init -------------------------------------------------------------------
document.addEventListener('DOMContentLoaded', init);

async function init() {
  if (CFG.REPO) {
    $('#link-repo').href = `https://github.com/${CFG.REPO}`;
    $('#link-readme').href = `https://github.com/${CFG.REPO}/blob/${CFG.BRANCH}/README.md`;
  }
  let data;
  try {
    data = await (await fetch('data/catalog.json')).json();
  } catch (e) {
    $('#sn-tbody').innerHTML = `<tr><td colspan="9">Could not load data/catalog.json. Serve this folder over http (for example <code>python -m http.server</code>) rather than opening the file directly.</td></tr>`;
    return;
  }
  STATE.all = data.sne;
  $('#generated').textContent = `Catalog generated ${data.generated}.`;
  renderStats(data);
  populateFilters();
  wireEvents();
  applyFilters();
}

function renderStats(data) {
  const withData = data.n_with_data;
  const csm = STATE.all.filter(s => s.csm_detected).length;
  const stis = STATE.all.filter(s => s.instruments.includes('STIS')).length;
  const cos = STATE.all.filter(s => s.instruments.includes('COS')).length;
  $('#stats').innerHTML =
    `<span><b>${data.n_sn}</b> supernovae</span>` +
    `<span><b>${withData}</b> with reduced data</span>` +
    `<span><b>${csm}</b> with CSM emission</span>` +
    `<span><b>${stis}</b> STIS &middot; <b>${cos}</b> COS</span>`;
}

function populateFilters() {
  const types = [...new Set(STATE.all.map(s => s.type).filter(Boolean))].sort();
  const grats = [...new Set(STATE.all.flatMap(s => s.gratings))].sort();
  const instr = [...new Set(STATE.all.flatMap(s => s.instruments))].sort();
  fill($('#f-type'), types.map(t => [t, t]));
  fill($('#f-instr'), instr.map(t => [t, t]));
  fill($('#f-grating'), grats.map(t => [t, t]));
  fill($('#f-thread'), THREADS.map(t => [t[0], t[1]]));
}
function fill(sel, pairs) {
  for (const [val, label] of pairs) {
    const o = document.createElement('option');
    o.value = val; o.textContent = label; sel.appendChild(o);
  }
}

function wireEvents() {
  const rerun = () => applyFilters();
  ['#search', '#f-type', '#f-instr', '#f-grating', '#f-thread', '#f-zmin', '#f-zmax',
    '#f-csm', '#f-data'].forEach(id => {
      const el = $(id);
      el.addEventListener(el.tagName === 'SELECT' || el.type === 'checkbox' ? 'change' : 'input', rerun);
    });
  $('#reset').addEventListener('click', () => {
    $('#search').value = '';
    ['#f-type', '#f-instr', '#f-grating', '#f-thread'].forEach(id => $(id).value = '');
    ['#f-zmin', '#f-zmax'].forEach(id => $(id).value = '');
    ['#f-csm', '#f-data'].forEach(id => $(id).checked = false);
    applyFilters();
  });
  document.querySelectorAll('th.sortable').forEach(th => {
    th.addEventListener('click', () => {
      const key = th.dataset.sort;
      STATE.sort = { key, dir: STATE.sort.key === key ? -STATE.sort.dir : (NUM_KEYS.has(key) ? -1 : 1) };
      applyFilters();
    });
  });
  $('#detail-close').addEventListener('click', closeDetail);
  $('#detail').addEventListener('click', (e) => { if (e.target === $('#detail')) closeDetail(); });
  document.addEventListener('keydown', (e) => { if (e.key === 'Escape') closeDetail(); });
}

// ---- filter + sort + render table ------------------------------------------
function applyFilters() {
  const q = norm($('#search').value);
  const ftype = $('#f-type').value, finstr = $('#f-instr').value, fgrat = $('#f-grating').value, fthread = $('#f-thread').value;
  const zmin = parseFloat($('#f-zmin').value), zmax = parseFloat($('#f-zmax').value);
  const fcsm = $('#f-csm').checked, fdata = $('#f-data').checked;

  let rows = STATE.all.filter(s => {
    if (q && !norm(s.name).includes(q) && !norm(s.display).includes(q) && !norm(s.alias).includes(q)) return false;
    if (ftype && s.type !== ftype) return false;
    if (finstr && !s.instruments.includes(finstr)) return false;
    if (fgrat && !s.gratings.includes(fgrat)) return false;
    if (fthread && !s.threads.includes(fthread)) return false;
    if (!isNaN(zmin) && (s.z == null || s.z < zmin)) return false;
    if (!isNaN(zmax) && (s.z == null || s.z > zmax)) return false;
    if (fcsm && !s.csm_detected) return false;
    if (fdata && !s.has_data) return false;
    return true;
  });

  const { key, dir } = STATE.sort;
  const val = (s) => {
    if (NUM_KEYS.has(key)) return s[key];
    if (Array.isArray(s[key])) return s[key].join(',');
    return (s[key] || '').toString().toLowerCase();
  };
  rows.sort((a, b) => {
    const va = val(a), vb = val(b);
    if (va == null && vb == null) return 0;
    if (va == null) return 1;            // nulls always last
    if (vb == null) return -1;
    if (va < vb) return -dir;
    if (va > vb) return dir;
    return a.display.localeCompare(b.display);
  });

  STATE.view = rows;
  renderTable(rows);
  $('#result-count').textContent = `${rows.length} of ${STATE.all.length} shown`;
  document.querySelectorAll('th.sortable').forEach(th => {
    th.classList.toggle('sort-asc', th.dataset.sort === key && dir === 1);
    th.classList.toggle('sort-desc', th.dataset.sort === key && dir === -1);
  });
}

function renderTable(rows) {
  const tb = $('#sn-tbody');
  $('#empty').classList.toggle('hidden', rows.length > 0);
  tb.innerHTML = rows.map(s => {
    const sub = norm(s.display) !== norm(s.name) ? ` <span class="sn-sub">${esc(s.name)}</span>` : '';
    const badges = s.threads.map(t => `<span class="badge" title="${esc(THREAD_LABEL[t] || t)}">${esc(THREAD_BADGE[t] || t)}</span>`).join('');
    const csm = s.csm_detected ? '<span class="badge csm" title="CSM interaction emission detected">CSM</span>' : '';
    const pending = s.has_data ? '' : '<span class="badge pending" title="Catalogued; reduction pending">pending</span>';
    const grats = s.gratings.join(' ');
    const attrs = s.has_data ? ` tabindex="0" role="button" aria-label="Open ${esc(s.display)}"` : '';
    return `<tr data-name="${esc(s.name)}" class="${s.has_data ? '' : 'no-data'}"${attrs}>
      <td><span class="sn-name">${esc(s.display)}</span>${sub}</td>
      <td>${esc(s.type) || '\u2014'}</td>
      <td class="num">${zfmt(s.z)}</td>

      <td>${esc(s.instruments.join(', ')) || '\u2014'}</td>
      <td class="gratings-cell" title="${esc(grats)}">${esc(grats) || '\u2014'}</td>
      <td class="num">${ifmt(s.n_epochs)}</td>
      <td class="num">${ifmt(s.n_spec)}</td>
      <td><span class="badges">${badges}${csm}${pending}</span></td>
    </tr>`;
  }).join('');
  tb.querySelectorAll('tr:not(.no-data)').forEach(tr => {
    tr.addEventListener('click', () => openDetail(tr.dataset.name));
    tr.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); openDetail(tr.dataset.name); } });
  });
}

// ---- detail view ------------------------------------------------------------
async function openDetail(name) {
  const rec = STATE.all.find(s => s.name === name);
  if (!rec) return;
  STATE._lastFocus = document.activeElement;
  const overlay = $('#detail'), body = $('#detail-body');
  body.innerHTML = `<p class="muted">Loading ${esc(rec.display)}\u2026</p>`;
  overlay.classList.remove('hidden');
  document.body.style.overflow = 'hidden';

  let prod = STATE.prodCache[name];
  if (!prod) {
    try {
      prod = await (await fetch(fileURL(`${name}/${name}_products.json`))).json();
      STATE.prodCache[name] = prod;
    } catch (e) {
      body.innerHTML = `<p>Could not load products for ${esc(rec.display)}.</p>`;
      return;
    }
  }
  renderDetail(rec, prod);
  $('#detail-close').focus();
}
function closeDetail() {
  if ($('#detail').classList.contains('hidden')) return;
  $('#detail').classList.add('hidden');
  document.body.style.overflow = '';
  if (STATE._lastFocus && STATE._lastFocus.focus) STATE._lastFocus.focus();
}

function renderDetail(rec, prod) {
  const p = prod.products || {};
  const meta = [
    ['R.A. (deg)', rec.ra == null ? '\u2014' : rec.ra.toFixed(5)],
    ['Dec. (deg)', rec.dec == null ? '\u2014' : rec.dec.toFixed(5)],
    ['Redshift z', zfmt(rec.z)],
    ['E(B\u2212V) MW', efmt(rec.ebv_mw)],
    ['Host E(B\u2212V)', efmt(rec.host_ebv)],
    ...(rec.host_rv != null ? [['Host R_V', efmt(rec.host_rv)]] : []),
    ['Instruments', rec.instruments.join(', ') || '\u2014'],
    ['Epochs', ifmt(rec.n_epochs)],
    ['Exposures', ifmt(rec.n_spec)],
    ['Discovery', rec.disc_date || '\u2014'],
  ];
  const links = [
    `<a href="${ghFolder(rec.name)}" target="_blank" rel="noopener">Browse all files on GitHub</a>`,
    `<a href="${fileURL(`${rec.name}/${rec.name}_products.json`)}" target="_blank" rel="noopener">products.json</a>`,
  ];
  const threadChips = rec.threads.map(t => `<span class="chip" title="${esc(THREAD_LABEL[t])}">${esc(THREAD_LABEL[t])}</span>`).join('') || '<span class="muted">none</span>';

  const html = `
    <h2 class="detail-title">${esc(rec.display)}</h2>
    <div class="detail-sub">${esc(rec.name)} &middot; ${esc(rec.type) || 'type n/a'} &middot; ${rec.gratings.length} grating(s): ${esc(rec.gratings.join(' '))}</div>
    <div class="detail-links">${links.join('')}</div>
    <div class="meta-grid">${meta.map(m => `<div><span class="k">${m[0]}</span><span class="v">${esc(m[1])}</span></div>`).join('')}</div>
    <div style="margin:-6px 0 6px">Science products: ${threadChips}</div>
    <div id="viewer-mount"></div>
    <div id="downloads-mount"></div>`;
  $('#detail-body').innerHTML = html;

  buildViewer(rec, p);
  buildDownloads(rec, p);
  $('#detail').scrollTop = 0;
}

// ---- spectrum viewer --------------------------------------------------------
function epochObjects(p) {
  const rs = (p.reduced_spectra || {});
  const nat = rs.epoch_native || [], res = rs.epoch_resel || [];
  const byKey = {};
  const keyOf = (path) => path.split('/').pop().replace(/_(native|resel)\.txt$/, '');
  nat.forEach(path => { const k = keyOf(path); (byKey[k] = byKey[k] || {}).native = path; });
  res.forEach(path => { const k = keyOf(path); (byKey[k] = byKey[k] || {}).resel = path; });
  return Object.entries(byKey).map(([k, v]) => {
    const m = k.match(/day(-?[0-9.]+)/);
    const d = k.match(/(\d{4}-\d{2}-\d{2})/);
    return { key: k, day: m ? parseFloat(m[1]) : NaN, date: d ? d[1] : '',
             label: (m ? `day ${m[1]}` : k) + (d ? ` (${d[1]})` : ''), native: v.native, resel: v.resel };
  }).sort((a, b) => (isNaN(a.day) ? 1e9 : a.day) - (isNaN(b.day) ? 1e9 : b.day));
}

function buildViewer(rec, p) {
  const epochs = epochObjects(p);
  const mount = $('#viewer-mount');
  if (!epochs.length) { mount.innerHTML = ''; return; }
  const checks = epochs.map((e, i) =>
    `<label><input type="checkbox" class="ep-chk" value="${i}" ${i === 0 ? 'checked' : ''}>${esc(e.label)}</label>`).join('');
  mount.innerHTML = `
    <h3>Spectrum viewer</h3>
    <div class="viewer-controls">
      <fieldset><legend>Sampling</legend>
        <label><input type="radio" name="samp" value="native" checked> native</label>
        <label><input type="radio" name="samp" value="resel"> resel</label>
      </fieldset>
      <fieldset><legend>Flux axis</legend>
        <label><input type="radio" name="yscale" value="linear" checked> linear</label>
        <label><input type="radio" name="yscale" value="log"> log</label>
      </fieldset>
      <fieldset><legend>Error</legend>
        <label><input type="checkbox" id="showerr"> shaded band</label>
      </fieldset>
    </div>
    <div class="epoch-actions">
      <span>Epochs:</span>
      <button type="button" id="ep-all">select all</button>
      <button type="button" id="ep-none">clear</button>
    </div>
    <div class="epoch-list">${checks}</div>
    <div id="spec-plot"></div>
    <p class="viewer-hint">Drag to zoom, double-click to reset. Flux is observer-frame and not dereddened. Gaps are masked airglow / detector breaks. The error band is clearest on faint, low signal-to-noise epochs. Large native spectra are decimated for display; downloads stay full resolution.</p>`;

  STATE._epochs = epochs;
  STATE._sn = rec.name;
  mount.querySelectorAll('.ep-chk, input[name="samp"], input[name="yscale"], #showerr')
    .forEach(el => el.addEventListener('change', updatePlot));
  $('#ep-all').addEventListener('click', () => { mount.querySelectorAll('.ep-chk').forEach(c => c.checked = true); updatePlot(); });
  $('#ep-none').addEventListener('click', () => { mount.querySelectorAll('.ep-chk').forEach(c => c.checked = false); updatePlot(); });
  updatePlot();
}

async function ensurePlotly() {
  for (let i = 0; i < 120 && typeof window.Plotly === 'undefined'; i++) await new Promise(r => setTimeout(r, 50));
  return typeof window.Plotly !== 'undefined';
}

async function parseSpectrum(path) {
  if (STATE.specCache[path]) return STATE.specCache[path];
  const txt = await (await fetch(fileURL(path))).text();
  const wvl = [], flux = [], err = [];
  for (const line of txt.split('\n')) {
    if (!line || line[0] === '#') continue;
    const a = line.trim().split(/\s+/);
    if (a.length < 2) continue;
    const w = parseFloat(a[0]), f = parseFloat(a[1]), e = parseFloat(a[2]);
    if (isNaN(w)) continue;
    wvl.push(w); flux.push(isNaN(f) ? null : f); err.push(isNaN(e) ? null : e);
  }
  const out = { wvl, flux, err };
  STATE.specCache[path] = out;
  return out;
}

async function updatePlot() {
  const mount = $('#viewer-mount');
  const idxs = [...mount.querySelectorAll('.ep-chk:checked')].map(c => +c.value);
  const samp = mount.querySelector('input[name="samp"]:checked').value;
  const ylog = mount.querySelector('input[name="yscale"]:checked').value === 'log';
  const showErr = $('#showerr').checked;
  const div = $('#spec-plot');
  if (!(await ensurePlotly())) { div.innerHTML = '<p class="muted">Viewer library still loading\u2026</p>'; return; }
  if (!idxs.length) { window.Plotly.purge(div); div.innerHTML = '<p class="viewer-hint">Select one or more epochs above.</p>'; return; }

  const specs = await Promise.all(idxs.map(async i => {
    const e = STATE._epochs[i];
    const path = (samp === 'resel' && e.resel) ? e.resel : (e.native || e.resel);
    return { e, path, data: await parseSpectrum(path) };
  }));

  const nEp = specs.length;
  const useViridis = nEp > 8;      // many epochs: phase-ordered gradient instead of repeating colors
  const legendOut = nEp > 6;
  const traces = [];
  specs.forEach((s, k) => {
    const color = useViridis ? viridis(nEp > 1 ? k / (nEp - 1) : 0) : PALETTE[k % PALETTE.length];
    const dec = decimateIdx(s.data.flux, MAXPTS);   // envelope-decimate heavy native arrays for display only
    const X = sampleBy(s.data.wvl, dec), F = sampleBy(s.data.flux, dec);
    if (showErr) {
      const up = [], lo = [];
      for (let j = 0; j < s.data.flux.length; j++) {
        const f = s.data.flux[j], e = s.data.err[j];
        if (f == null || e == null) { up.push(null); lo.push(null); }
        else if (ylog) { up.push(f > 0 ? f + e : null); lo.push(f > 0 ? Math.max(f - e, f * 1e-3) : null); }
        else { up.push(f + e); lo.push(f - e); }
      }
      const U = sampleBy(up, dec), L = sampleBy(lo, dec);
      // Build one closed polygon per contiguous gap-free run (top edge out, bottom edge back),
      // separated by nulls. A single concat(reverse) loop would be fragmented by the internal NaN
      // gaps of merged spectra and fill:'toself' would then close each fragment with a straight
      // chord, drawing a spurious triangle across the gap instead of a thin band on the line.
      const { bx, by } = bandPolys(X, U, L);
      if (bx.length) traces.push({ x: bx, y: by,
        fill: 'toself', fillcolor: rgbA(color, 0.2), line: { width: 0 }, hoverinfo: 'skip', showlegend: false });
    }
    traces.push({ x: X, y: F, mode: 'lines', name: s.e.label,
      line: { width: 1, color }, connectgaps: false,
      hovertemplate: '%{x:.1f} \u00c5<br>%{y:.3e}<extra>' + esc(s.e.label) + '</extra>' });
  });

  const axc = { ticks: 'inside', mirror: 'ticks', showline: true, linewidth: 1.2, linecolor: '#333',
    minor: { ticks: 'inside' }, ticklen: 6, tickfont: { size: 12 } };
  const layout = {
    font: { family: 'Georgia, "Times New Roman", serif', size: 13, color: '#1a1a1a' },
    margin: { l: 74, r: legendOut ? 172 : 14, t: 10, b: 48 }, paper_bgcolor: '#fff', plot_bgcolor: '#fff',
    xaxis: Object.assign({ title: { text: 'Observed wavelength (\u00c5)' } }, axc),
    yaxis: Object.assign({ title: { text: 'Flux (erg s\u207b\u00b9 cm\u207b\u00b2 \u00c5\u207b\u00b9)' },
      type: ylog ? 'log' : 'linear', exponentformat: 'power' }, axc),
    showlegend: true,
    legend: legendOut
      ? { x: 1.02, xanchor: 'left', y: 1, yanchor: 'top', bgcolor: 'rgba(255,255,255,0)', font: { size: 11 } }
      : { x: 1, xanchor: 'right', y: 1, yanchor: 'top', bgcolor: 'rgba(255,255,255,0.7)', font: { size: 11 } },
    hovermode: 'closest',
  };
  window.Plotly.react(div, traces, layout, { responsive: true, displaylogo: false,
    modeBarButtonsToRemove: ['select2d', 'lasso2d', 'autoScale2d'],
    toImageButtonOptions: { filename: (STATE._sn || 'spectrum') + '_spectrum', scale: 2 } });
}

const MAXPTS = 8000;

// Min/max envelope decimation on the index axis: for each bin keep the flux argmin and argmax (in x order)
// so peaks and troughs survive, and mark any bin that contains a gap with a null so breaks are preserved.
function decimateIdx(y, maxPts) {
  const n = y.length;
  if (n <= maxPts) return null;
  const bins = Math.max(1, Math.floor(maxPts / 2));
  const step = n / bins, idx = [];
  for (let b = 0; b < bins; b++) {
    const start = Math.floor(b * step), end = Math.min(n, Math.floor((b + 1) * step));
    let minI = -1, maxI = -1, minV = Infinity, maxV = -Infinity, hasNull = false;
    for (let i = start; i < end; i++) {
      const v = y[i];
      if (v == null) { hasNull = true; continue; }
      if (v < minV) { minV = v; minI = i; }
      if (v > maxV) { maxV = v; maxI = i; }
    }
    if (minI < 0) { idx.push({ i: start, nul: true }); continue; }
    const a = Math.min(minI, maxI), c = Math.max(minI, maxI);
    idx.push({ i: a });
    if (c !== a) idx.push({ i: c });
    if (hasNull) idx.push({ i: end - 1, nul: true });
  }
  return idx;
}
const sampleBy = (arr, idx) => idx ? idx.map(o => o.nul ? null : arr[o.i]) : arr;

// Build filled-band polygons from aligned wavelength / upper / lower arrays (any of which may carry
// nulls at gaps or decimation breaks). Each maximal run of pixels where all three are finite becomes
// one closed polygon: the upper edge forward then the lower edge back. Runs are separated by a null
// so fill:'toself' closes each run on itself and never bridges a gap.
function bandPolys(X, U, L) {
  const bx = [], by = [];
  const flush = (a, b) => {
    if (a > b) return;
    for (let j = a; j <= b; j++) { bx.push(X[j]); by.push(U[j]); }
    for (let j = b; j >= a; j--) { bx.push(X[j]); by.push(L[j]); }
    bx.push(null); by.push(null);
  };
  let a = -1;
  for (let j = 0; j < X.length; j++) {
    const ok = X[j] != null && U[j] != null && L[j] != null;
    if (ok && a < 0) a = j;
    else if (!ok && a >= 0) { flush(a, j - 1); a = -1; }
  }
  if (a >= 0) flush(a, X.length - 1);
  return { bx, by };
}

const VIRIDIS = ['#440154', '#414487', '#2a788e', '#22a884', '#7ad151', '#fde725'];
function viridis(t) {
  t = Math.max(0, Math.min(1, t));
  const s = t * (VIRIDIS.length - 1), i = Math.floor(s), f = s - i;
  if (i >= VIRIDIS.length - 1) return VIRIDIS[VIRIDIS.length - 1];
  const c0 = hex2rgb(VIRIDIS[i]), c1 = hex2rgb(VIRIDIS[i + 1]);
  return `rgb(${Math.round(c0[0] + f * (c1[0] - c0[0]))},${Math.round(c0[1] + f * (c1[1] - c0[1]))},${Math.round(c0[2] + f * (c1[2] - c0[2]))})`;
}
function hex2rgb(h) { const n = parseInt(h.slice(1), 16); return [n >> 16 & 255, n >> 8 & 255, n & 255]; }
function rgbA(c, a) {
  if (c[0] === '#') { const [r, g, b] = hex2rgb(c); return `rgba(${r},${g},${b},${a})`; }
  return c.replace('rgb(', 'rgba(').replace(')', `,${a})`);
}

// ---- downloads --------------------------------------------------------------
function dlink(path) { return `<a href="${fileURL(path)}" download>${esc(path.split('/').pop())}</a>`; }
function thumb(path) {
  const name = path.split('/').pop();
  return `<figure class="thumb"><a href="${fileURL(path)}" target="_blank" rel="noopener"><img loading="lazy" src="${fileURL(path)}" alt=""></a>` +
    `<figcaption class="cap"><a href="${fileURL(path)}" target="_blank" rel="noopener" title="${esc(name)}">${esc(name)}</a>` +
    `<a class="thumb-dl" href="${fileURL(path)}" download title="Download">save</a></figcaption></figure>`;
}

function buildDownloads(rec, p) {
  const mount = $('#downloads-mount');
  const parts = [];

  // reduced spectra, per epoch
  const epochs = epochObjects(p);
  if (epochs.length) {
    const rows = epochs.map((e, i) => `<tr>
      <td>${esc(e.label)}</td>
      <td>${e.native ? `<a href="${fileURL(e.native)}" download>native</a>` : '\u2014'}</td>
      <td>${e.resel ? `<a href="${fileURL(e.resel)}" download>resel</a>` : '\u2014'}</td>
      <td><button type="button" class="ep-view" data-i="${i}">view</button></td></tr>`).join('');
    parts.push(`<h3>Reduced spectra (${epochs.length} epochs)</h3>
      <table class="dl-table"><thead><tr><th>Epoch</th><th>Native</th><th>Resel</th><th></th></tr></thead><tbody>${rows}</tbody></table>`);
  }

  // rest-frame UV time-series overview figure (shown inline so it previews, with a download link)
  if (p.timeseries_plot) {
    parts.push(`<h3>Rest-frame UV time series</h3>
      <figure class="ts-figure">
        <a href="${fileURL(p.timeseries_plot)}" target="_blank" rel="noopener"><img loading="lazy" src="${fileURL(p.timeseries_plot)}" alt="Rest-frame UV time series for ${esc(rec.display)}"></a>
        <figcaption>Normalized F / F_med multi-panel rest-frame UV time series. <a href="${fileURL(p.timeseries_plot)}" download>Download PNG</a></figcaption>
      </figure>`);
  }

  // science product JSONs
  const sci = [];
  if (p.emission && p.emission.json) sci.push(p.emission.json);
  if (p.absorption_ism && p.absorption_ism.json) sci.push(p.absorption_ism.json);
  if (p.fuv_aod && p.fuv_aod.json) sci.push(p.fuv_aod.json);
  if (p.lya_nhi && p.lya_nhi.json) sci.push(p.lya_nhi.json);
  if (p.naid_reddening && p.naid_reddening.json) sci.push(p.naid_reddening.json);
  if (sci.length) parts.push(`<h3>Science products</h3><ul class="dl-list">${sci.map(f => `<li>${dlink(f)}</li>`).join('')}</ul>`);

  // measurement tables (csv)
  const csvs = [].concat(
    (p.absorption_ism && p.absorption_ism.cog_csv) || [],
    (p.absorption_ism && p.absorption_ism.line_csv) || [],
    (p.fuv_aod && p.fuv_aod.aod_csv) || []);
  if (csvs.length) parts.push(`<h3>Measurement tables</h3><ul class="dl-list">${csvs.map(f => `<li>${dlink(f)}</li>`).join('')}</ul>`);

  // diagnostic figures (lazy thumbnails inside collapsibles)
  const galleries = [
    ['Emission diagnostics', (p.emission && p.emission.plots) || []],
    ['Absorption / ISM diagnostics', (p.absorption_ism && p.absorption_ism.plots) || []],
    ['FUV AOD diagnostics', (p.fuv_aod && p.fuv_aod.plots) || []],
    ['Ly\u03b1 N(H I) diagnostics', (p.lya_nhi && p.lya_nhi.plots) || []],
    ['Na I D diagnostics', (p.naid_reddening && p.naid_reddening.plots) || []],
  ].filter(g => g[1].length);
  if (galleries.length) {
    parts.push('<h3>Diagnostic figures</h3>' + galleries.map(([title, plots]) =>
      `<details class="gallery"><summary>${esc(title)} (${plots.length})</summary>
        <div class="thumbs">${plots.map(thumb).join('')}</div>
       </details>`).join(''));
  }

  // manifests
  const man = (p.manifest || {});
  const mans = [man.combined, man.stis, man.cos].filter(Boolean);
  if (mans.length) parts.push(`<h3>Manifests</h3><ul class="dl-list">${mans.map(f => `<li>${dlink(f)}</li>`).join('')}</ul>`);

  // raw per-detector FITS (lazy)
  if (rec.has_raw) {
    parts.push(`<h3>Raw per-detector reduction</h3>
      <p class="raw-note">Per-exposure STIS/COS calibration FITS (intermediate products, for users starting from the instrument level).</p>
      <details class="gallery" id="raw-details"><summary>Show FITS files</summary><div id="raw-mount"><p class="muted">Loading file list\u2026</p></div></details>`);
  }

  mount.innerHTML = parts.join('');

  mount.querySelectorAll('.ep-view').forEach(b => b.addEventListener('click', () => {
    const vm = $('#viewer-mount');
    vm.querySelectorAll('.ep-chk').forEach(c => c.checked = (+c.value === +b.dataset.i));
    updatePlot();
    vm.scrollIntoView({ behavior: 'smooth', block: 'start' });
  }));
  if (rec.has_raw) {
    const det = $('#raw-details');
    det.addEventListener('toggle', () => { if (det.open) loadRaw(rec.name); }, { once: true });
  }
}

async function loadRaw(name) {
  const mount = $('#raw-mount');
  let raw = STATE.rawCache[name];
  if (!raw) {
    try { raw = await (await fetch(`data/raw/${name}.json`)).json(); STATE.rawCache[name] = raw; }
    catch (e) { mount.innerHTML = '<p class="muted">Could not load FITS list.</p>'; return; }
  }
  const section = (title, arr) => !arr ? '' :
    `<h4 style="margin:8px 0 4px;font-size:13px">${title} (${arr.length})</h4>
     <ul class="dl-list">${arr.map(([path, size]) =>
       `<li><a href="${fileURL(path)}" download>${esc(path.split('/').pop())}</a> <span class="muted">${fmtBytes(size)}</span></li>`).join('')}</ul>`;
  mount.innerHTML = section('STIS', raw.stis) + section('COS', raw.cos);
}
