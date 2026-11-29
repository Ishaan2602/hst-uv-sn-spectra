import os
import numpy as np
import matplotlib
matplotlib.use('Agg')   # headless, we only save pngs
import matplotlib.pyplot as plt
import plotstyle; plotstyle.apply()
from astropy.io import fits

# per-grating extrsize. stis ccd psf broadens toward the red (charge diffusion + optical psf),
# so a fixed box doesn't fit every grating. measured off 2024iss enclosed-flux curves:
# g230lb es7 ~94%, g430l es9 ~96%, g750l es7 clips to 80% at the red end -> need es15 (91-98%).
# mama source core is fwhm~4px on finer pixels -> es11.
EXTRSIZE = {'G230LB': 7, 'G430L': 9, 'G750L': 15, 'G750M': 15, 'G430M': 9,
            'G140L': 11, 'G230L': 11, 'G140M': 11, 'G230M': 11, 'G230MB': 7}

# adaptive-widen clamps for the ccd gratings (default anchor -> up to the ceiling). from the
# enclosed-flux curves: g750l needs the room to reach the red-end plateau, blue gratings less so.
EXTRSIZE_CLAMP = {'G230LB': (7, 15), 'G430L': (9, 17), 'G750L': (15, 25), 'G750M': (15, 25),
                  'G430M': (9, 17), 'G230MB': (7, 15)}

ECHELLE = ('E140M', 'E230M', 'E140H', 'E230H')


def is_echelle(grating):
    return str(grating).upper() in ECHELLE


def extrsize_for(grating, detector='CCD'):
    return EXTRSIZE.get(str(grating).upper(), 7 if detector == 'CCD' else 11)


def trace_window(detector, grating, crpix2_0=None, hw=18):
    # spatial row window (0-indexed numpy row) to search for the SN trace.
    # when FITS header CRPIX2 is valid (already includes SHIFTA2 slit centering), restrict search to
    # crpix2_0 +- hw so calstis/finder can never jump to MAMA dark glow (row ~500) or off-slit galaxy knots,
    # while supporting non-standard POS TARG / E1 / aperture placements (e.g. SN1998S & SN1993J CRPIX2 ~ 655).
    if crpix2_0 is not None and np.isfinite(crpix2_0) and 5 <= crpix2_0 < 1019:
        return (max(5, int(round(crpix2_0 - hw))), min(1019, int(round(crpix2_0 + hw))))
    g = str(grating or '').upper()
    if detector == 'CCD':
        return (100, 1000)
    if g in ('G140L', 'G140M'):
        return (320, 470)
    return (430, 590)


def _mama_good_cols(nx, grating=None, w_col=None):
    # mask full-slit geocoronal H I Lya (1215.67 A) and O I 1304 A airglow stripes + detector edges
    # before collapsing MAMA 2D frames along dispersion.
    good = np.ones(nx, dtype=bool)
    good[:25] = False
    good[max(0, nx - 25):] = False
    g = str(grating or '').upper()
    if w_col is not None and len(w_col) == nx and g in ('G140L', 'G140M'):
        good &= ~((w_col >= 1206.0) & (w_col <= 1224.0))
        good &= ~((w_col >= 1296.0) & (w_col <= 1312.0))
    elif g == 'G140L' and nx == 1024:
        good[135:205] = False
        good[285:345] = False
    return good


def adaptive_extrsize(sci, center, grating, detector, target=0.98, flags=None):
    # hybrid: per-grating default is the floor; for a cleanly-detected ccd trace, widen to enclose
    # `target` of the cross-dispersion flux, clamped per grating. mama/other gratings stay fixed
    # (airglow pedestal makes the enclosed curve meaningless). falls back to default on any finder flag.
    g = str(grating).upper()
    default = extrsize_for(g, detector)
    bad = {'finder_fail', 'extended_host', 'low_detect'}
    if detector != 'CCD' or g not in EXTRSIZE_CLAMP or (flags and bad & set(flags)):
        return default, 'fixed'
    prof = np.nanmedian(sci[:, 300:800], axis=1)
    sub = np.clip(prof - np.nanmedian(prof), 0, None)
    c = int(round(center)); win = 30
    tot = sub[c - win:c + win + 1].sum()
    if tot <= 0:
        return default, 'fixed(no_flux)'
    hw = next((h for h in range(1, win) if sub[c - h:c + h + 1].sum() / tot >= target), win)
    lo, hi = EXTRSIZE_CLAMP[g]
    es = int(np.clip(max(2 * hw + 1, default), lo, hi))
    return es, ('adaptive_clamphi' if es == hi and 2 * hw + 1 > hi else f'adaptive_es{es}@{target:.2f}')


def find_trace(sci, detector='CCD', extrsize=None, refcol=512, step=40, grating=None, crpix2_0=None, w_col=None):
    # per-band track the trace across dispersion, fit a deg-2 tilt, report 0-indexed a2center at col 512.
    # ccd: median a 300-800 col band (drops warm cols). mama: sum airglow-masked cols (fuv flux is line-only).
    ny, nx = sci.shape
    extrsize = extrsize or (7 if detector == 'CCD' else 11)
    mcols = _mama_good_cols(nx, grating=grating, w_col=w_col) if detector != 'CCD' else None
    coarse = (np.nanmedian(sci[:, 300:800], axis=1) if detector == 'CCD'
              else np.nansum(sci[:, mcols], axis=1))
    slo, shi = trace_window(detector, grating, crpix2_0=crpix2_0)
    shi = min(shi, ny)
    c0 = int(np.argmax(coarse[slo:shi]) + slo)
    # estimate local background/scatter inside [slo-25, shi+25] around the aperture rather than across the whole chip
    blo, bhi = max(5, slo - 25), min(ny - 5, shi + 25)
    c_loc = coarse[blo:bhi]
    bg = np.nanmedian(c_loc)
    q80 = np.nanpercentile(c_loc, 80)
    sd = 1.4826 * np.nanmedian(np.abs(c_loc[c_loc <= q80] - np.nanmedian(c_loc[c_loc <= q80]))) if (c_loc <= q80).sum() > 5 else np.nanstd(c_loc)
    detect = (coarse[c0] - bg) / (sd + 1e-9)
    flags = []
    if crpix2_0 is not None and np.isfinite(crpix2_0) and detect < 4.0:
        # faint/undetected continuum trace: anchor directly at nominal slit center CRPIX2
        c0 = int(np.clip(round(crpix2_0), 5, ny - 6))
        curve = np.full(nx, float(crpix2_0))
        bx = []
        flags.append('crpix2_anchor')
    else:
        bx, bc = [], []
        for x0 in range(step, nx - step, step):
            if detector == 'CCD':
                sub = np.nanmedian(sci[:, x0 - step // 2:x0 + step // 2], axis=1)
            else:
                bmask = np.zeros(nx, dtype=bool)
                bmask[x0 - step // 2:x0 + step // 2] = True
                bmask &= mcols
                if bmask.sum() < 5:
                    continue
                sub = np.nansum(sci[:, bmask], axis=1)
            lo, hi = max(slo, c0 - 12), min(shi, c0 + 13)
            if hi <= lo:
                continue
            p = int(np.argmax(sub[lo:hi]) + lo)
            sub_loc = sub[blo:bhi]
            if (sub[p] - np.nanmedian(sub_loc)) > 3.5 * (1.4826 * np.nanmedian(np.abs(sub_loc - np.nanmedian(sub_loc))) + 1e-9):
                bx.append(x0); bc.append(p)
        if len(bx) >= 4:
            coef = np.polyfit(bx, bc, 2)
            curve = np.polyval(coef, np.arange(nx))
        else:
            curve = np.full(nx, float(c0))
    if refcol >= nx:
        refcol = (nx - 1) // 2
    a2center = float(curve[refcol])
    sub = np.clip(coarse - bg, 0, None); win = 25
    wlo, whi = max(0, c0 - win), min(ny, c0 + win + 1)
    tot = sub[wlo:whi].sum()
    elo, ehi = max(0, c0 - extrsize // 2), min(ny, c0 + extrsize // 2 + 1)
    encl = sub[elo:ehi].sum() / tot if tot > 0 else 0.0
    cc = np.cumsum(sub[wlo:whi]) / tot if tot > 0 else np.zeros(whi - wlo)
    rows = np.arange(wlo, whi)
    hw90 = (rows[min(len(rows)-1, np.searchsorted(cc, 0.95))] - rows[min(len(rows)-1, np.searchsorted(cc, 0.05))]) / 2 if tot > 0 and len(rows) > 1 else np.nan
    if detector == 'MAMA' and detect < 4.5: flags.append('low_detect')
    if detector == 'CCD' and encl < 0.5 and 'crpix2_anchor' not in flags: flags.append('finder_fail')
    if hw90 > 6 and detector == 'CCD':      flags.append('extended_host')
    return {'a2center': round(float(a2center), 2), 'curve': curve, 'nbands': len(bx),
            'detect': round(float(detect), 1), 'encl': round(float(encl), 3),
            'hw90': round(float(hw90), 1) if not np.isnan(hw90) else np.nan, 'flags': flags}


def adaptive_bg(sci, center, extrsize, size=10, gap=8, reach=40):
    # close straddling, just outside the aperture (matches the +-14 we liked on 2024iss).
    # nudges out only if the close window is contaminated (host edge, nearby source).
    prof = np.nanmedian(sci[:, 300:800], axis=1)
    floor = np.nanpercentile(prof, 20)
    scat = np.nanstd(prof[prof < np.nanpercentile(prof, 80)])
    base = extrsize // 2 + gap
    def side(sign):
        for off in range(base, reach):
            c = center + sign * off
            if c - size // 2 < 0 or c + size // 2 > len(prof) - 1:
                continue
            lvl = np.nanmedian(prof[c - size // 2:c + size // 2 + 1])
            if lvl < floor + 3 * scat:
                return c
        return center + sign * base
    return side(-1), side(+1)


def draw_extraction(sci, res, detector='CCD', extrsize=None, title='', save=None, a2_used_0=None, extra_flags=None, grating=None, w_col=None):
    # curved trace + ACTUAL extracted aperture + bg on the 2d, plus the ref-col spatial profile. saves as png.
    extrsize = extrsize or (7 if detector == 'CCD' else 11)
    a2_fnd = res['a2center']
    a2 = float(a2_used_0) if (a2_used_0 is not None and np.isfinite(a2_used_0)) else a2_fnd
    curve = res['curve'] + (a2 - a2_fnd)
    ny, nx = sci.shape; xs = np.arange(nx)
    b1, b2 = adaptive_bg(sci, int(round(a2)), extrsize)
    o1, o2 = b1 - int(round(a2)), b2 - int(round(a2))
    fig, axes = plt.subplots(1, 2, figsize=(15, 5), gridspec_kw={'width_ratios': [3, 1]})
    vlo, vhi = np.nanpercentile(sci, [5, 98])
    axes[0].imshow(sci, origin='lower', aspect='auto', vmin=vlo, vmax=vhi, cmap='gray')
    axes[0].plot(xs, curve, color='crimson', lw=1.2, label=f'extracted (a2_1idx {a2+1.0:.1f})')
    axes[0].plot(xs, curve - extrsize / 2, color='crimson', lw=0.6, ls='--')
    axes[0].plot(xs, curve + extrsize / 2, color='crimson', lw=0.6, ls='--')
    if abs(a2 - a2_fnd) > 1.5:
        axes[0].plot(xs, res['curve'], color='deepskyblue', lw=0.9, ls=':', label=f'finder ({a2_fnd+1.0:.1f})')
    for off, c, lab in [(o1, 'orange', f'bg1 ({o1:+d})'), (o2, 'gold', f'bg2 ({o2:+d})')]:
        axes[0].plot(xs, curve + off - 5, color=c, lw=0.6)
        axes[0].plot(xs, curve + off + 5, color=c, lw=0.6, label=lab)
    axes[0].set_ylim(max(0, a2 - 45), min(ny, a2 + 45)); axes[0].set_xlim(0, nx)
    axes[0].set_xlabel('column'); axes[0].set_ylabel('row (0-indexed)')
    axes[0].legend(fontsize=8, loc='upper right', frameon=True, facecolor='white', framealpha=0.82)
    all_fl = list(dict.fromkeys(list(res['flags']) + (list(extra_flags) if extra_flags else [])))
    flagtxt = (' FLAGS: ' + ','.join(all_fl)) if all_fl else ''
    axes[0].set_title(f'{title}  detect {res["detect"]}{flagtxt}', fontsize=9)
    shifts = np.round(a2 - curve).astype(int)
    rect = np.empty_like(sci)
    for j in range(nx):
        rect[:, j] = np.roll(sci[:, j], shifts[j])
    mcols = _mama_good_cols(nx, grating=grating, w_col=w_col) if detector != 'CCD' else None
    prof = np.nanmedian(rect[:, 300:800], axis=1) if detector == 'CCD' else np.nansum(rect[:, mcols], axis=1)
    axes[1].plot(prof, np.arange(len(prof)), 'k', lw=0.7)
    axes[1].axhspan(a2 - extrsize / 2, a2 + extrsize / 2, color='crimson', alpha=0.2)
    axes[1].axhspan(a2 + o1 - 5, a2 + o1 + 5, color='orange', alpha=0.2)
    axes[1].axhspan(a2 + o2 - 5, a2 + o2 + 5, color='gold', alpha=0.2)
    axes[1].set_ylim(max(0, a2 - 45), min(ny, a2 + 45)); axes[1].set_xlabel('counts'); axes[1].set_title('profile', fontsize=9)
    plt.tight_layout()
    if save:
        os.makedirs(os.path.dirname(save), exist_ok=True)
        plt.savefig(save, dpi=90, bbox_inches='tight')
    plt.close(fig)
    return (o1, o2)


# STIS CCD DQ bit for cosmic-ray rejection: bit 256 = "rejected during image combination (ocrreject)".
# This is in SDQFLAGS=31743 so calstis x1d skips these pixels during extraction.
# Our analysis code also drops dq & 256 != 0.
_STIS_CR_DQ_BIT = 256


def lacosmic_flt(flt_path, out_path, sigclip=4.5, objlim=15.0, niter=4):
    """
    run LA-Cosmic on a STIS CCD _flt.fits; write _lacr.fits with CRs OR'd into DQ as bit 256.
    returns (n_cr_flagged, out_path).
    only called for CRSPLIT=1 CCD frames where ocrreject never ran -- the _crj.fits preferred path
    already handles CRSPLIT>1.
    objlim=15 (not the imaging default 5) because spectral-trace features have real sharp Laplacians
    and the default would massively over-flag the extracted region.
    """
    import astroscrappy
    from scipy.ndimage import median_filter

    with fits.open(flt_path) as h:
        hdr0  = h[0].header
        sci   = h[1].data.astype(float)
        dq    = h[3].data.copy() if len(h) > 3 else np.zeros(sci.shape, dtype=np.int16)

        gain    = float(hdr0.get('CCDGAIN',  1.0))
        rdnoise = float(hdr0.get('READNSE',  3.5))
        sat     = float(hdr0.get('SATURATE', 99999.0))

    # pass ALL pre-existing DQ flags as inmask so LA-Cosmic ignores them entirely.
    # this is critical: bit 16 (hot pixels) look like 1-px spikes and cause massive over-flagging
    # if not excluded up front. fill their values with local median for the Laplacian computation.
    from scipy.ndimage import median_filter
    pre_mask = (dq != 0)
    sci_in = sci.copy()
    if pre_mask.any():
        sci_in[pre_mask] = median_filter(sci, size=5)[pre_mask]

    crmask, _ = astroscrappy.detect_cosmics(
        sci_in, inmask=pre_mask,
        gain=gain, readnoise=rdnoise,
        sigclip=sigclip, objlim=objlim,
        satlevel=sat, niter=niter,
        cleantype='medmask', verbose=False,
    )

    ncr = int(crmask.sum())

    # write a new file with updated DQ; don't touch the original MAST frame
    with fits.open(flt_path) as hdul_out:
        hdul_out[3].data = (dq | (crmask.astype(np.uint16) * _STIS_CR_DQ_BIT)).astype(dq.dtype)
        hdul_out.writeto(out_path, overwrite=True)

    return ncr, out_path
