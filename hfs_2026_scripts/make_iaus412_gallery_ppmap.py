"""N(H2) copy of the IAUS 412 opening gallery (slide 2-iaus412-gallery of hfs_extreme_2026.html), 2026-12-01.
Adam: "Make a copy of 2-iaus412-gallery that uses column density instead of 250um emission.  We have all the PPMAP maps
on /orange/adamginsburg/galactic_plane_surveys/PPMAP_Results/".

Same 21 panels, 10 pc fields, 7 x 3 wide layout (distance increasing upward) and labels as make_iaus412_gallery.py
(imported from it).  The image is PPMAP N(H2) instead of SPIRE 250 um:
- Source: Marsh+ 2017 (MNRAS 471, 2730), PPMAP applied to the Hi-GAL tiles; integrated line-of-sight N(H2) at 12" resolution.
- Cut-outs come from ppmap_gallery_cutouts.py (run on HiPerGator), on the same 330 x 330 ICRS grids as the 250 um panels.
- Coverage: PPMAP covers only the Hi-GAL strip (|b| <~ 1 deg, following the warp in the outer Galaxy).  Taurus, Musca,
  Orion A, Serpens South, IC 5146 and Mon R2 lie off it and are drawn as gray "no PPMAP" panels; Rosette is 35% covered.
  Cep A at b = 2.1 deg is 96% covered.
- One tile per panel (TILE), no cross-tile filling.  Neighbouring tiles overlap by ~0.15 deg and can disagree badly near
  saturated cores.  W51 sits in the l048/l050 overlap.  The two tiles agree to ~10% away from the core, but at W51 Main/IRS2
  l050 gives 5-8x less N(H2).  Against ATLASGAL 870 um converted to N(H2) at each tile's own PPMAP temperature
  (kappa_870 = 0.0185 cm^2/g of gas, Schuller+ 2009), l048 / ATLASGAL = 0.5-1.3 in the bright gas, while l050 / ATLASGAL = 0.11.
  So the panel uses l048.  Elsewhere the panel's centre lies well inside a single tile.
- Saturated cores: Hi-GAL saturates there, so PPMAP has holes (W51 9%, W49A 12%, Sgr B2 6%, W43-MM1 2%, W33 1% of the panel;
  small ones in DR21 and G328).  Every NaN region that does not touch the panel edge counts as a saturated core here, as do edge-touching ones with a bright
  rim (make_iaus412_gallery.prep(); e.g. at W49A's west edge).  The 250 um
  rule (a rim brighter than the 95th percentile) misses W43-MM1 and W33.  Inside ATLASGAL each hole is filled as in
  make_iaus412_gallery.infill(): ATLASGAL 870 um x the N(H2)/S870 ratio on the hole's 2-px rim, extended harmonically inward.
  Near the hole, PPMAP / ATLASGAL-N(H2) is flat for W51, W49A, Sgr B2, G328 and W43-MM1 (0.75-2).  Around W33 PPMAP is depressed
  by 3-6x out to ~10-20 px (a ring artifact), so for W33 the hole is first grown by GROW px.  This is an extrapolation, not a measurement.  The cores are warmer than
  the rims, so N/S870 is lower there and the filled peaks are probably overestimates [check].  Holes outside ATLASGAL
  (DR21, l > 60) get the panel maximum.
- Stretch:
  - builds 1-2: per-panel asinh, as in the 250 um gallery;
  - builds 3-4: one log scale from 1e21 to 3e24 cm^-2;
  - build 4: every panel smoothed to PPMAP's 12" at W49A's 11.1 kpc, i.e. 0.65 pc.

Usage:  python make_iaus412_gallery_ppmap.py PPMAP_CUTOUT_DIR ATLASGAL_CACHE_DIR OUT.png [authors|regions|common|w49res]
  PPMAP_CUTOUT_DIR holds <panel>_ppmap_cdens_<tile>.fits.
  ATLASGAL_CACHE_DIR is make_iaus412_gallery.py's cache: <panel>_atlasgal870.fits, fetched with its fetch() when missing.
Writes only OUT.png (and ATLASGAL cut-outs into the cache).
"""
import os, sys, importlib.util
import numpy as np
from scipy import ndimage as ndi
from astropy.io import fits
from astropy.coordinates import SkyCoord
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
BGC = os.environ.get('HFS_BG', 'black')   # (2026-12-01) figure canvas: black deck (Adam: "uniformly have black background"); HFS_BG=white = the 11-28 version
assert BGC in ('black', 'white'), BGC
CBINK = '#333333' if BGC == 'white' else '#dddddd'   # colour-bar ticks and labels

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('gal250', os.path.join(HERE, 'make_iaus412_gallery.py'))
g = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(g)
TALKS, FOV_PC, NPIX = g.TALKS, g.FOV_PC, g.NPIX

BEAM = 12.0                               # arcsec, PPMAP resolution
TILE = {'W51': 'l048'}                    # see the docstring; other panels: the tile with the most pixels in the field
GROW = {'W33': 25}                       # px added around the hole before the rim is measured (see the docstring)
ATLASGAL = lambda l, b: (l <= 60 or l >= 280) and abs(b) <= 1.5   # ATLASGAL footprint (approximately)
VMIN, VMAX = 1e21, 3e24                   # cm^-2, builds 3-4
FWHM_COMMON = BEAM / 206264.8 * 11.1e3    # pc: 12" at W49A (11.1 kpc) = 0.646 pc


def panel_file(d, name):
    base = os.path.basename(g.fname('', name))[:-5]
    tiles = sorted(f for f in os.listdir(d) if f.startswith(base + '_ppmap_cdens_l'))
    if not tiles:
        return None, None
    if name in TILE:
        t = TILE[name]
    else:
        t = max(tiles, key=lambda f: np.isfinite(fits.getdata(os.path.join(d, f))).sum())[-9:-5]
    return os.path.join(d, f'{base}_ppmap_cdens_{t}.fits'), t


def interior_holes(im):
    bad = ~np.isfinite(im)
    lab, n = ndi.label(bad)
    edge = set(np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])) - {0}
    return bad & ~np.isin(lab, list(edge))


def infill_mask(im, s870, sat, edge=2, feather=3, niter=6000):
    """make_iaus412_gallery.infill() with the hole mask given (instead of its bright-rim test).
    ATLASGAL pixels that are NaN, <= 0 or < 10% of their 5 x 5 median (a few blanked pixels near W33 Main) are replaced by
    the local average of the valid ones (Gaussian, sigma 2 px)."""
    im = im.astype(float).copy()
    s870 = s870.astype(float).copy()
    with np.errstate(invalid='ignore'):
        good = np.isfinite(s870) & (s870 > 0)
        good &= s870 > 0.1 * ndi.median_filter(np.where(good, s870, 0), 5)
    num = ndi.gaussian_filter(np.where(good, s870, 0), 2); den = ndi.gaussian_filter(good.astype(float), 2)
    s870[~good] = (num / np.where(den > 0, den, np.nan))[~good]
    bad = ~np.isfinite(im)
    dist = ndi.distance_transform_edt(~sat)
    rim = (dist > 0) & (dist <= edge) & np.isfinite(im) & np.isfinite(s870) & (s870 > 0)
    lr = np.zeros_like(im); lr[rim] = np.log10(im[rim] / s870[rim])
    w = rim.astype(float)
    f = ndi.gaussian_filter(lr, 15) / np.maximum(ndi.gaussian_filter(w, 15), 1e-9)
    f[rim] = lr[rim]
    k = np.array([[0, .25, 0], [.25, 0, .25], [0, .25, 0]])
    for _ in range(niter):
        f = np.where(sat, ndi.convolve(f, k, mode='nearest'), f)
    with np.errstate(invalid='ignore'):
        fill = s870 * 10 ** f
    ok = np.isfinite(fill) & (fill > 0)
    fill = np.where(ok, fill, np.nanmax(im))
    wgt = np.clip(1 - dist / feather, 0, 1)
    out = np.where(sat, fill, np.where((wgt > 0) & ~bad, wgt * fill + (1 - wgt) * im, im))
    out[bad & ~sat] = np.nan
    return out, 10 ** np.percentile(lr[rim], [16, 50, 84])


def smooth_to_common(im, d, pcpx):
    k2 = FWHM_COMMON**2 - (BEAM / 206264.8 * d * 1e3)**2
    if k2 <= 0:
        return im
    sig = np.sqrt(k2) / 2.3548 / pcpx
    w = np.isfinite(im).astype(float)
    num = ndi.gaussian_filter(np.where(w > 0, im, 0.0), sig, mode='constant')
    den = ndi.gaussian_filter(w, sig, mode='constant')
    out = num / np.where(den > 0, den, np.nan)
    out[w == 0] = np.nan
    return out


def common(im):
    with np.errstate(invalid='ignore', divide='ignore'):
        x = (np.log10(np.clip(im, VMIN, None)) - np.log10(VMIN)) / (np.log10(VMAX) - np.log10(VMIN))
    return np.clip(x, 0, 1)


def main(ppdir, cache, out, mode='authors'):
    labels, scale, smooth = g.MODES[mode]
    gap, ncol, nrow, X0, W, H = 8, 7, 3, 10, 2472, 1236      # the wide (2:1) layout of make_iaus412_gallery.py
    T = TALKS
    cells = [(nrow - 1 - i // ncol, i % ncol) for i in range(len(T))]
    GW, GH = ncol * NPIX + (ncol - 1) * gap, nrow * NPIX + (nrow - 1) * gap
    dpi = 100
    fig = plt.figure(figsize=(W / dpi, H / dpi), dpi=dpi, facecolor=BGC)
    cmap = plt.get_cmap('inferno').copy()
    cmap.set_bad('#555555')
    pcpx = FOV_PC / NPIX
    for i, (name, pos, d, pres, nums, dref) in enumerate(T):
        r, c = cells[i]
        ax = fig.add_axes([(X0 + c * (NPIX + gap)) / W, 1 - ((r + 1) * NPIX + r * gap) / H, NPIX / W, NPIX / H])
        gal = SkyCoord(pos, frame='icrs').galactic
        fn, tile = panel_file(ppdir, name)
        if fn is None:
            ax.imshow(np.full((NPIX, NPIX), np.nan), origin='lower', cmap=cmap)
            ax.text(NPIX / 2, NPIX / 2 - 20, f'no PPMAP\n(off the Hi-GAL strip,\nb = {gal.b.deg:+.1f}°)', color='#dddddd',
                    fontsize=17, ha='center', va='center', linespacing=1.3)
            print(f'  {name}: no PPMAP coverage (b = {gal.b.deg:+.2f})')
        else:
            raw = fits.getdata(fn).astype(float)
            im, sat = g.prep(raw)
            old = None
            hole = interior_holes(raw) | sat
            if hole.any() and ATLASGAL(gal.l.deg, gal.b.deg):
                old = im
                if name in GROW:
                    hole = ndi.binary_dilation(hole, iterations=GROW[name]) & (hole | np.isfinite(raw))
                s870 = fits.getdata(g.fetch(cache, name, pos, d, hips=g.HIPS_870)).astype(float)
                im, rr = infill_mask(raw, s870, hole)
                sat = hole
                print(f'  {name} ({tile}): infilled {sat.sum()} px ({sat.mean():.3f}) from ATLASGAL; rim N/S870 = {rr[1]:.3g} '
                      f'({rr[0]:.3g}-{rr[2]:.3g}) cm^-2 per Jy/beam; peak {np.nanmax(im[sat]):.3g} (unfilled max {np.nanmax(raw):.3g})')
            else:
                print(f'  {name} ({tile}): coverage {np.isfinite(raw).mean():.3f}, holes filled with the max: {sat.sum()} px; '
                      f'max {np.nanmax(raw):.3g}')
            if smooth:
                im = smooth_to_common(im, d, pcpx)
            disp = g.stretch(im, knee_of=old) if scale == 'panel' else common(im)
            ax.imshow(disp, origin='lower', cmap=cmap, vmin=0, vmax=1, interpolation='lanczos')
        ax.set_xlim(-0.5, NPIX - 0.5); ax.set_ylim(-0.5, NPIX - 0.5)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        box = dict(fc='black', ec='none', alpha=0.55, pad=2.5)
        ax.text(9, NPIX - 9, name, color='white', fontsize=20, fontweight='bold', ha='left', va='top', bbox=box)
        dtxt = f'{d * 1e3:.0f} pc' if d < 1 else f'{d:g} kpc'
        ax.text(9, NPIX - 50, dtxt, color='white', fontsize=18, ha='left', va='top', bbox=box)
        if labels == 'authors' and pres:
            who = pres.replace('; ', ', ')
            y0 = 58 if i == 0 else 9
            kw = dict(color='white', fontsize=15, ha='left', va='bottom', bbox=box,
                      fontstyle='italic' if who == 'this talk' else 'normal')
            t = ax.text(9, y0, who, **kw)
            fig.canvas.draw()
            if t.get_window_extent().width > NPIX - 9 - 50 and ', ' in who:
                t.remove()
                names = who.split(', ')
                k = (len(names) + 1) // 2
                ax.text(9, y0, ', '.join(names[:k]) + ',\n' + ', '.join(names[k:]), **kw)
        rb = (FWHM_COMMON if smooth else BEAM / 206264.8 * d * 1e3) / 2 / pcpx
        if fn is not None and rb >= 2:
            ax.add_patch(plt.Circle((NPIX - 14 - rb, 14 + rb), rb, fc='none', ec='white', lw=1.6))
        if i == 0:
            L = 5 / pcpx
            ax.plot([12, 12 + L], [18, 18], color='white', lw=3, solid_capstyle='butt')
            ax.text(12 + L / 2, 25, '5 pc', color='white', fontsize=16, ha='center', va='bottom', fontweight='bold')
    if scale == 'common':
        from matplotlib.cm import ScalarMappable
        from matplotlib.colors import LogNorm
        cax = fig.add_axes([(X0 + GW + 16) / W, 1 - 0.92 * GH / H, 22 / W, 0.80 * GH / H])
        cb = fig.colorbar(ScalarMappable(norm=LogNorm(VMIN, VMAX), cmap=plt.get_cmap('inferno')), cax=cax, extend='max',
                          extendfrac=0.03)
        cb.set_ticks([1e21, 1e22, 1e23, 1e24])
        cb.set_ticklabels(['10$^{21}$', '10$^{22}$', '10$^{23}$', '10$^{24}$'])
        cb.ax.tick_params(labelsize=15, length=5, colors=CBINK)
        cb.outline.set_visible(False)
        fig.text((X0 + GW + 8) / W, 1 - 0.945 * GH / H, 'cm$^{-2}$', fontsize=14, color=CBINK, ha='left', va='top')
        fig.text((X0 + GW + 8) / W, 1 - 0.095 * GH / H, 'N(H$_2$)', fontsize=14, color=CBINK, ha='left', va='bottom')
    fig.savefig(out, dpi=dpi, facecolor=BGC)
    print('wrote', out, W, H, mode)


if __name__ == '__main__':
    main(*sys.argv[1:4], *(sys.argv[4:5] or ['authors']))
