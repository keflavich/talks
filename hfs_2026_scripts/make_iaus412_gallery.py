"""Bonus-slide gallery for hfs_extreme_2026.html: every filament / hub-filament system named in the
IAUS 412 abstract booklets, each shown on the same 10 pc x 10 pc field (north up, east left).

Image: Herschel SPIRE 250 um from the ESA HiPS (ESAVO/P/HERSCHEL/SPIRE-250, all public archive maps:
HGBS, HOBYS, Hi-GAL ...), cut out with the CDS hips2fits service.  Beam 18.1 arcsec (drawn as a circle).
Stretch: builds 1-2 asinh per panel (each panel normalised to its own 1st-99.9th percentile); builds 3-4 one
log scale.  Canvas 1792 x 1344 (4:3) so it fills a 1024 x 768 slide.
Saturated cores (NaN holes whose rim is brighter than the panel's 95th percentile: W51, W49A, W33 Main, G328)
are filled with the panel maximum and smoothed at the edge; other NaNs are missing coverage and are left gray.
(2026-11-30) Adam: "2-iaus412-gallery has crappy contrast in the center of W51 and W49 ... infill the saturated region
using, e.g., the ATLASGAL or SCUBA data - just some rough scaling to extrapolate inward so the structure isn't lost."
For the panels in INFILL (W51, W49A, W33, G328; all inside ATLASGAL) the holes are now filled with ATLASGAL 870 um
(CDS/P/ATLASGAL HiPS, same hips2fits grid; 19.2" beam vs SPIRE's 18.1", so no smoothing; the HiPS agrees with the
ATLASGAL 49.5 tile to 0.1% in the median, peak 3% lower) times a 250/870 ratio: log(S250/S870) measured on the
hole's 2-px rim and solved harmonically (Laplace) inward, so the fill meets the 250 um map continuously; 3-px feather.
Rim ratios 2500-6300 MJy/sr per Jy/beam.  This is an extrapolation, not a measurement: the cores are warmer than the
rim, so their real 250/870 ratio is higher and the filled peaks (~0.6-1.9e5 MJy/sr) are underestimates [check].
The per-panel asinh (builds 1-2) of an infilled panel keeps its old linear-to-log knee (a = 12 x the new / old data
range), so the filaments look as before and the core uses the headroom above; other panels are unchanged.

Usage:  python make_iaus412_gallery.py CACHE_DIR OUT.png [authors|regions|common|w49res]
  authors - per-panel stretch; region name + distance, and the IAUS 412 speakers on each (build 1)
  regions - the same without the speakers (build 2)
  common  - one log scale for every panel, 10 - 3e5 MJy/sr, colorbar; region name + distance (build 3)
  w49res  - common scale, every panel smoothed to the W49A beam: 18.1" at 11.1 kpc = 0.97 pc (build 4)
(2026-11-28: region names and distances on every build, speakers on build 1 only.)
Layout (optional 4th argument):
  grid - 5 x 4 on a 1792 x 1344 canvas (4:3 deck), the 20 IAUS 412 regions (default; the original builds)
  wide - 7 x 3 on a 2472 x 1236 canvas, shown at 1536 x 768 (2:1 deck for the Mysuru LED wall), all 21 panels incl.
         Mon R2.  Distance increases UPWARD (bottom row = nearest seven, top row = farthest seven, each row left to right),
         because the audience's heads hide the lower part of the screen.  Same 330 px panels at a 338 px pitch from x = 10
         as hfs_2026_scripts/retile_iaus412_gallery_wide.py (PR #1), but rendered natively; prints every panel's slide box.
Writes only OUT.png and FITS files in CACHE_DIR.

(2026-11-30) Mon R2 added (Adam: "add Mon R2 to the opening grid slide.  bit.ly/pokhrel2020 has the Herschel data").  No
IAUS 412 abstract names it, so it has no speaker on build 1.  Its panel is reprojected from the Pokhrel+ 2020 (ApJ 896, 60)
SPIRE 250 um map, MonR2/monr2_250um_ccplanck.fits in their data release (bit.ly/pokhrel2020 -> Google Drive; HIPE reduction
from Level 1, Planck-calibrated zero point); give its path in the environment variable POKHREL_MONR2_250 the first time
(the 330 px cut-out is then cached in CACHE_DIR like the others).  Distance 860 +- 31 pc (Pokhrel+ 2020, Gaia DR2).
The ESA HiPS covers Mon R2 too: on this grid, Pokhrel = 0.998 x HiPS + 23 MJy/sr, i.e. the same map with a higher zero
point, which lifts only the faint end on the common-scale builds (median 87 -> 110 MJy/sr).

(2026-12-01) Adam: "remove 'streamer' from the IC 5146 name and 'hub' from g148.  Recenter s284 and remove (NW rim)".
Panel names are now 'IC 5146', 'G148.24+0.41' and 'Sh 2-284' (the names are also the cut-out cache keys: copy
IC_5146_Streamer.fits -> IC_5146.fits etc. to avoid a refetch).  Sh 2-284 moved from 06h45m16s +00d20m00s, which showed
mostly the H II region's cavity with the bright rim clump at the top edge, to 06h45m16s +00d23m50s: the brightness-weighted
centroid of the brightest 10% of 250 um emission within 6' (SPIRE HiPS), so the 2.9e3 MJy/sr clump at 06h45m16.2s +00d22m26s
and the one at 06h45m14.7s +00d25m17s are both in the field.  SIMBAD: Sh 2-284 06h45m28s +00d17.8m, its exciting cluster
Dolidze 25 06h45m06s +00d18.0m (both south of the field centre).

(2026-12-03) G328.307+0.423 (Maity, T10) was centred on the wrong ATOMS clump: 15h55m48.84s -52d43m06.2s at 2.65 kpc is
IRAS 15520-5234 = G328.81+0.63 (v_lsr -41.3 km/s), the next row of the ATOMS table (Liu+ 2020, 2020MNRAS.496.2790L).
G328.307+0.423 is IRAS 15502-5302 (Garay+ 2010), v_lsr -91.4 km/s (ATOMS) / -93.6 (HyGAL), matching the abstract's systemic
-93.53 km/s, at 5.8 kpc (Urquhart+ 2018, near kinematic distance; HyGAL, Jacob+ 2022: 5.8 kpc).  Now centred on the ATOMS
pointing 15h54m06.43s -53d11m38.4s (the Hi-GAL 250 um peak is 2" away) at 5.8 kpc.  Adam: "do the smaller fix": it keeps its
slot in TALKS (the wide layout follows the list order, not the distance), so it is now out of distance order in the middle row.

Regions (2026-11-27), from the IAUS 412 "Talk Abstracts Booklet" and "Posters Booklet"
(https://aries.res.in/iaus412-hfs2026/programme.html).  Distances: from the abstract when it gives one,
otherwise the paper the abstract builds on (last column of TALKS).
"""
import os, sys, urllib.parse, urllib.request
import numpy as np
from scipy import ndimage as ndi
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
BGC = os.environ.get('HFS_BG', 'black')   # (2026-12-01) figure canvas: black deck (Adam: "uniformly have black background"); HFS_BG=white = the 11-28 version
assert BGC in ('black', 'white'), BGC
CBINK = '#333333' if BGC == 'white' else '#dddddd'   # colour-bar ticks and labels

FOV_PC = 10.0
NPIX = 330           # per panel in the output PNG (shown at ~165 px on the slide)
BEAM = 18.1          # arcsec, SPIRE 250 um

# name, centre, distance [kpc], presenters, booklet abstract numbers, distance reference
TALKS = [
    ('Taurus B211/B213', '04h19m10s +27d30m00s', 0.14, 'Khanna', 'T51', 'Gould Belt standard'),
    ('Musca', '12h28m00s -71d30m00s', 0.14, 'Khanna', 'T51', 'Gould Belt standard'),
    ('Orion A ISF', '05h35m20s -05d15m00s', 0.40, 'Mallick; Puravankara', 'T20, T47', 'Kounkel+ 2017 (~390-410 pc)'),
    ('Serpens South', '18h30m03s -02d02m00s', 0.436, 'Moharana; Caza; Karam', 'T6, T7, T38', 'Ortiz-Leon+ 2017'),
    ('IC 5146', '21h46m30s +47d34m00s', 0.60, 'Kauffmann', 'T32', 'Wang+ 2020; Dewangan+ 2023'),
    ('Cepheus A', '22h56m18s +62d01m49s', 0.70, 'Panigrahy; Chakali', 'T29, T49', 'Moscadelli+ 2009'),
    ('Mon R2', '06h07m46.6s -06d23m09s', 0.86, '', '', 'Pokhrel+ 2020 (Gaia DR2, 860 +- 31 pc)'),   # (2026-11-30) not an IAUS 412 region; wide layout only
    ('NGC 2316', '06h59m41.7s -07d46m07s', 1.3, 'Sharma', 'T39', 'Sharma+ 2024'),
    ('DR21 ridge', '20h39m01s +42d22m00s', 1.4, 'Li; Chenatil; Kauffmann', 'T22, T32, T36', 'Rygl+ 2012'),
    ('Rosette', '06h34m37.7s +04d12m44s', 1.6, 'Kauffmann', 'T32', 'Schneider+ 2012 (HOBYS) [check: Gaia ~1.4]'),
    ('W33', '18h14m15s -17d54m00s', 2.4, 'Böhm; Dewangan; Chenatil', 'T25, T35, T36', 'Immer+ 2013'),
    ('S309 / Bochum 6', '07h31m52s -19d26m00s', 2.5, 'Aardra S', 'T46', 'Yadav & Sagar 2003 [check]'),
    ('G328.307+0.423', '15h54m06.43s -53d11m38.4s', 5.8, 'Maity', 'T10', 'ATOMS, Liu+ 2020 (I15502-5302); Urquhart+ 2018'),   # (2026-12-03) was I15520-5234, see the docstring
    ('G318.049+0.086', '14h53m42.81s -59d08m56.5s', 3.16, 'Gupta', 'T3', 'ATOMS, Liu+ 2020 (I14498-5856)'),
    ('G148.24+0.41', '03h56m15.7s +53d52m11s', 3.4, 'Rawat', 'T37', 'Rawat+ 2024'),
    ('Sh 2-284', '06h45m16s +00d23m50s', 3.8, 'Kaur', 'T34', 'Kaur abstract (3.8 kpc)'),   # (2026-12-01) recentred, see the docstring
    ('W51', '19h23m42s +14d30m50s', 5.4, 'this talk', 'T58', 'Sato+ 2010'),
    ('W43-MM1', '18h47m47.0s -01d54m26s', 5.5, 'Motte', 'T19', 'Zhang+ 2014'),
    ('Sgr B2', '17h47m20.4s -28d23m07s', 8.2, 'this talk', 'T58', 'GRAVITY 2019'),
    ('IRAS 19520+2759', '19h54m05.86s +28d07m40.6s', 9.0, 'Pandey', 'T26', 'Pandey+ 2025'),
    ('W49A', '19h10m15.7s +09d06m05s', 11.1, 'Kauffmann', 'T32', 'Zhang+ 2013'),
]

HIPS = 'ESAVO/P/HERSCHEL/SPIRE-250'
HIPS_870 = 'CDS/P/ATLASGAL'               # (2026-11-30) ATLASGAL 870 um, Jy/beam; for the saturated-core infill
INFILL = {'W51', 'W49A', 'W33', 'G328.307+0.423'}   # saturated in the SPIRE HiPS and covered by ATLASGAL
LOCAL = {'Mon R2': 'POKHREL_MONR2_250'}   # panel -> environment variable with the input map (reprojected, not from the HiPS)
WIDE_ONLY = {'Mon R2'}                    # the 5 x 4 grid has no free slot


def fname(cache, name):
    return os.path.join(cache, name.replace(' ', '_').replace('/', '-').replace('(', '').replace(')', '') + '.fits')


def fetch(cache, name, pos, d, hips=HIPS):
    fn = fname(cache, name)
    if hips != HIPS:
        fn = fn[:-5] + '_' + hips.split('/')[-1].lower() + '870.fits'
    if os.path.exists(fn):
        return fn
    c = SkyCoord(pos, frame='icrs')
    fov = np.degrees(FOV_PC / (d * 1e3))
    if name in LOCAL and hips == HIPS:   # same grid as a hips2fits cut-out (CRPIX = NPIX/2, CDELT = fov/NPIX), bilinear reprojection
        from astropy.wcs import WCS
        from reproject import reproject_interp
        src = os.environ.get(LOCAL[name])
        if not src:
            sys.exit(f'{name}: set {LOCAL[name]} to the input FITS file (see the docstring)')
        hdu = fits.open(src)['image']
        w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [c.ra.deg, c.dec.deg]
        w.wcs.crpix = [NPIX / 2] * 2; w.wcs.cdelt = [-fov / NPIX, fov / NPIX]
        im, _ = reproject_interp((hdu.data.astype(float), WCS(hdu.header)), w, shape_out=(NPIX, NPIX), order='bilinear')
        h = w.to_header(); h['BUNIT'] = 'MJy/sr'; h['HISTORY'] = 'reprojected from ' + os.path.basename(src)
        os.makedirs(cache, exist_ok=True)
        fits.writeto(fn, im, h)
        return fn
    q = urllib.parse.urlencode(dict(hips=hips, width=NPIX, height=NPIX, fov=fov, projection='TAN', coordsys='icrs',
                                    rotation_angle=0, ra=c.ra.deg, dec=c.dec.deg, format='fits'))
    r = urllib.request.Request('https://alasky.cds.unistra.fr/hips-image-services/hips2fits?' + q,
                               headers={'User-Agent': 'Mozilla/5.0 (research script)'})
    os.makedirs(cache, exist_ok=True)
    open(fn, 'wb').write(urllib.request.urlopen(r, timeout=180).read())
    return fn


def prep(im):
    """Return (image with saturated holes filled, mask of those holes).
    A NaN region counts as saturated when the median of its 3-px rim is above the panel's 95th percentile;
    it is filled with the panel maximum (a LOWER LIMIT) and the blocky HiPS outline is smoothed.
    Other NaNs are missing coverage and stay NaN (drawn gray)."""
    im = im.astype(float).copy()
    bad = ~np.isfinite(im)
    lab, n = ndi.label(bad)
    p95, mx = np.nanpercentile(im, 95), np.nanmax(im)
    sat = np.zeros_like(bad)
    for k in range(1, n + 1):
        reg = lab == k
        rim = ndi.binary_dilation(reg, iterations=3) & ~bad
        if rim.any() and np.median(im[rim]) > p95:
            sat |= reg
    im[sat] = mx
    if sat.any():
        near = ndi.binary_dilation(sat, iterations=6)
        tmp = np.where(np.isfinite(im), im, mx)
        im[near] = ndi.gaussian_filter(tmp, 3)[near]
    return im, sat


def infill(im, s870, edge=2, feather=3, niter=6000):
    """(2026-11-30) prep(), but the saturated holes are filled with ATLASGAL 870 um x a smoothly varying 250/870 ratio:
    log10(S250/S870) on the hole's rim (<= `edge` px outside) is extended inward as a harmonic function (Jacobi
    relaxation, Neumann at the panel edge), then a `feather`-px blend into the 250 um map outside the hole.
    Returns (image, hole mask, rim ratio 16/50/84 percentiles)."""
    im = im.astype(float).copy()
    bad = ~np.isfinite(im)
    _, sat = prep(im)
    dist = ndi.distance_transform_edt(~sat)
    rim = (dist > 0) & (dist <= edge) & np.isfinite(im) & np.isfinite(s870) & (s870 > 0)
    lr = np.zeros_like(im); lr[rim] = np.log10(im[rim] / s870[rim])
    w = rim.astype(float)
    f = ndi.gaussian_filter(lr, 15) / np.maximum(ndi.gaussian_filter(w, 15), 1e-9)   # starting guess
    f[rim] = lr[rim]
    k = np.array([[0, .25, 0], [.25, 0, .25], [0, .25, 0]])
    for _ in range(niter):
        f = np.where(sat, ndi.convolve(f, k, mode='nearest'), f)
    with np.errstate(invalid='ignore'):
        fill = s870 * 10 ** f
    ok = np.isfinite(fill) & (fill > 0)
    fill = np.where(ok, fill, np.nanmax(im))          # no 870 um: the old lower-limit fill
    wgt = np.clip(1 - dist / feather, 0, 1)
    out = np.where(sat, fill, np.where((wgt > 0) & ~bad, wgt * fill + (1 - wgt) * im, im))
    out[bad & ~sat] = np.nan
    return out, sat, 10 ** np.percentile(lr[rim], [16, 50, 84])


def stretch(im, a=12.0, knee_of=None):
    """Per-panel asinh stretch between the panel's own 1st and 99.9th percentiles (builds 1-2).
    knee_of: the max-filled version of an infilled panel; a is then scaled by the ratio of the data ranges, so the
    linear-to-log knee stays at the same MJy/sr as in the max-filled stretch (2026-11-30)."""
    v = im[np.isfinite(im)]
    lo, hi = np.percentile(v, [1, 99.9])
    if knee_of is not None:
        lo0, hi0 = np.percentile(knee_of[np.isfinite(knee_of)], [1, 99.9])
        a = a * (hi - lo) / (hi0 - lo0)
    x = np.clip((im - lo) / (hi - lo), 0, 1)
    return np.arcsinh(a * x) / np.arcsinh(a)


VMIN, VMAX = 10.0, 3e5      # common log scale, MJy/sr (builds 3-4)


def common(im):
    with np.errstate(invalid='ignore', divide='ignore'):
        x = (np.log10(np.clip(im, VMIN, None)) - np.log10(VMIN)) / (np.log10(VMAX) - np.log10(VMIN))
    return np.clip(x, 0, 1)


FWHM_COMMON = BEAM / 206264.8 * 11.1e3      # pc: the 18.1" beam at W49A (11.1 kpc) = 0.974 pc


def smooth_to_common(im, d, pcpx):
    """Gaussian-smooth to FWHM_COMMON pc (normalised convolution, so coverage gaps and edges do not bias it)."""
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


MODES = {  # mode: (labels, scale, smooth)
    'authors': ('authors', 'panel', False),
    'regions': ('regions', 'panel', False),
    'common': ('regions', 'common', False),
    'w49res': ('regions', 'common', True),
}


def main(cache, out, mode='names', layout='grid'):
    labels, scale, smooth = MODES[mode]
    gap = 8
    if layout == 'wide':         # 7 x 3, distance increasing upward; canvas 2472 x 1236 (2:1), grid at the top
        T = TALKS
        ncol, nrow, X0 = 7, 3, 10
        cells = [(nrow - 1 - i // ncol, i % ncol) for i in range(len(T))]
        W, H = 2472, 1236
    else:                        # 5 x 4 by distance, left to right and top to bottom; strip on the right holds the colorbar
        T = [t for t in TALKS if t[0] not in WIDE_ONLY]
        ncol, nrow, X0 = 5, int(np.ceil(len(T) / 5)), 0
        cells = [divmod(i, ncol) for i in range(len(T))]
    GW = ncol * NPIX + (ncol - 1) * gap
    GH = nrow * NPIX + (nrow - 1) * gap
    if layout != 'wide':
        W, H = GW + 110, GH      # canvas is exactly 4:3
    dpi = 100
    fig = plt.figure(figsize=(W / dpi, H / dpi), dpi=dpi, facecolor=BGC)
    cmap = plt.get_cmap('inferno').copy()
    cmap.set_bad('#555555')
    pcpx = FOV_PC / NPIX
    for i, (name, pos, d, pres, nums, dref) in enumerate(T):
        r, c = cells[i]
        ax = fig.add_axes([(X0 + c * (NPIX + gap)) / W, 1 - ((r + 1) * NPIX + r * gap) / H, NPIX / W, NPIX / H])
        raw = fits.getdata(fetch(cache, name, pos, d))
        im, sat = prep(raw)
        old = None
        if name in INFILL:       # (2026-11-30) ATLASGAL-scaled infill of the saturated core
            old = im
            im, sat, rr = infill(raw, fits.getdata(fetch(cache, name, pos, d, hips=HIPS_870)).astype(float))
            print(f'  {name}: infilled {sat.sum()} px from ATLASGAL; rim 250/870 = {rr[1]:.0f} ({rr[0]:.0f}-{rr[2]:.0f}) '
                  f'MJy/sr per Jy/beam; peak {np.nanmax(im[sat]):.3g} MJy/sr (was {np.nanmax(old):.3g})')
        if smooth:
            im = smooth_to_common(im, d, pcpx)
        if scale == 'panel':
            disp = stretch(im, knee_of=old)
        else:
            disp = common(im)        # saturated cores keep their filled (lower-limit) value
        ax.imshow(disp, origin='lower', cmap=cmap, vmin=0, vmax=1, interpolation='lanczos')
        ax.set_xlim(-0.5, NPIX - 0.5); ax.set_ylim(-0.5, NPIX - 0.5)
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values():
            sp.set_visible(False)
        if labels:
            box = dict(fc='black', ec='none', alpha=0.55, pad=2.5)
            ax.text(9, NPIX - 9, name, color='white', fontsize=20, fontweight='bold', ha='left', va='top', bbox=box)
            dtxt = f'{d * 1e3:.0f} pc' if d < 1 else f'{d:g} kpc'
            ax.text(9, NPIX - 50, dtxt, color='white', fontsize=18, ha='left', va='top', bbox=box)
        if labels == 'authors' and pres:   # speakers, bottom left (above the 5 pc bar in panel 0); two lines if too wide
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
                t = ax.text(9, y0, ', '.join(names[:k]) + ',\n' + ', '.join(names[k:]), **kw)
        # beam: native 18.1" (drawn when >= 2 px), or the common one after smoothing
        rb = (FWHM_COMMON if smooth else BEAM / 206264.8 * d * 1e3) / 2 / pcpx
        if rb >= 2:
            ax.add_patch(plt.Circle((NPIX - 14 - rb, 14 + rb), rb, fc='none', ec='white', lw=1.6))
        if i == 0:   # 5 pc bar, bottom left of the first panel
            L = 5 / pcpx
            ax.plot([12, 12 + L], [18, 18], color='white', lw=3, solid_capstyle='butt')
            ax.text(12 + L / 2, 25, '5 pc', color='white', fontsize=16, ha='center', va='bottom', fontweight='bold')
    if scale == 'common':
        from matplotlib.cm import ScalarMappable
        from matplotlib.colors import LogNorm
        cmap2 = plt.get_cmap('inferno').copy()
        cax = fig.add_axes([(X0 + GW + 16) / W, 1 - 0.92 * GH / H, 22 / W, 0.80 * GH / H])
        cb = fig.colorbar(ScalarMappable(norm=LogNorm(VMIN, VMAX), cmap=cmap2), cax=cax, extend='max',
                          extendfrac=0.03)
        cb.set_ticks([10, 100, 1e3, 1e4, 1e5])
        cb.set_ticklabels(['10', '100', '10$^3$', '10$^4$', '10$^5$'])
        cb.ax.tick_params(labelsize=15, length=5, colors=CBINK)
        cb.outline.set_visible(False)
        fig.text((X0 + GW + 8) / W, 1 - 0.945 * GH / H, 'MJy sr$^{-1}$', fontsize=14, color=CBINK, ha='left', va='top')
        fig.text((X0 + GW + 8) / W, 1 - 0.095 * GH / H, '250 µm', fontsize=14, color=CBINK, ha='left', va='bottom')
    fig.savefig(out, dpi=dpi, facecolor=BGC)
    print('wrote', out, W, H, mode, layout)
    if layout == 'wide':         # panel boxes on the 1536 x 768 slide, for the deck's CSS
        k = 1536 / W
        for i, (r, c) in sorted(enumerate(cells), key=lambda ic: ic[1]):
            print(f'  {T[i][0]:20s} row {r} col {c}: slide ({(X0 + c * (NPIX + gap)) * k:.2f}, {r * (NPIX + gap) * k:.2f}), '
                  f'size {NPIX * k:.2f}')


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], *(sys.argv[3:5] or ['authors']))
