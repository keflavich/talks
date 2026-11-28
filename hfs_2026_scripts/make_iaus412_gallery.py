"""Bonus-slide gallery for hfs_extreme_2026.html: every filament / hub-filament system named in the
IAUS 412 abstract booklets, each shown on the same 10 pc x 10 pc field (north up, east left).

Image: Herschel SPIRE 250 um from the ESA HiPS (ESAVO/P/HERSCHEL/SPIRE-250, all public archive maps:
HGBS, HOBYS, Hi-GAL ...), cut out with the CDS hips2fits service.  Beam 18.1 arcsec (drawn as a circle).
Stretch: builds 1-2 asinh per panel (each panel normalised to its own 1st-99.9th percentile); builds 3-4 one
log scale.  Canvas 1792 x 1344 (4:3) so it fills a 1024 x 768 slide.
Saturated cores (NaN holes whose rim is brighter than the panel's 95th percentile: W51, W49A, W33 Main, G328)
are filled with the panel maximum and smoothed at the edge; other NaNs are missing coverage and are left gray.

Usage:  python make_iaus412_gallery.py CACHE_DIR OUT.png [authors|regions|common|w49res]
  authors - per-panel stretch; region name + distance, and the IAUS 412 speakers on each (build 1)
  regions - the same without the speakers (build 2)
  common  - one log scale for every panel, 10 - 3e5 MJy/sr, colorbar; region name + distance (build 3)
  w49res  - common scale, every panel smoothed to the W49A beam: 18.1" at 11.1 kpc = 0.97 pc (build 4)
(2026-11-28: region names and distances on every build, speakers on build 1 only.)
Writes only OUT.png and FITS files in CACHE_DIR.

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

FOV_PC = 10.0
NPIX = 330           # per panel in the output PNG (shown at ~165 px on the slide)
BEAM = 18.1          # arcsec, SPIRE 250 um

# name, centre, distance [kpc], presenters, booklet abstract numbers, distance reference
TALKS = [
    ('Taurus B211/B213', '04h19m10s +27d30m00s', 0.14, 'Khanna', 'T51', 'Gould Belt standard'),
    ('Musca', '12h28m00s -71d30m00s', 0.14, 'Khanna', 'T51', 'Gould Belt standard'),
    ('Orion A ISF', '05h35m20s -05d15m00s', 0.40, 'Mallick; Puravankara', 'T20, T47', 'Kounkel+ 2017 (~390-410 pc)'),
    ('Serpens South', '18h30m03s -02d02m00s', 0.436, 'Moharana; Caza; Karam', 'T6, T7, T38', 'Ortiz-Leon+ 2017'),
    ('IC 5146 Streamer', '21h46m30s +47d34m00s', 0.60, 'Kauffmann', 'T32', 'Wang+ 2020; Dewangan+ 2023'),
    ('Cepheus A', '22h56m18s +62d01m49s', 0.70, 'Panigrahy; Chakali', 'T29, T49', 'Moscadelli+ 2009'),
    ('NGC 2316', '06h59m41.7s -07d46m07s', 1.3, 'Sharma', 'T39', 'Sharma+ 2024'),
    ('DR21 ridge', '20h39m01s +42d22m00s', 1.4, 'Li; Chenatil; Kauffmann', 'T22, T32, T36', 'Rygl+ 2012'),
    ('Rosette', '06h34m37.7s +04d12m44s', 1.6, 'Kauffmann', 'T32', 'Schneider+ 2012 (HOBYS) [check: Gaia ~1.4]'),
    ('W33', '18h14m15s -17d54m00s', 2.4, 'Böhm; Dewangan; Chenatil', 'T25, T35, T36', 'Immer+ 2013'),
    ('S309 / Bochum 6', '07h31m52s -19d26m00s', 2.5, 'Aardra S', 'T46', 'Yadav & Sagar 2003 [check]'),
    ('G328.307+0.423', '15h55m48.84s -52d43m06.2s', 2.65, 'Maity', 'T10', 'ATOMS, Liu+ 2020 (I15520-5234)'),
    ('G318.049+0.086', '14h53m42.81s -59d08m56.5s', 3.16, 'Gupta', 'T3', 'ATOMS, Liu+ 2020 (I14498-5856)'),
    ('G148.24+0.41 hub', '03h56m15.7s +53d52m11s', 3.4, 'Rawat', 'T37', 'Rawat+ 2024'),
    ('Sh 2-284 (NW rim)', '06h45m16s +00d20m00s', 3.8, 'Kaur', 'T34', 'Kaur abstract (3.8 kpc)'),
    ('W51', '19h23m42s +14d30m50s', 5.4, 'this talk', 'T58', 'Sato+ 2010'),
    ('W43-MM1', '18h47m47.0s -01d54m26s', 5.5, 'Motte', 'T19', 'Zhang+ 2014'),
    ('Sgr B2', '17h47m20.4s -28d23m07s', 8.2, 'this talk', 'T58', 'GRAVITY 2019'),
    ('IRAS 19520+2759', '19h54m05.86s +28d07m40.6s', 9.0, 'Pandey', 'T26', 'Pandey+ 2025'),
    ('W49A', '19h10m15.7s +09d06m05s', 11.1, 'Kauffmann', 'T32', 'Zhang+ 2013'),
]

HIPS = 'ESAVO/P/HERSCHEL/SPIRE-250'


def fname(cache, name):
    return os.path.join(cache, name.replace(' ', '_').replace('/', '-').replace('(', '').replace(')', '') + '.fits')


def fetch(cache, name, pos, d):
    fn = fname(cache, name)
    if os.path.exists(fn):
        return fn
    c = SkyCoord(pos, frame='icrs')
    fov = np.degrees(FOV_PC / (d * 1e3))
    q = urllib.parse.urlencode(dict(hips=HIPS, width=NPIX, height=NPIX, fov=fov, projection='TAN', coordsys='icrs',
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


def stretch(im, a=12.0):
    """Per-panel asinh stretch between the panel's own 1st and 99.9th percentiles (builds 1-2)."""
    v = im[np.isfinite(im)]
    lo, hi = np.percentile(v, [1, 99.9])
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


def main(cache, out, mode='names'):
    labels, scale, smooth = MODES[mode]
    T = TALKS
    ncol, nrow = 5, int(np.ceil(len(T) / 5))
    gap, strip = 8, 110          # strip on the right holds the colorbar (builds 3-4); canvas is exactly 4:3
    GW = ncol * NPIX + (ncol - 1) * gap
    H = nrow * NPIX + (nrow - 1) * gap
    W = GW + strip
    dpi = 100
    fig = plt.figure(figsize=(W / dpi, H / dpi), dpi=dpi, facecolor='white')
    cmap = plt.get_cmap('inferno').copy()
    cmap.set_bad('#555555')
    pcpx = FOV_PC / NPIX
    for i, (name, pos, d, pres, nums, dref) in enumerate(T):
        r, c = divmod(i, ncol)
        ax = fig.add_axes([c * (NPIX + gap) / W, 1 - ((r + 1) * NPIX + r * gap) / H, NPIX / W, NPIX / H])
        im, sat = prep(fits.getdata(fetch(cache, name, pos, d)))
        if smooth:
            im = smooth_to_common(im, d, pcpx)
        if scale == 'panel':
            disp = stretch(im)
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
        if labels == 'authors':   # speakers, bottom left (above the 5 pc bar in panel 0); two lines if too wide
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
        cax = fig.add_axes([(GW + 16) / W, 0.08, 22 / W, 0.80])
        cb = fig.colorbar(ScalarMappable(norm=LogNorm(VMIN, VMAX), cmap=cmap2), cax=cax, extend='max',
                          extendfrac=0.03)
        cb.set_ticks([10, 100, 1e3, 1e4, 1e5])
        cb.set_ticklabels(['10', '100', '10$^3$', '10$^4$', '10$^5$'])
        cb.ax.tick_params(labelsize=15, length=5, colors='#333333')
        cb.outline.set_visible(False)
        fig.text((GW + 8) / W, 0.055, 'MJy sr$^{-1}$', fontsize=14, color='#333333', ha='left', va='top')
        fig.text((GW + 8) / W, 0.905, '250 µm', fontsize=14, color='#333333', ha='left', va='bottom')
    fig.savefig(out, dpi=dpi, facecolor='white')
    print('wrote', out, W, H, mode)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], *(sys.argv[3:4] or ['names']))
