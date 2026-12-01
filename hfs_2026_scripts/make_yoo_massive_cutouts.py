"""Slide 3 of hfs_extreme_2026.html (W51 vs Sgr B2 O-star counts): JWST builds from Taehwa Yoo's paper II draft, 2026-11-29.
Uses Taehwa Yoo's unpublished draft (/Users/adam/work/w51/Yoo2026JWST2/) and the GO 6151 NIRCam
mosaics. Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Adam (TODO on slide 3): "bring in new JWST data from Taehwa, use his Fig 15 and overlay the JWST data in a build.  I want to
ask Taehwa for a better version of the CMD for showing the total number of massive stars.  Also want to see a set of cutouts
like Fig 16 for those massives stars, especially the ones with orders-of-magnitude low measured Qlyc"

Writes into assets/hfs_builds/ (dropbox_only/hfs_extreme_assets/ until 2026-11-30):
  yoo_inprep_fig15a_cmd.png, yoo_inprep_fig15b_qlyc.png
      the draft's figs/lower_branch_isomass_lyc.png split into its two panels (no replotting).
  yoo_inprep_lowq_cutouts.png
      Fig 16-style 3" cutouts (NIRCam F480M / F335M / F210M as R / G / B, ALMA-IMF 3 mm contours cyan, VLA 2 cm contours
      yellow) on the lower-branch stars of Fig 15 whose free-free Q is far below the isochrone Q.
Positions: the source names in Fig 15b are the Yoo+ 2025 (ApJ 994, 233) PPO catalog ids, 0-based (public, Zenodo record
16235156: W51E-76 is 0.05" from VLA e20; W51IRS2-22 is 0.9" from d7, as drawn in Fig 16a); VLA e20 / e22 from the
Ginsburg+ 2016 source table.  The NIRCam stars themselves are not marked (no JWST catalog here): the tick marks are on the
ALMA / VLA positions, which is where Taehwa matched them.
The Q deficits are read off Fig 15b by eye (log Q_iso at the star's isochrone mass on the 1 Myr curve, minus log Q_ff) [check
with Taehwa]: e20 / e22 4.8 / >4.6 dex, W51IRS2-64 3.1, W51IRS2-30 1.7, W51IRS2-29 0.9 (3 mm) but 0.15 (2 cm).
W51IRS2-59 is left out: its Q_ff is above the isochrone curve.
Contours: 1" Gaussian high-pass on the native pixels, 3 / 6 / 12 x the MAD of the high-passed 24" box.  The unfiltered 2 cm
level at each star is printed: they sit on extended free-free.
"""
import warnings; warnings.filterwarnings('ignore')
import os
import numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
from scipy.ndimage import gaussian_filter
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

Image.MAX_IMAGE_PIXELS = None
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds')
Y = '/Users/adam/work/w51/Yoo2026JWST2/figs/'
J = '/Users/adam/work/w51/jwst/'
F_B3 = {'E': '/Users/adam/work/w51/alma/almaimf/W51-E_B3_uid___A001_X1296_X10b_continuum_merged_12M_robust0_selfcal6_finaliter.image.tt0.fits',
        'IRS2': '/Users/adam/work/w51/alma/almaimf/W51-IRS2_B3_uid___A001_X1296_X18f_continuum_merged_12M_robust0_selfcal4_finaliter.image.tt0.fits'}
F_KU = '/Users/adam/work/w51/paper_w51_evla/data/W51Ku_BDarray_continuum_2048_both_uniform.hires.clean.image.fits'


# ------------------------------------------------------------------ Fig 15: split into its two panels
def flat(p):
    im = Image.open(p).convert('RGBA'); bg = Image.new('RGBA', im.size, (255, 255, 255, 255)); bg.alpha_composite(im)
    return bg.convert('RGB')


f15 = flat(Y + 'lower_branch_isomass_lyc.png'); a = np.asarray(f15).astype(int)
white = (a.min(axis=2) > 245).all(axis=1)                         # all-white rows
mid = a.shape[0] // 2
rows = [y for y in range(int(0.4 * a.shape[0]), int(0.6 * a.shape[0])) if white[y]]
cut = rows[len(rows) // 2] if rows else mid
for name, box in (('yoo_inprep_fig15a_cmd.png', (0, 0, a.shape[1], cut)), ('yoo_inprep_fig15b_qlyc.png', (0, cut, a.shape[1], a.shape[0]))):
    im = f15.crop(box); bb = Image.fromarray((255 - np.asarray(im).min(axis=2)).astype(np.uint8)).getbbox()
    im = im.crop((max(bb[0] - 10, 0), max(bb[1] - 10, 0), min(bb[2] + 10, im.width), min(bb[3] + 10, im.height)))
    im = im.resize((im.width // 2, im.height // 2), Image.LANCZOS)
    p = os.path.join(OUT, name); im.save(p, optimize=True)
    print(f'wrote {name} {im.size} ({os.path.getsize(p) / 1e3:.0f} kB); split at row {cut} of {a.shape[0]} ({len(rows)} white rows)')

# ------------------------------------------------------------------ cutouts
hms = lambda s: SkyCoord(s, unit=(u.hourangle, u.deg))
E20, E22 = hms('19:23:42.86 +14:30:27.6'), hms('19:23:42.78 +14:30:27.6')
PPO = {'W51IRS2-64': hms('19h23m40.894s +14d30m49.140s'), 'W51IRS2-30': hms('19h23m40.226s +14d31m09.516s'),
       'W51IRS2-29': hms('19h23m40.598s +14d31m07.500s')}
mid_e = SkyCoord((E20.ra + E22.ra) / 2, (E20.dec + E22.dec) / 2)
# (centre, field for B3, title, deficit line, tick positions)
PANELS = [(mid_e, 'E', 'VLA e20 + e22 (W51-E)', r'$Q_{\rm ff}/Q_{\rm iso}\sim10^{-5}$ (both)', [E20, E22]),
          (PPO['W51IRS2-64'], 'IRS2', 'W51IRS2-64', r'$Q_{\rm ff}/Q_{\rm iso}\sim10^{-3}$', [PPO['W51IRS2-64']]),
          (PPO['W51IRS2-30'], 'IRS2', 'W51IRS2-30 (tentative)', r'$Q_{\rm ff}/Q_{\rm iso}\sim10^{-2}$', [PPO['W51IRS2-30']]),
          (PPO['W51IRS2-29'], 'IRS2', 'W51IRS2-29', r'$Q_{\rm ff}/Q_{\rm iso}\sim10^{-1}$ (3 mm), $\sim$1 (2 cm)', [PPO['W51IRS2-29']])]
FOV, NP = 3.0, 300                                                   # arcsec, px
HP, LEV = 1.0, np.array([3, 6, 12])                                  # high-pass FWHM (arcsec); contour levels (x rms of the high-passed map)


def grid(c):
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [c.ra.deg, c.dec.deg]
    w.wcs.crpix = [(NP + 1) / 2] * 2; w.wcs.cdelt = [-FOV / NP / 3600, FOV / NP / 3600]; return w


def cut2(f, ext, c, wt, half=12., hp=None):
    """reproject a box of +-half arcsec around c; returns (image, rms of the box).  hp = FWHM (arcsec) of a Gaussian
    high-pass done on the native pixels first (image minus its smoothed copy), so the contours show compact sources rather
    than the extended free-free that the stars sit on; the rms is then the MAD of the high-passed box."""
    h = fits.open(f, memmap=True)[ext]; w = WCS(h.header).celestial
    d = h.data
    while d.ndim > 2:
        d = d[0]
    x, y = (int(v) for v in w.world_to_pixel(c)); ps = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
    r = int(half / ps); sl = (slice(max(y - r, 0), y + r), slice(max(x - r, 0), x + r))
    sub = np.array(d[sl], float)
    bad = ~np.isfinite(sub); sub[bad] = np.nanmax(sub) if ext == 'SCI' else 0.
    if hp:
        sub = sub - gaussian_filter(sub, hp / 2.3548 / ps)
    rms = 1.4826 * np.nanmedian(np.abs(sub - np.nanmedian(sub)))
    o, _ = reproject_interp((sub, w[sl]), wt, shape_out=(NP, NP), order='bilinear')
    return np.nan_to_num(o, nan=np.nanmedian(o)), rms


def stretch(x, lo_p=1, hi_p=99.7, soft=0.05):
    lo, hi = np.percentile(x, [lo_p, hi_p]); y = np.clip((x - lo) / (hi - lo), 0, 1)
    return np.arcsinh(y / soft) / np.arcsinh(1 / soft)


fig, axs = plt.subplots(2, 2, figsize=(8, 8), facecolor='k')
plt.subplots_adjust(left=0.005, right=0.995, bottom=0.005, top=0.995, wspace=0.015, hspace=0.015)
for ax, (c, fld, title, defi, ticks) in zip(axs.ravel(), PANELS):
    wt = grid(c)
    rgb = np.dstack([stretch(cut2(J + f'jw06151-o001_t003_nircam_{f}_i2d.fits', 'SCI', c, wt)[0])
                     for f in ('clear-f480m', 'clear-f335m', 'clear-f210m')])
    ax.imshow(rgb, origin='lower', interpolation='bicubic')
    b3, rb3 = cut2(F_B3[fld], 0, c, wt, hp=HP); ku, rku = cut2(F_KU, 0, c, wt, hp=HP)
    ax.contour(b3, levels=rb3 * LEV, colors='cyan', linewidths=1.2)
    ax.contour(ku, levels=rku * LEV, colors='yellow', linewidths=1.2)
    raw_ku = cut2(F_KU, 0, c, wt)[0]; x0, y0 = (int(round(float(v))) for v in wt.world_to_pixel(ticks[0]))
    for t in ticks:
        x, y = wt.world_to_pixel(t)
        ax.plot([x - 28, x - 12], [y, y], color='cyan', lw=2); ax.plot([x, x], [y - 28, y - 12], color='cyan', lw=2)
    ax.text(10, NP - 12, title, color='w', fontsize=13, va='top', ha='left')
    ax.text(10, NP - 42, defi, color='w', fontsize=13, va='top', ha='left')
    sb = 0.5 / FOV * NP; ax.plot([15, 15 + sb], [16, 16], color='w', lw=3)
    ax.text(15 + sb / 2, 24, '0.5" = 2700 au', color='w', fontsize=10, ha='center', va='bottom')
    ax.set_xlim(-0.5, NP - 0.5); ax.set_ylim(-0.5, NP - 0.5); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color('k')
    print(f'  {title:24s} B3 rms {rb3 * 1e3:.3f} mJy/bm, Ku rms {rku * 1e3:.3f} mJy/bm; peak B3 {b3.max() / rb3:.0f} sigma, Ku {ku.max() / rku:.0f} sigma; '
          f'unfiltered 2 cm at the (first) star {raw_ku[y0, x0] * 1e3:.2f} mJy/bm, 3" median {np.median(raw_ku) * 1e3:.2f}')
p = os.path.join(OUT, 'yoo_inprep_lowq_cutouts.png')
fig.savefig(p, dpi=75, facecolor='k'); plt.close(fig)
print(f'wrote {os.path.relpath(p, ROOT)} ({os.path.getsize(p) / 1e3:.0f} kB)')
