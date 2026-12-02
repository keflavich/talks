"""IRS2E deep-dive (hfs_extreme_2026.html, planned slides): which ALMA source is W51 IRS2E?  2026-11-30.
Uses the GO 6151 NIRCam mosaics (/Users/adam/work/w51/jwst/).  GO 6151 is public (Adam, 2026-11-30): the figure goes in the public deck
(slide 12, 11.1 until the 2026-11-30 renumbering). Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Adam's TODO wants "the alma zooms identifying it with ca2".  The positions say CA1 (Tang+ 2022 naming), not CA2:
  * NIRCam: the HiPerGator stpsf fit (w51 session, 2026-11-30; mean of the five SW filters on the Gaia DR3 frame, filter
    scatter 1 mas, +-10 mas judged allowance, epoch 2025.34) is 19:23:40.1153 +14:31:05.728: 60 mas from CA1, 240 from CA2
    as observed; 22 / 263 mas after moving it back to the ALMA epoch (2015.83) with the IRS2 maser proper motion
    (Xu+ 2009; the star may not share it).  The centroids of the saturated (NaN) cores, shifted onto Gaia with
    check_gaia_astrometry.py's offset, agree to ~30 mas (printed below for comparison).  Drawn: the fit position moved to
    the ALMA epoch with the IRS2 maser motion (the bulk motion of the region, ~6 mas/yr, mostly Galactic rotation).
  * Chandra (2026-12-02, Adam: "yes, update slide 12"): drawn at the registered position from chandra_jwst_register.py
    (ADOPTED: ObsIDs 2524 + 3711 merged, ML fit with MOXC p1_366 tied, 0.5-8 keV, tied to the NIRCam/Gaia DR3 frame with 41
    X-ray-NIRCam matches), 19:23:40.1245 +14:31:05.7099 at epoch 2025.34 for a source that moves with the reference stars,
    +-52 / 61 mas per axis (centroid, registration, source model).  Moved to the ALMA epoch like the NIRCam position:
    0.11" from CA1 (2.2 sigma), 0.40" from CA2 (7.6 sigma); drawn as the 95% circle (0.14"; a 1-sigma circle would
    leave CA1 just outside and read as a mismatch).  Until 2026-12-02 the
    figure drew the published MOXC p1_367 (Townsley+ 2014; ePos 0.03" statistical, no frame tie): 0.13" from CA1, 0.41" from CA2.
  * Yoo+ 2026 (AJ 171, 208) also identify their #19 = CA1 with IRS2E.
Left: NIRCam F210M / F182M / F140M as R / G / B (saturated cores filled white; the long-wave filters are NaN over
>2.5" around IRS2E, so they cannot be used here), 3" north up, ALMA 1.3 mm long-baseline contours.
Right: the ALMA 1.3 mm long-baseline image (Goddi+ 2020 data, 0.03" beam), 0.8" north up, with the CA labels and the
NIRCam and X-ray positions.
Writes assets/hfs_builds/irs2e_ca1_zoom.png (until 2026-11-30: dropbox_only/hfs_extreme_assets/) and prints the offsets.
"""
import warnings; warnings.filterwarnings('ignore')
import os
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
from scipy import ndimage
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds', 'irs2e_ca1_zoom.png')
J = '/Users/adam/work/w51/jwst/jw06151-o001_t003_nircam_clear-{}_i2d.fits'
B6 = '/Users/adam/work/w51/ds9.bck.dir/Frame6/W51ncax.cont.image.pbcor.fits'
CA = {'CA1': SkyCoord('19h23m40.11825s +14d31m05.7697s'), 'CA2': SkyCoord('19h23m40.09887s +14d31m05.7533s'),
      'CA3': SkyCoord('19h23m40.09924s +14d31m05.6428s')}                  # Tang+ 2022, long-baseline ALMA source list
XR_MOXC = SkyCoord(290.917193, 14.518284, unit='deg')                     # MOXC p1_367 as published (ePos 0.03" statistical; MOXC ties each ObsID to 2MASS); printed only
XR_REG = SkyCoord('19h23m40.1245s +14d31m05.7099s')                       # chandra_jwst_register.py ADOPTED: Gaia DR3 frame, epoch 2025.34 (moves with the reference stars)
XR_ERR = 0.14                                                             # arcsec, drawn radius: 95% (2.45 sigma; sigma 52 / 61 mas per axis, ~57 mean)
JW_MINUS_GAIA = (18., 14.)                                                # mas, dRA*, dDec (check_gaia_astrometry.py, NIRCam SW)
JW_FIT = SkyCoord('19h23m40.1153s +14d31m05.728s')                       # HiPerGator stpsf fit, Gaia DR3 frame, epoch 2025.34
PM, DT = (-2.49, -5.51), 2025.34 - 2015.83                               # mas/yr E, N (Xu+ 2009 IRS2 masers); JWST - ALMA epochs, yr
JW_ERR = 0.03                                                             # arcsec, drawn radius: +-10 mas fit/frame allowance, plus the unknown 9.5-yr motion relative to ALMA [check]
DIST_AU = 5400.                                                           # au per arcsec (5.4 kpc)
C_JW, C_XR, C_CT = '#ffb000', '#dc267f', '#00e5ff'                        # NIRCam, X-ray, ALMA contours


def grid(c, fov, n):
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [c.ra.deg, c.dec.deg]
    w.wcs.crpix = [(n + 1) / 2] * 2; w.wcs.cdelt = [-fov / n / 3600, fov / n / 3600]; return w


def load(f, ext):
    h = fits.open(f, memmap=True)[ext]; d = h.data
    while d.ndim > 2:
        d = d[0]
    return np.array(d, float), WCS(h.header).celestial


def nan_core(f):
    """centroid of the NaN (saturated) blob nearest CA1, moved onto the Gaia frame"""
    d, w = load(f, 'SCI')
    x, y = (int(round(float(v))) for v in w.world_to_pixel(CA['CA1'])); r = 25
    lab, n = ndimage.label(~np.isfinite(d[y - r:y + r + 1, x - r:x + r + 1]))
    best = min(range(1, n + 1), key=lambda k: np.hypot(*(np.array(ndimage.center_of_mass(lab == k)) - r)))
    cy, cx = ndimage.center_of_mass(lab == best); npx = (lab == best).sum()
    c = w.pixel_to_world(x - r + cx, y - r + cy)
    return c.spherical_offsets_by(-JW_MINUS_GAIA[0] * u.mas, -JW_MINUS_GAIA[1] * u.mas), npx


pos = {}
for f in ('f182m', 'f187n', 'f210m'):
    c, npx = nan_core(J.format(f)); pos[f] = c
    print(f'{f}: saturated core {npx} px, centroid (Gaia frame) {c.to_string("hmsdms", precision=4)}; '
          + ', '.join(f'{k} {c.separation(s).arcsec:.3f}"' for k, s in CA.items()))
ra = np.mean([c.ra.deg for c in pos.values()]); de = np.mean([c.dec.deg for c in pos.values()])
JW = SkyCoord(ra, de, unit='deg')
sc = np.std([JW.separation(c).arcsec for c in pos.values()])
print(f'NaN-core mean: {JW.to_string("hmsdms", precision=4)} (filter-to-filter scatter {sc:.3f}"); '
      + ', '.join(f'{k} {JW.separation(s).arcsec:.3f}"' for k, s in CA.items()) + f'; {JW.separation(JW_FIT).arcsec * 1e3:.0f} mas from the PSF fit')
print('PSF fit, as observed: ' + ', '.join(f'{k} {JW_FIT.separation(s).arcsec:.3f}"' for k, s in CA.items()))
JW = JW_FIT.spherical_offsets_by(-PM[0] * DT * u.mas, -PM[1] * DT * u.mas)
print('PSF fit at the ALMA epoch (drawn): ' + ', '.join(f'{k} {JW.separation(s).arcsec:.3f}"' for k, s in CA.items()))
print('X-ray (MOXC p1_367, published): ' + ', '.join(f'{k} {XR_MOXC.separation(s).arcsec:.3f}"' for k, s in CA.items()))
print('X-ray registered, as at 2025.34: ' + ', '.join(f'{k} {XR_REG.separation(s).arcsec:.3f}"' for k, s in CA.items()))
XR = XR_REG.spherical_offsets_by(-PM[0] * DT * u.mas, -PM[1] * DT * u.mas)
print('X-ray registered, at the ALMA epoch (drawn): ' + ', '.join(f'{k} {XR.separation(s).arcsec:.3f}"' for k, s in CA.items()))

cen = SkyCoord((CA['CA1'].ra + CA['CA2'].ra) / 2, (CA['CA1'].dec + CA['CA2'].dec) / 2)
fig, axs = plt.subplots(1, 2, figsize=(10, 5), facecolor='k')
plt.subplots_adjust(left=0.005, right=0.995, bottom=0.005, top=0.995, wspace=0.015)

# ---- left: NIRCam RGB, 3"
FOVL, NL = 3.0, 600; wl = grid(cen, FOVL, NL)
rgb = []
for f in ('f210m', 'f182m', 'f140m'):
    d, w = load(J.format(f), 'SCI')
    x, y = (int(round(float(v))) for v in w.world_to_pixel(cen)); ps = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
    r = int(2.5 / ps); sub = d[y - r:y + r + 1, x - r:x + r + 1]
    sub = np.where(np.isfinite(sub), sub, np.nanmax(sub))
    o, _ = reproject_interp((sub, w[y - r:y + r + 1, x - r:x + r + 1]), wl, shape_out=(NL, NL), order='bilinear')
    lo, hi = np.nanpercentile(o, [1, 99.5]); o = np.clip((o - lo) / (hi - lo), 0, 1)
    rgb.append(np.arcsinh(o / 0.08) / np.arcsinh(1 / 0.08))
ax = axs[0]; ax.imshow(np.dstack(rgb), origin='lower', interpolation='bicubic')
b6, w6 = load(B6, 0)
b6l, _ = reproject_interp((b6, w6), wl, shape_out=(NL, NL), order='bilinear')
rms6 = 1.4826 * np.nanmedian(np.abs(b6l - np.nanmedian(b6l)))
ax.contour(b6l, levels=rms6 * np.array([6, 24, 96]), colors=C_CT, linewidths=1.1)
FOVR = 0.8; s = FOVR / FOVL * NL
ax.add_patch(Rectangle((NL / 2 - s / 2, NL / 2 - s / 2), s, s, fill=False, ec='w', lw=1.2, ls='--'))
ax.text(12, NL - 14, 'JWST NIRCam  2.1 / 1.8 / 1.4 µm', color='w', fontsize=13, va='top')
import matplotlib.patheffects as pe                                     # dark halo: cyan on the green nebula was hard to read
ax.text(12, NL - 46, 'ALMA 1.3 mm contours', color=C_CT, fontsize=13, va='top', path_effects=[pe.withStroke(linewidth=3.5, foreground='k')])
sb = 0.5 / FOVL * NL; ax.plot([30, 30 + sb], [20, 20], color='w', lw=3)
ax.text(30 + sb / 2, 30, f'0.5" = {0.5 * DIST_AU:.0f} au', color='w', fontsize=11, ha='center', va='bottom')

# ---- right: ALMA 1.3 mm long baseline, 0.8"
NR = 400; wr = grid(cen, FOVR, NR)
b6r, _ = reproject_interp((b6, w6), wr, shape_out=(NR, NR), order='bilinear')
lo, hi = np.nanpercentile(b6r, [0.5, 99.9])
ax = axs[1]; ax.imshow(np.arcsinh(np.clip((b6r - lo) / (hi - lo), 0, 1) / 0.1), origin='lower', cmap='gray', interpolation='bicubic')
pp = NR / FOVR                                                            # px per arcsec
off = {'CA1': (-6, 36), 'CA2': (0, 22), 'CA3': (0, -34)}
for k, c in CA.items():
    x, y = wr.world_to_pixel(c); ax.text(x + off[k][0], y + off[k][1], k, color='w', fontsize=14, ha='center', va='center')
x, y = wr.world_to_pixel(JW)
ax.add_patch(Circle((x, y), JW_ERR * pp, fill=False, ec=C_JW, lw=2))
ax.text(x + JW_ERR * pp + 8, y - JW_ERR * pp - 4, 'JWST', color=C_JW, fontsize=12, ha='left', va='top')
x, y = wr.world_to_pixel(XR)
ax.add_patch(Circle((x, y), XR_ERR * pp, fill=False, ec=C_XR, lw=2, ls='--'))
ax.text(x, y - XR_ERR * pp - 6, 'Chandra', color=C_XR, fontsize=12, ha='center', va='top')   # below: at 0.14" a label to the left runs into the NIRCam panel
bm = fits.getheader(B6)
ax.text(NR - 12, 14, f'ALMA 1.3 mm, beam {bm["BMAJ"] * 3600 * 1e3:.0f} mas', color='w', fontsize=11, ha='right', va='bottom')
sb = 0.1 * pp; ax.plot([30, 30 + sb], [20, 20], color='w', lw=3)
ax.text(30 + sb / 2, 30, f'0.1" = {0.1 * DIST_AU:.0f} au', color='w', fontsize=11, ha='center', va='bottom')
for a in axs:
    a.set_xticks([]); a.set_yticks([])
    for sp in a.spines.values():
        sp.set_color('k')
axs[0].set_xlim(-0.5, NL - 0.5); axs[0].set_ylim(-0.5, NL - 0.5); axs[1].set_xlim(-0.5, NR - 0.5); axs[1].set_ylim(-0.5, NR - 0.5)
fig.savefig(OUT, dpi=150, facecolor='k'); plt.close(fig)
print(f'wrote {os.path.relpath(OUT, ROOT)} ({os.path.getsize(OUT) / 1e3:.0f} kB)')
