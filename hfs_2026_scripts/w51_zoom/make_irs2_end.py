"""Slide 7 of hfs_extreme_2026.html: W51-IRS2, the end state, 2026-11-28.  JWST GO 6151 images. Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Usage:  python make_irs2_end.py [FOV_pc]      (writes assets/hfs_builds/w51irs2_end_*; prints the label positions)

One north-up TAN frame (NPIX^2 px, shown at 768 CSS px), all layers from their own WCS:
  nircam_short  JWST NIRCam F182M / F162M / F140M (R / G / B), straight from the GO 6151 i2d files (the
                w51_RGB_182-162-140 PNGs saturate the IRS2 nebula, which hides the cluster); per-channel asinh between the
                0.5 and 99.9 percentiles of the frame; NaN (saturated) star cores set to the cutout maximum (cosmetic).
  alma3mm       ALMA-IMF B3 continuum (12 m, 0.285 x 0.268"), T_B log 0.6-200 K, inferno (as slide 6's L1).
  n2hp          N2H+ 1-0, feathered 7m+12m JvM cube (W51-IRS2_feathered_n2hp_pbcorr_JvM.fits, 0.41 x 0.37"),
                integrated over 46-72 km/s.  The window leaves out a strong non-N2H+ line at ~37-46 km/s toward W51 North
                (a 10 K, 5 km/s wide feature with no matching hyperfine pattern; W51 North is a line-rich hot core) and
                keeps all three hyperfine groups (v_sys - 8 to v_sys + 6 km/s) for v_sys = 54-66 km/s.
                Single-channel spikes of 8-11 K at 38, 47 and 49 km/s toward the cluster are artifacts; they add
                < 5 K km/s to the moment.  North of the ridge the spectra show weak (about -2 K) broad negative features
                at the N2H+ velocities: absorption against the HII region or negative bowls of the 7m+12m image [check].
  *_cont.png    contours as transparent overlays: 3 mm at 3, 10, 30 K; N2H+ at 60 and 120 K km/s, drawn on the moment map
                smoothed with a 0.25" (sigma) Gaussian, ~0.7" resolution, so noise does not break them into fragments.
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys
import numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import cm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds')
Image.MAX_IMAGE_PIXELS = None
J = '/Users/adam/work/w51/jwst/'
F_B3 = '/Users/adam/work/w51/alma/almaimf/W51-IRS2_B3_uid___A001_X1296_X18f_continuum_merged_12M_robust0_selfcal4_finaliter.image.tt0.fits'
F_N2HP = '/Users/adam/work/w51/alma/FITS/W51-IRS2_feathered_n2hp_pbcorr_JvM.fits'
NPIX, CSS = 1536, 768.
D_PC = 5400.
AS_PER_PC = 206264.806 / D_PC
FOV_PC = float(sys.argv[1]) if len(sys.argv) > 1 else 1.2
CEN = SkyCoord('19h23m39.95s +14d31m06.5s').spherical_offsets_by(-6 * u.arcsec, 0 * u.arcsec)
VWIN = (46., 72.)
SRC = {'W51 North': SkyCoord('19h23m40.051s +14d31m05.47s'), 'd2': SkyCoord(290.91591073, 14.51801031, unit='deg'),
       'W51d HII': SkyCoord('19h23m39.97s +14d31m08.6s')}


def tgt(c, fov):
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [c.ra.deg, c.dec.deg]
    w.wcs.crpix = [(NPIX + 1) / 2] * 2; s = fov / NPIX / 3600; w.wcs.cdelt = [-s, s]; return w


def css_xy(w, c):
    x, y = w.world_to_pixel(c); k = CSS / NPIX
    return round(float((x + 0.5) * k), 1), round(float(CSS - (y + 0.5) * k), 1)


def save(a_bottom_up, name, q=92):
    a = np.flipud(a_bottom_up); p = os.path.join(OUT, name)
    Image.fromarray(a).save(p, quality=q, subsampling=0, optimize=True) if name.endswith('.jpg') else Image.fromarray(a).save(p, optimize=True)
    print(f'  wrote {name} ({os.path.getsize(p) / 1e3:.0f} kB)')


def contours(field_bottom_up, levels, color, widths, name):
    fig = plt.figure(figsize=(NPIX / 100, NPIX / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(-0.5, NPIX - 0.5); ax.set_ylim(NPIX - 0.5, -0.5); ax.axis('off')
    ax.contour(np.flipud(np.nan_to_num(field_bottom_up)), levels=levels, colors=[color], linewidths=widths)
    p = os.path.join(OUT, name); fig.savefig(p, transparent=True, dpi=100); plt.close(fig)
    print(f'  wrote {name} ({os.path.getsize(p) / 1e3:.0f} kB)')


def nircam(filters, soft=0.006, hi_p=99.9, lo_p=0.5):
    """i2d cutouts reprojected (bilinear) onto the frame; NaN (saturated) cores set to the cutout maximum; per-channel
    asinh stretch between the lo_p and hi_p percentiles of the frame, so the IRS2 nebula is not saturated."""
    out = []
    for f in filters:
        hl = fits.open(J + f'jw06151-o001_t003_nircam_{f}_i2d.fits', memmap=True)
        wf = WCS(hl['SCI'].header); x, y = (int(v) for v in wf.world_to_pixel(CEN))
        r = int(0.75 * fov / (np.sqrt(abs(np.linalg.det(wf.pixel_scale_matrix))) * 3600)) + 20
        sl = (slice(y - r, y + r), slice(x - r, x + r))
        d = np.array(hl['SCI'].data[sl], float); bad = ~np.isfinite(d); d[bad] = np.nanmax(d)
        o, _ = reproject_interp((d, wf[sl]), wt, shape_out=(NPIX, NPIX), order='bilinear')
        o = np.nan_to_num(o, nan=np.nanmedian(o))
        lo, hi = np.percentile(o, [lo_p, hi_p]); xo = np.clip((o - lo) / (hi - lo), 0, None)
        out.append(np.clip(np.arcsinh(xo / soft) / np.arcsinh(1 / soft), 0, 1))
        print(f'  {f}: {100 * bad.mean():.2f}% NaN in the cutout; stretch {lo:.1f}-{hi:.1f} MJy/sr')
    return (np.stack(out, -1) * 255).round().astype(np.uint8)


fov = FOV_PC * AS_PER_PC
wt = tgt(CEN, fov)
yy, xx = np.mgrid[0:NPIX, 0:NPIX]
g = wt.pixel_to_world(xx, yy)
print(f'frame: centre {CEN.to_string("hmsdms", precision=2)}, {FOV_PC} pc = {fov:.2f}"; {CSS / FOV_PC:.1f} px per pc')

# NIRCam short
print('NIRCam short (F182M / F162M / F140M)')
save(nircam(['clear-f182m', 'f150w2-f162m', 'clear-f140m']), 'w51irs2_end_nircam_short.jpg')

# ALMA 3 mm
h = fits.open(F_B3)[0]; hd = h.header
nu = hd['CRVAL3'] / 1e9; bm = hd['BMAJ'] * 3600, hd['BMIN'] * 3600
k = 1.222e6 / (nu ** 2 * bm[0] * bm[1])
t3, _ = reproject_interp((np.nan_to_num(np.squeeze(h.data)) * k, WCS(hd).celestial), wt, shape_out=(NPIX, NPIX), order='bicubic')
print(f'ALMA 3 mm: {nu:.2f} GHz, beam {bm[0]:.3f} x {bm[1]:.3f}", T_B max {np.nanmax(t3):.0f} K')
x = np.clip(np.log10(np.clip(t3, 0.6, None) / 0.6) / np.log10(200 / 0.6), 0, 1)
save((cm.get_cmap('inferno')(x)[..., :3] * 255).round().astype(np.uint8), 'w51irs2_end_alma3mm.jpg')
contours(t3, [3., 10., 30.], '#ffffff', [2.2, 2.6, 3.0], 'w51irs2_end_alma3mm_cont.png')

# N2H+ moment 0
cube = fits.open(F_N2HP)[0]; ch = cube.header
v = (ch['CRVAL3'] + (np.arange(ch['NAXIS3']) + 1 - ch['CRPIX3']) * ch['CDELT3']) / 1e3
sel = (v >= VWIN[0]) & (v <= VWIN[1])
m0 = np.nansum(cube.data[sel], axis=0) * abs(ch['CDELT3']) / 1e3
off = (v < 30) | (v > 85)
rms0 = np.nanmedian(np.nanstd(cube.data[off][:, ::8, ::8], axis=0)) * abs(ch['CDELT3']) / 1e3 * np.sqrt(sel.sum())
nm, _ = reproject_interp((np.nan_to_num(m0), WCS(ch).celestial), wt, shape_out=(NPIX, NPIX), order='bicubic')
print(f'N2H+ mom0 {VWIN} km/s ({sel.sum()} channels): rms ~{rms0:.1f} K km/s; in frame pct 5/50/95/99.5 = '
      f'{np.round(np.nanpercentile(nm, [5, 50, 95, 99.5]), 1)}')
x = np.clip(np.arcsinh(np.clip(nm, 0, None) / 40.) / np.arcsinh(220. / 40.), 0, 1)
save((cm.get_cmap('viridis')(x)[..., :3] * 255 * np.clip(x / 0.08, 0, 1)[..., None]).round().astype(np.uint8), 'w51irs2_end_n2hp.jpg')
from scipy.ndimage import gaussian_filter
contours(gaussian_filter(np.nan_to_num(nm), 0.25 / (fov / NPIX)), [60., 120.], '#7dff6a', [2.6, 3.2], 'w51irs2_end_n2hp_cont.png')

for nmx, c in SRC.items():
    xy = css_xy(wt, c)
    x0, y0 = wt.world_to_pixel(c); x0, y0 = int(round(float(x0))), int(round(float(y0)))
    print(f'{nmx:10s} at CSS {xy}; 3 mm {t3[y0, x0]:.1f} K; N2H+ mom0 {nm[y0, x0]:.0f} K km/s')
print(f'scale bars: 0.1 pc = {CSS / FOV_PC * 0.1:.1f} px, 0.2 pc = {CSS / FOV_PC * 0.2:.1f} px')
