"""Slide 9 of hfs_extreme_2026.html (W51-IRS2, the end state): VLA Ku-band build, 2026-11-29.

Adam (TODO on slide 9): "add a VLA-only (Ku-band) build here to show the HII region alone".

Same north-up 1.2 pc frame as hfs_2026_scripts/local_only/w51_zoom/make_irs2_end.py (frame centre and FOV copied from there;
NPIX^2 px shown at 768 CSS px).  Data: the Ginsburg+ 2016 (A&A 595, A27) VLA B+D-array Ku-band continuum, 13.4 GHz,
0.34 x 0.33" beam (the image published at CDS; public).  Free-free only at 2 cm, so the dust ridge and the hot cores that
dominate the 3 mm build drop out, and the HII region shows on its own.
Colors: T_B on a log stretch with the inferno map, as the 3 mm layer, so the next build (3 mm) reads as "the dust appears".
Writes assets/hfs_builds/w51irs2_end_vlaku.jpg; prints the stretch, the noise and the label positions.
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
from matplotlib import cm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds')
F_KU = '/Users/adam/work/w51/paper_w51_evla/data/W51Ku_BDarray_continuum_2048_both_uniform.hires.clean.image.fits'
NPIX, CSS = 1536, 768.
D_PC = 5400.
FOV_PC = 1.2
CEN = SkyCoord('19h23m39.95s +14d31m06.5s').spherical_offsets_by(-6 * u.arcsec, 0 * u.arcsec)   # = make_irs2_end.py
SRC = {'W51 North': SkyCoord('19h23m40.051s +14d31m05.47s'), 'd2': SkyCoord(290.91591073, 14.51801031, unit='deg'),
       'W51d HII': SkyCoord('19h23m39.97s +14d31m08.6s')}

fov = FOV_PC * 206264.806 / D_PC
wt = WCS(naxis=2); wt.wcs.ctype = ['RA---TAN', 'DEC--TAN']; wt.wcs.crval = [CEN.ra.deg, CEN.dec.deg]
wt.wcs.crpix = [(NPIX + 1) / 2] * 2; wt.wcs.cdelt = [-fov / NPIX / 3600, fov / NPIX / 3600]

h = fits.open(F_KU)[0]; hd = h.header
w = WCS(hd).celestial
nu = (hd['CRVAL3'] if 'FREQ' in hd.get('CTYPE3', '') else hd['RESTFRQ']) / 1e9
bm = hd['BMAJ'] * 3600, hd['BMIN'] * 3600
k = 1.222e6 / (nu ** 2 * bm[0] * bm[1])                       # K per Jy/beam
d = np.squeeze(h.data).astype(float)
t, _ = reproject_interp((np.nan_to_num(d) * k, w), wt, shape_out=(NPIX, NPIX), order='bicubic')
rms = 1.4826 * np.nanmedian(np.abs(d - np.nanmedian(d))) * k   # whole-image MAD: an upper limit to the off-source noise
print(f'Ku: {nu:.2f} GHz, beam {bm[0]:.3f} x {bm[1]:.3f}", {k:.0f} K per Jy/beam; image MAD rms {rms:.1f} K; '
      f'frame T_B pct 50/90/99/99.9/max = {np.round(np.nanpercentile(t, [50, 90, 99, 99.9]), 0)} / {np.nanmax(t):.0f} K')
LO, HI = 5 * rms, np.nanpercentile(t, 99.95)
x = np.clip(np.log10(np.clip(t, LO, None) / LO) / np.log10(HI / LO), 0, 1)
a = np.flipud((cm.get_cmap('inferno')(x)[..., :3] * 255).round().astype(np.uint8))
p = os.path.join(OUT, 'w51irs2_end_vlaku.jpg')
Image.fromarray(a).save(p, quality=92, subsampling=0, optimize=True)
print(f'  wrote {os.path.relpath(p, ROOT)} ({os.path.getsize(p) / 1e3:.0f} kB); log stretch {LO:.0f}-{HI:.0f} K')
for n, c in SRC.items():
    px, py = wt.world_to_pixel(c); kk = CSS / NPIX
    print(f'  {n:10s} at CSS ({(px + 0.5) * kk:.1f}, {CSS - (py + 0.5) * kk:.1f}); T_B(2 cm) {t[int(round(float(py))), int(round(float(px)))]:.0f} K')
