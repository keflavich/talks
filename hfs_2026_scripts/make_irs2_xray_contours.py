"""X-ray source density contours on the W51-IRS2 frame of hfs_extreme_2026.html (slide 7), 2026-11-28.

Adam: "for the 'cluster is already in place' argument, add a build that shows the density contours of X-ray sources (pull
from my existing slides)".  The existing slides (e.g. colloquium_HMSF.html, "W51: X-ray stars") show
assets/moxc_points_contours_on_cband.png, made by ~/work/w51/paper_w51_evla/analysis/moxc_comparison.py: the Chandra MOXC
sources of W51A (Townsley+ 2014, VizieR J/ApJS/213/1/table3) binned in 200 x 200 bins over the VLA C-band image
(1.544" bins), smoothed with a Gaussian of sigma = 2 bins (3.09"), contoured at 0.12, 0.18 ... 0.42 sources per bin.
This script draws the same density (as a Gaussian kernel sum, which is what the binned version approximates) at the
same levels, 181-634 sources per arcmin^2, on slide 7's frame, so it registers with the other layers there.

Usage:  python make_irs2_xray_contours.py
  writes assets/hfs_builds/w51irs2_end_xray_cont.png (transparent, 1536 px shown at 768 CSS px)
Frame: north-up TAN, 1.2 pc (45.84") on 19h23m39.95s +14d31m06.5s offset 6" west, 1536 px; the same as the other slide 7
layers (hfs_2026_scripts/local_only/w51_zoom/make_irs2_end.py).  Positions: MOXC RAJ2000/DEJ2000 (ePos ~0.1-0.3").
"""
import warnings; warnings.filterwarnings('ignore')
import os
import numpy as np
from astropy.table import Table
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'assets', 'hfs_builds')
MOXC = os.path.expanduser('~/work/w51/paper_w51_evla/tables/w51_moxc.csv')
NPIX, CSS = 1536, 768.
AS_PER_PC = 206264.806 / 5400.
FOV = 1.2 * AS_PER_PC
CEN = SkyCoord('19h23m39.95s +14d31m06.5s').spherical_offsets_by(-6 * u.arcsec, 0 * u.arcsec)
SIGMA = 3.088                                                     # arcsec: 2 bins of 1.544"
LEVELS = np.array([0.12, 0.18, 0.24, 0.30, 0.36, 0.42]) / (1.544 ** 2 / 3600.)   # sources per arcmin^2
COLOR = '#ff4fe6'

w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [CEN.ra.deg, CEN.dec.deg]
w.wcs.crpix = [(NPIX + 1) / 2] * 2; s = FOV / NPIX / 3600; w.wcs.cdelt = [-s, s]

t = Table.read(MOXC, format='ascii.csv')
src = SkyCoord(t['RAJ2000'], t['DEJ2000'], unit='deg')
px, py = w.world_to_pixel(src)
pas = FOV / NPIX                                                  # arcsec per pixel
yy, xx = np.mgrid[0:NPIX, 0:NPIX]
near = (px > -6 * SIGMA / pas) & (px < NPIX + 6 * SIGMA / pas) & (py > -6 * SIGMA / pas) & (py < NPIX + 6 * SIGMA / pas)
dens = np.zeros((NPIX, NPIX))
for x0, y0 in zip(px[near], py[near]):
    dens += np.exp(-((xx - x0) ** 2 + (yy - y0) ** 2) * pas ** 2 / (2 * SIGMA ** 2))
dens *= 3600. / (2 * np.pi * SIGMA ** 2)                          # per arcmin^2
inside = (px >= -0.5) & (px < NPIX - 0.5) & (py >= -0.5) & (py < NPIX - 0.5)
pk = np.unravel_index(np.argmax(dens), dens.shape)
print(f'{len(t)} MOXC W51A sources; {inside.sum()} in the frame; peak {dens.max():.0f} per arcmin^2 at CSS '
      f'({(pk[1] + 0.5) * CSS / NPIX:.0f}, {CSS - (pk[0] + 0.5) * CSS / NPIX:.0f}), '
      f'{w.pixel_to_world(pk[1], pk[0]).to_string("hmsdms", precision=2)}; levels {np.round(LEVELS)}')
for lv in LEVELS:
    print(f'  {lv:4.0f} /arcmin^2: {100 * (dens > lv).mean():.1f}% of the frame')

fig = plt.figure(figsize=(NPIX / 100, NPIX / 100), dpi=100)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(-0.5, NPIX - 0.5); ax.set_ylim(-0.5, NPIX - 0.5); ax.axis('off')
cs = ax.contour(dens, levels=LEVELS, colors=[COLOR], linewidths=[2.6, 2.8, 3.0, 3.2, 3.4, 3.6])
cs.set(path_effects=[pe.withStroke(linewidth=5.5, foreground=(0, 0, 0, 0.55))])
p = os.path.join(OUT, 'w51irs2_end_xray_cont.png'); fig.savefig(p, transparent=True, dpi=100); plt.close(fig)
print(f'wrote {os.path.relpath(p, os.path.join(HERE, ".."))} ({os.path.getsize(p) / 1e3:.0f} kB)')
