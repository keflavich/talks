"""Figures for the W51 e2w slides (12, 13) of hfs_extreme_2026.html.

Usage:  python make_e2w_figures.py VLA_Q_CUTOUT.fits ALMA_B3_CUTOUT.fits OUTDIR

  1. OUTDIR/w51e2_inset_labeled.png : the long-baseline e2 inset of almaimf_assets/W51-E_almaimf_lb_zoom.png
     (the left panel of slide 8), cropped at its frame (x 142-640, y 49-491) and labeled.
     Source positions in that image come from its RA/Dec axes (12.1 px/arcsec; inset magnified x6.5),
     using the Ginsburg+ 2017 (ApJ 842, 92) Table positions:
        e2w  19:23:43.910 +14:30:34.61     e2e  19:23:43.963 +14:30:34.56     e2nw 19:23:43.874 +14:30:35.99
  2. OUTDIR/e2w_vla45_alma95.png : e2w in free-free emission, VLA 45 GHz and ALMA 95 GHz, from the public cutouts
     in https://github.com/andizq/w51-e2w-model (data/W51e2w_VLA_Q_cutout.fits, data/W51e2w_ALMAB3_cutout.fits;
     A. Izquierdo's paraboloid + shell free-free model of e2w).  The cutouts are masked outside an ellipse.
     An arrow points to e2e (off the frame).  Distance 5.4 kpc (Sato+ 2010).
"""
import sys, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import matplotlib.patheffects as pe
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from PIL import Image

vla, alma, outdir = sys.argv[1:4]
D_AU_PER_ARCSEC = 5400.
E2W = SkyCoord('19:23:43.910 +14:30:34.61', unit=(u.hourangle, u.deg))
E2E = SkyCoord('19:23:43.963 +14:30:34.56', unit=(u.hourangle, u.deg))
E2NW = SkyCoord('19:23:43.874 +14:30:35.99', unit=(u.hourangle, u.deg))
HALO = [pe.withStroke(linewidth=3.5, foreground='white')]
HALO_K = [pe.withStroke(linewidth=3, foreground='black')]
BGC = os.environ.get('HFS_BG', 'black')   # (2026-12-01) canvas of figure 2: black deck (Adam: "uniformly have black background"); HFS_BG=white = the earlier version
assert BGC in ('black', 'white'), BGC


def offsets(c):
    """east, north offsets of c from e2w in arcsec"""
    c = c.icrs; dlon, dlat = E2W.spherical_offsets_to(SkyCoord(c.ra, c.dec, frame="icrs"))  # drop obstime/obsgeo attrs
    return dlon.to(u.arcsec).value, dlat.to(u.arcsec).value


# ---------- 1. labeled inset crop ----------
src = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'almaimf_assets', 'W51-E_almaimf_lb_zoom.png')
im = Image.open(src).convert('RGB')
X0, Y0, X1, Y1 = 142, 49, 641, 492                      # inside the black frame
crop = np.asarray(im.crop((X0, Y0, X1, Y1)))
# parent-image pixel of a source: RA ticks 19h23m44s at x=433 (175.5 px/s), Dec 14:30:40 at y=533 (12.1 px/arcsec)
def parent_xy(c):
    ra_s = (c.ra.hourangle - 19 - 23 / 60.) * 3600.       # seconds past 19h23m
    dec_as = (c.dec.deg - 14.5) * 3600.                   # arcsec past +14:30:00
    return 433 + (44.0 - ra_s) * 175.5, 533 + (40.0 - dec_as) * 12.1
BOX = (402, 561, 479, 629)                                 # blue zoom box in the parent image
def inset_xy(c):
    px, py = parent_xy(c)
    sx = (X1 - X0) / (BOX[2] - BOX[0]); sy = (Y1 - Y0) / (BOX[3] - BOX[1])
    return (px - BOX[0]) * sx, (py - BOX[1]) * sy
h, w = crop.shape[:2]
fig = plt.figure(figsize=(w / 100., h / 100.), dpi=200)
ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(crop); ax.set_axis_off()
for c, lab, dx, dy, ha in [(E2W, 'e2w', 62, 55, 'left'), (E2E, 'e2e', -70, 62, 'right'), (E2NW, 'e2nw', 55, -40, 'left')]:
    x, y = inset_xy(c)
    ax.annotate(lab, (x + np.sign(dx) * 14, y + np.sign(dy) * 12), (x + dx, y + dy), ha=ha, va='center', fontsize=17,
                color='#1a1a1a', fontweight='bold', path_effects=HALO,
                arrowprops=dict(arrowstyle='-', color='#1a1a1a', lw=1.3, shrinkA=2, shrinkB=0))
    print(f'{lab}: inset pixel ({x:.0f}, {y:.0f})')
out1 = os.path.join(outdir, 'w51e2_inset_labeled.png')
fig.savefig(out1, dpi=200); plt.close(fig)
print('saved', out1)

# ---------- 2. e2w at 45 and 95 GHz ----------
HW = 0.40                                                  # half-width of the panels [arcsec]
fig, axs = plt.subplots(1, 2, figsize=(8.0, 4.2), dpi=200, facecolor=BGC)
fig.subplots_adjust(left=0.01, right=0.99, bottom=0.02, top=0.98, wspace=0.03)
for ax, fn, lab in zip(axs, (vla, alma), ('VLA 45 GHz', 'ALMA 95 GHz')):
    hd = fits.open(fn)[0]
    d = np.squeeze(hd.data).astype(float)
    wcs = WCS(hd.header).celestial
    ny, nx = d.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    sky = wcs.pixel_to_world(xx, yy)
    e, n = offsets(sky)
    pix = abs(hd.header['CDELT1']) * 3600.
    ext = [e[0, 0] + pix / 2, e[0, -1] - pix / 2, n[0, 0] - pix / 2, n[-1, 0] + pix / 2]
    vmax = np.nanpercentile(d[d > 0], 99.8)
    ax.imshow(np.arcsinh(np.clip(d, 0, None) / (0.15 * vmax)) / np.arcsinh(1 / 0.15), origin='lower', extent=ext,
              cmap='inferno', vmin=0, vmax=1, interpolation='nearest')
    ax.set_xlim(HW, -HW); ax.set_ylim(-HW, HW); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_facecolor('black')
    ax.text(0.04, 0.95, lab, transform=ax.transAxes, color='white', fontsize=16, va='top', fontweight='bold')
    bmaj, bmin, bpa = hd.header['BMAJ'] * 3600, hd.header['BMIN'] * 3600, hd.header['BPA']
    # matplotlib angles run counter-clockwise from +x in data coordinates; with east = +x drawn to the left,
    # a beam at PA (east of north) needs angle = -PA
    ax.add_patch(Ellipse((HW - 0.07, -HW + 0.07), bmin, bmaj, angle=-bpa, fc='none', ec='white', lw=1.2))
    print(f'{lab}: beam {bmaj:.3f}" x {bmin:.3f}" PA {bpa:.0f}; pixel {pix:.4f}"; peak {np.nanmax(d) * 1e3:.1f} mJy/beam')
    # 1000 au bar
    L = 1000 / D_AU_PER_ARCSEC
    x1 = -HW + 0.05; ax.plot([x1 + L, x1], [-HW + 0.06] * 2, color='white', lw=2.8, solid_capstyle='butt')
    ax.text(x1 + L / 2, -HW + 0.085, '1000 au', color='white', fontsize=14, ha='center', va='bottom')
# arrow to the accreting neighbor e2e (outside the frame); e2nw (8000 au, PA -21) is printed but not drawn
for c, lab in [(E2E, 'e2e'), (E2NW, 'e2nw')]:
    e0, n0 = offsets(c)
    r = np.hypot(e0, n0)
    print(f'{lab}: offset east {e0:.3f}", north {n0:.3f}", sep {r:.3f}" = {r * D_AU_PER_ARCSEC:.0f} au, PA {np.degrees(np.arctan2(e0, n0)):.0f} deg')
e0, n0 = offsets(E2E); r = np.hypot(e0, n0); ue, un = e0 / r, n0 / r
tip = 0.37 / max(abs(ue), abs(un)); tail = tip - 0.13
for ax in axs:
    ax.annotate('', (ue * tip, un * tip), (ue * tail, un * tail),
                arrowprops=dict(arrowstyle='-|>', color='#7fd4ff', lw=1.8, mutation_scale=14))
    ax.text(HW - 0.025, un * (tip - 0.065) + 0.03, f'to e2e\n{round(r * D_AU_PER_ARCSEC, -2):.0f} au', color='#7fd4ff',
            fontsize=13.5, ha='left', va='bottom', path_effects=HALO_K)   # ha='left' = display left (x is inverted)
out2 = os.path.join(outdir, 'e2w_vla45_alma95.png')
fig.savefig(out2, dpi=200, facecolor=BGC)
print('saved', out2)
