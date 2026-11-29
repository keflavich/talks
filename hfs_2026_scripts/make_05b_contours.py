"""ALMA 3 mm contours for slide 5.1-w51e-sgrb2n-layers (hfs_extreme_2026.html), 2026-11-29.
Adam: "add a build betwen 5.1-w51e-sgrb2n-layers/1 and 5.1-w51e-sgrb2n-layers/2 that shows 5.1-w51e-sgrb2n-layers/2 as a contour"
i.e. the 3 mm layer drawn as contours over the MIRI layer, before the 3 mm image itself.

Same frames and the same T_B conversion as local_only/build07/make_05b.py (target() and alma_tb() copied verbatim, minus the display flip:
arrays stay FITS-convention, row 0 at the bottom, and the contour axes use ylim(-0.5, NY - 0.5), as make_07_dust1mm.py).
Levels: T_B = 3, 10, 30, 100 K (log-spaced, on the log 0.3-300 K scale of the 3 mm layer), the same in both panels; a level below
4 sigma of a panel's map would be dropped (none is: 4 sigma = 1.5 K for W51-E, 0.9 K for Sgr B2 N; sigma = robust rms of the
pixels left after iterative 3-sigma clipping).
Writes transparent 920 x 837 PNGs into assets/hfs_builds/ (new names; untracked):
  w51e_2pc_alma3mm_cont.png, sgrb2n_2pc_alma3mm_cont.png
and, with --check, a blend of each contour layer on its 3 mm PNG into the scratch dir given after --check.
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys, numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from reproject import reproject_interp
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds')
NX, NY = 920, 837
PCPX = 2.0 / NX
LEVELS = (3., 10., 30., 100.)     # one set for both panels (Sgr B2 N's 1 K level, 4.3 sigma, was mostly clutter)


def target(center, d_pc):
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [center.ra.deg, center.dec.deg]
    w.wcs.crpix = [(NX + 1) / 2, (NY + 1) / 2]
    s = PCPX / d_pc * 206264.806 / 3600
    w.wcs.cdelt = [-s, s]
    return w


def alma_tb(f, wt):
    h = fits.open(f)[0]; hd = h.header
    d = np.squeeze(h.data)
    nu = hd.get('CRVAL3') if 'FREQ' in str(hd.get('CTYPE3', '')) else hd.get('RESTFRQ')
    nu = nu / 1e9 if nu else 96.0                           # Sgr B2 2014 mosaic header has no frequency: 96 GHz assumed [check]
    bm = hd['BMAJ'] * 3600, hd['BMIN'] * 3600
    tb = 1.222e6 * d / (nu ** 2 * bm[0] * bm[1])          # Jy/beam -> K (Rayleigh-Jeans)
    out, _ = reproject_interp((tb, WCS(hd).celestial), wt, shape_out=(NY, NX))
    return out                                             # FITS convention (row 0 = bottom); make_05b.py flips this for display


def robust_rms(tb):
    q = tb[np.isfinite(tb)]
    for _ in range(10):
        med = np.median(q); sig = 1.4826 * np.median(np.abs(q - med))
        q = q[np.abs(q - med) < 3 * sig]
    return sig


def render_contours(tb, name, sig, color, lw=2.2):
    lev = [l for l in LEVELS if l >= 4 * sig]
    cov = np.isfinite(tb)
    dpi = 100
    fig = plt.figure(figsize=((NX + 0.01) / dpi, (NY + 0.01) / dpi), dpi=dpi)    # (+0.01: 9.2 in x 100 dpi floors to 919 px)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
    ax.contour(np.ma.masked_invalid(tb), levels=lev, colors=[color], linewidths=lw)
    if not cov.all():
        ax.contour(cov.astype(float), levels=[0.5], colors=['w'], linewidths=1.1, linestyles='--')
    ax.set_xlim(-0.5, NX - 0.5); ax.set_ylim(-0.5, NY - 0.5)
    p = os.path.join(OUT, name); fig.savefig(p, dpi=dpi, transparent=True); plt.close(fig)
    im = Image.open(p); assert im.size == (NX, NY), im.size
    print(f'  wrote {os.path.relpath(p, ROOT)} ({os.path.getsize(p) / 1e3:.0f} kB); levels {lev} K (rms {sig:.3f} K, 4 sigma {4 * sig:.2f} K); '
          f'3 mm coverage {100 * cov.mean():.0f}%; T_B max {np.nanmax(tb):.0f} K')
    return p


COLOR = '#00ffff'
jobs = [('W51-E', SkyCoord('19h23m43.92s +14d30m31.4s'), 5400.,
         '/Users/adam/work/w51/alma/almaimf/W51-E_B3_uid___A001_X1296_X10b_continuum_merged_12M_robust0_selfcal6_finaliter.image.tt0.fits',
         'w51e_2pc_alma3mm_cont.png', 'w51e_2pc_alma3mm.png'),
        ('Sgr B2 N', SkyCoord('17h47m19.87s', '-28d22m18.4s', frame='icrs'), 8200.,
         '/Users/adam/work/sgrb2/alma/FITS/SgrB2_selfcal_TCTE7m_continuum_best.fits',
         'sgrb2n_2pc_alma3mm_cont.png', 'sgrb2n_2pc_alma3mm.png')]
chk = sys.argv[sys.argv.index('--check') + 1] if '--check' in sys.argv else None
for tag, c, d, f, name, base in jobs:
    print(tag)
    tb = alma_tb(f, target(c, d))
    p = render_contours(tb, name, robust_rms(tb), COLOR)
    if chk:
        b = Image.open(os.path.join(OUT, base)).convert('RGBA'); b.alpha_composite(Image.open(p).convert('RGBA'))
        b.convert('RGB').save(os.path.join(chk, 'chk_' + base.replace('.png', '.jpg')), quality=85)
