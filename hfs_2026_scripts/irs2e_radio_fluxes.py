"""IRS2E deep-dive (hfs_extreme_2026.html, planned slides): cm / mm continuum at Tang+ 2022 CA1-CA3, 2026-11-30.

Public data only:
  Ku  VLA B+D 13.4 GHz, 0.34" beam (Ginsburg+ 2016, A&A 595, A27; the CDS image)
  B3  ALMA long-baseline 3 mm (2017.1.00293.S; w51n ... selfcal7 image, ~0.06" beam)
  B6  ALMA long-baseline 1.3 mm (Goddi+ 2020 data, 2015.1.01596.S; ~0.03" beam)
  IMF ALMA-IMF W51-IRS2 B3 / B6 12m robust 0 (Motte+ 2022; the release images)
At each frequency: a simultaneous fit of beam-shaped point sources at CA1, CA2 and CA3 (fixed positions; amplitudes free) plus
a plane background, in a box of +-BOX beams.  Also reports the peak within 0.05" of CA1, the box MAD noise and T_B of the
CA1 peak.  Beams that cannot separate CA1 from CA2/CA3 (Ku, ALMA-IMF) give blended numbers: noted in the output.
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u

A = '/Users/adam/work/w51/'
IMG = {'Ku 13.4 GHz (VLA)': A + 'paper_w51_evla/data/W51Ku_BDarray_continuum_2048_both_uniform.hires.clean.image.fits',
       'B3 LB 93 GHz': A + 'alma/w51n.spw0thru19.14500.robust0.thr0.075mJy.mfs.I.startmod.selfcal7.image.tt0.pbcor.fits',
       'B6 LB 226 GHz (Goddi)': A + 'ds9.bck.dir/Frame6/W51ncax.cont.image.pbcor.fits',
       'ALMA-IMF B3 r0': A + 'alma/almaimf/W51-IRS2_B3_uid___A001_X1296_X18f_continuum_merged_12M_robust0_selfcal4_finaliter.image.tt0.fits',
       'ALMA-IMF B6 r0': A + 'alma/almaimf/W51-IRS2_B6_uid___A001_X1296_X187_continuum_merged_12M_robust-1_selfcal9_finaliter.image.tt0.fits'}
SRC = {'CA1': SkyCoord('19h23m40.11825s +14d31m05.7697s'), 'CA2': SkyCoord('19h23m40.09887s +14d31m05.7533s'),
       'CA3': SkyCoord('19h23m40.09924s +14d31m05.6428s')}
BOX = 4.0


def freq(h):
    for i in (3, 4):
        if 'FREQ' in h.get(f'CTYPE{i}', ''):
            return h[f'CRVAL{i}']
    return h.get('RESTFRQ', np.nan)


for name, f in IMG.items():
    hl = fits.open(f, memmap=True); h = hl[0].header; d = hl[0].data
    while d.ndim > 2:
        d = d[0]
    w = WCS(h).celestial
    bmaj, bmin, bpa = h['BMAJ'] * 3600, h['BMIN'] * 3600, h.get('BPA', 0.)
    ps = abs(h['CDELT1']) * 3600
    nu = freq(h) / 1e9
    xc, yc = (float(v) for v in w.world_to_pixel(SRC['CA1']))
    r = int(np.ceil(max(BOX * bmaj, 0.6) / ps))
    x0, y0 = int(round(xc)) - r, int(round(yc)) - r
    sub = np.array(d[y0:y0 + 2 * r + 1, x0:x0 + 2 * r + 1], float)
    yy, xx = np.mgrid[:sub.shape[0], :sub.shape[1]]
    # beam model (major axis PA east of north; image x increases west->east is -RA, so rotate in sky frame)
    sx, sy = bmaj / 2.3548 / ps, bmin / 2.3548 / ps
    th = np.radians(bpa)

    def beam(px, py):
        dx, dy = xx - px, yy - py
        # sky offsets: east = -dx (RA increases to the left), north = dy
        e, n = -dx, dy
        a = e * np.sin(th) + n * np.cos(th)      # along major axis
        b = e * np.cos(th) - n * np.sin(th)      # along minor axis
        return np.exp(-0.5 * ((a / sx) ** 2 + (b / sy) ** 2))
    cols = []
    for s in SRC.values():
        px, py = (float(v) for v in w.world_to_pixel(s)); cols.append(beam(px - x0, py - y0).ravel())
    cols += [np.ones(sub.size), (xx - r).ravel() / r, (yy - r).ravel() / r]
    M = np.array(cols).T; ok = np.isfinite(sub.ravel())
    coef, *_ = np.linalg.lstsq(M[ok], sub.ravel()[ok], rcond=None)
    resid = sub.ravel()[ok] - M[ok] @ coef
    rms = 1.4826 * np.median(np.abs(resid - np.median(resid)))
    k = 1.222e6 / (nu ** 2 * bmaj * bmin)                       # K per Jy/beam
    near = np.hypot((xx - (xc - x0)) * ps, (yy - (yc - y0)) * ps) < max(0.05, 0.5 * bmin)
    pk = np.nanmax(np.where(near, sub, np.nan))
    sep = SRC['CA1'].separation(SRC['CA2']).arcsec
    tag = '' if bmaj < 0.6 * sep else '  [beam does not separate CA1 from CA2/CA3: blended]'
    print(f'{name:22s} {nu:6.1f} GHz, beam {bmaj:.3f}x{bmin:.3f}" PA {bpa:.0f}; fit amplitudes (mJy/beam = mJy for a point source) '
          + ', '.join(f'{n} {c * 1e3:.3f}' for n, c in zip(SRC, coef[:3]))
          + f'; plane bg {coef[3] * 1e3:.3f}; residual MAD {rms * 1e3:.3f} mJy/bm; CA1 peak {pk * 1e3:.3f} mJy/bm = {pk * k:.0f} K' + tag)
