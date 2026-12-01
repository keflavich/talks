"""IRS2E deep-dive (hfs_extreme_2026.html, planned slides): absolute astrometry of the GO 6151 i2d mosaics vs Gaia DR3, 2026-11-30.
Reads the GO 6151 mosaics (/Users/adam/work/w51/jwst/). Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Why: IRS2E's JWST centroid sits 0.03-0.05" from Tang+ 2022 CA1 and 0.24-0.31" from CA2, so the ALMA identification rests on
the JWST absolute astrometry being good to <~0.1".  For each Gaia DR3 star (propagated to the JWST epoch with its proper motion)
inside the mosaic, fit a 2D Gaussian centroid to the nearest local peak within 0.3" and report the mean / median offset and
the scatter.  Stars with a NaN (saturated) core, a neighbour within 0.5" or a poor fit are skipped.

usage: python -I check_gaia_astrometry.py <gaia tsv from VizieR I/355/gaiadr3>
"""
import warnings; warnings.filterwarnings('ignore')
import sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u
from photutils.centroids import centroid_2dg

J = '/Users/adam/work/w51/jwst/'
FILTS = ['nircam_clear-f140m', 'nircam_clear-f182m', 'nircam_clear-f210m', 'nircam_clear-f335m', 'nircam_clear-f480m',
         'miri_f560w', 'miri_f770w']
FILE = {f: J + (f'jw06151-o001_t003_{f}_i2d.fits' if f.startswith('nircam') else f'jw06151-o002_t001_{f}_i2d.fits') for f in FILTS}

rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if not l.startswith('#') and l.strip()]
hdr = rows[0]; data = [r for r in rows[3:] if len(r) == len(hdr)]
col = {h.strip(): i for i, h in enumerate(hdr)}
g = Table({k: np.array([float(r[col[k]]) if r[col[k]].strip() else np.nan for r in data]) for k in
           ('RA_ICRS', 'DE_ICRS', 'pmRA', 'pmDE', 'Gmag', 'RUWE')})
g = g[np.isfinite(g['pmRA']) & (g['RUWE'] < 1.4)]
print(f'Gaia DR3: {len(g)} stars with 5/6-p solutions and RUWE < 1.4')

for f in FILTS:
    h = fits.open(FILE[f], memmap=True); sci = h['SCI']; w = WCS(sci.header); d = sci.data
    ep = Time(h[0].header['DATE-OBS'])
    dt = (ep - Time(2016.0, format='jyear')).to(u.yr).value
    c = SkyCoord(g['RA_ICRS'] * u.deg, g['DE_ICRS'] * u.deg)
    c = c.spherical_offsets_by(g['pmRA'] * dt * u.mas, g['pmDE'] * dt * u.mas)
    x, y = w.world_to_pixel(c)
    ps = float(np.mean([q.to(u.arcsec).value for q in w.proj_plane_pixel_scales()]))
    r = int(np.ceil(0.3 / ps)) + 2
    ok = (x > r) & (y > r) & (x < d.shape[1] - r - 1) & (y < d.shape[0] - r - 1)
    dra, ddec, mags = [], [], []
    for i in np.where(ok)[0]:
        xi, yi = int(round(float(x[i]))), int(round(float(y[i])))
        cut = np.array(d[yi - r:yi + r + 1, xi - r:xi + r + 1], float)
        if not np.isfinite(cut).all():
            continue
        cut = cut - np.median(cut)
        jy, jx = np.unravel_index(np.argmax(cut), cut.shape)
        if np.hypot(jx - r, jy - r) * ps > 0.3 or cut[jy, jx] < 10 * 1.4826 * np.median(np.abs(cut)):
            continue
        try:
            cx, cy = centroid_2dg(cut)
        except Exception:
            continue
        if not np.isfinite(cx) or np.hypot(cx - jx, cy - jy) > 1.5:
            continue
        m = w.pixel_to_world(xi - r + cx, yi - r + cy)
        o = c[i].spherical_offsets_to(m)
        dra.append(o[0].to(u.mas).value); ddec.append(o[1].to(u.mas).value); mags.append(g['Gmag'][i])
    dra, ddec = np.array(dra), np.array(ddec)
    if len(dra) < 3:
        print(f'{f:20s} epoch {ep.decimalyear:.2f}: only {len(dra)} matches'); continue
    keep = np.hypot(dra - np.median(dra), ddec - np.median(ddec)) < 5 * 1.4826 * np.median(np.hypot(dra - np.median(dra), ddec - np.median(ddec)))
    n = keep.sum()
    print(f'{f:20s} epoch {ep.decimalyear:.2f}, {ps * 1e3:.0f} mas/px: {n} Gaia matches (of {len(dra)}); JWST - Gaia offset '
          f'median dRA* {np.median(dra[keep]):+.0f} mas, dDec {np.median(ddec[keep]):+.0f} mas; '
          f'per-star rms {np.std(dra[keep]):.0f} / {np.std(ddec[keep]):.0f} mas; error of the mean ~{np.std(dra[keep]) / np.sqrt(n):.0f} / {np.std(ddec[keep]) / np.sqrt(n):.0f} mas')
