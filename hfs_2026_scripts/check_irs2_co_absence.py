"""Diagnostic for slide 9 of hfs_extreme_2026.html (W51-IRS2), 2026-11-29: is there really no low-density molecular gas north
of the IRS2 ridge?  Adam (TODO): "See if we can add a figure showing that there really is an absence of even low-density
molecular gas toward the top; I think I've made CO images that show this, but maybe I never had the dynamic range and resolution".

12CO 2-1 in the slide-9 1.2 pc frame from the three local cubes: ALMA 7m (6.7 x 5.0", 40-89 km/s), ALMA-IMF 12m B6 spw5
(0.59 x 0.52", contsub), APEX SHeFI (29").  Writes assets/hfs_builds/diag_irs2_co_m0_frame.png (moment 0, 50-75 km/s, with
3 mm contours) and diag_irs2_co_spectra.png (spectra at six positions).  Not a slide figure.
Result (2026-11-29): no.  Both interferometer maps show CO only on the HII region / ridge (with absorption at 62-72 km/s
against the continuum), but the 7m spectra go negative (-2 to -6 K, broad) south of the ridge and on the N2H+ filament west
of it, where dense gas is certainly present: smooth emission is filtered out, so 'no CO' in these maps is not 'no gas'.
The APEX cube's band starts at 230.49 GHz, i.e. it only covers v_LSR < 62 km/s, so it misses most of W51's CO.
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import os
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets', 'hfs_builds', 'diag_irs2_co_')
NPIX = 384; FOVAS = 1.2 * 206264.806 / 5400
cen = SkyCoord('19h23m39.95s +14d31m06.5s').spherical_offsets_by(-6*u.arcsec, 0*u.arcsec)
wt = WCS(naxis=2); wt.wcs.ctype = ['RA---TAN', 'DEC--TAN']; wt.wcs.crval = [cen.ra.deg, cen.dec.deg]
wt.wcs.crpix = [(NPIX+1)/2]*2; wt.wcs.cdelt = [-FOVAS/NPIX/3600, FOVAS/NPIX/3600]
P = {'W51d HII': SkyCoord('19h23m39.97s +14d31m08.6s'), 'ridge (North)': SkyCoord('19h23m40.051s +14d31m05.47s'),
     'cavity N': SkyCoord('19h23m39.97s +14d31m20.6s'), 'NE': SkyCoord('19h23m40.9s +14d31m18s'), 'S': SkyCoord('19h23m39.97s +14d30m50s'),
     'W filament': SkyCoord('19h23m38.9s +14d31m04s')}

def vaxis(h):
    n = h['NAXIS3']; c = h['CRVAL3'] + (np.arange(n) + 1 - h['CRPIX3']) * h['CDELT3']
    if 'FREQ' in h['CTYPE3']:
        f0 = h.get('RESTFRQ', h.get('RESTFREQ')); f0 = 230.538e9
        return 299792.458 * (1 - c / f0)
    return c if abs(h['CDELT3']) < 50 else c / 1e3

def load(f, kperjy=None):
    h = fits.getheader(f); d = np.squeeze(fits.getdata(f)).astype(float); v = vaxis(h)
    if kperjy is None and 'JY' in h.get('BUNIT', '').upper():
        nu = 230.538; kperjy = 1.222e6 / (nu**2 * h['BMAJ']*3600 * h['BMIN']*3600)
    return d * (kperjy or 1), v, WCS(h).celestial, h

res = {}
for name, f in [('ALMA 7m', '/Users/adam/work/w51/alma/FITS/7m/w51-CO.image.pbcor.fits'),
                ('ALMA-IMF 12m', '/Users/adam/work/w51/alma/FITS/W51-IRS2_B6_spw5_12M_spw5.JvM.image.pbcor.statcont.contsub.fits'),
                ('APEX', '/Users/adam/work/w51/alma/FITS/W51_SHFI_12CO21.fits')]:
    d, v, w, h = load(f)
    if name == 'APEX':
        s = (v > 0) & (v < 120); d = d[s]; v = v[s]
    order = np.argsort(v); d = d[order]; v = v[order]
    print(name, 'v', v.min().round(1), v.max().round(1), 'dv', np.diff(v).mean().round(3), 'shape', d.shape)
    for pn, c in P.items():
        x, y = (int(round(float(q))) for q in w.world_to_pixel(c))
        sp = d[:, y, x] if 0 <= x < d.shape[2] and 0 <= y < d.shape[1] else np.full(len(v), np.nan)
        res.setdefault(pn, {})[name] = (v, sp)
    sel = (v >= 50) & (v <= 75)
    m0 = np.nansum(d[sel], 0) * abs(np.diff(v).mean())
    r, _ = reproject_interp((m0, w), wt, shape_out=(NPIX, NPIX))
    res.setdefault('_m0', {})[name] = r
    print('   m0(50-75) pct 5/50/95/max in frame', np.round(np.nanpercentile(r, [5, 50, 95, 100]), 0))

# 3 mm contours
F_B3 = '/Users/adam/work/w51/alma/almaimf/W51-IRS2_B3_uid___A001_X1296_X18f_continuum_merged_12M_robust0_selfcal4_finaliter.image.tt0.fits'
h = fits.open(F_B3)[0]; hd = h.header; k = 1.222e6 / ((hd['CRVAL3']/1e9)**2 * hd['BMAJ']*3600*hd['BMIN']*3600)
t3, _ = reproject_interp((np.nan_to_num(np.squeeze(h.data))*k, WCS(hd).celestial), wt, shape_out=(NPIX, NPIX))
fig, ax = plt.subplots(1, 3, figsize=(18, 6.3))
for a, (name, r) in zip(ax, res['_m0'].items()):
    im = a.imshow(r, origin='lower', cmap='gray', vmin=np.nanpercentile(r, 1), vmax=np.nanpercentile(r, 99.5))
    a.contour(t3, levels=[3, 10, 30], colors='orange', linewidths=0.8)
    for pn, c in P.items():
        x, y = wt.world_to_pixel(c); a.plot(x, y, 'c+'); a.text(x+4, y+4, pn, color='c', fontsize=8)
    a.set_title(f'{name} 12CO 2-1, 50-75 km/s (K km/s)'); plt.colorbar(im, ax=a, fraction=0.046)
fig.savefig(OUT + 'm0_frame.png', dpi=80, bbox_inches='tight')
fig, ax = plt.subplots(2, 3, figsize=(18, 8)); ax = ax.ravel()
for a, pn in zip(ax, P):
    for name, (v, sp) in res[pn].items():
        a.plot(v, sp, label=name, drawstyle='steps-mid')
    a.set_title(pn); a.set_xlim(20, 100); a.axhline(0, color='k', lw=0.5); a.legend(fontsize=8); a.set_xlabel('v (km/s)'); a.set_ylabel('T (K)')
fig.savefig(OUT + 'spectra.png', dpi=70, bbox_inches='tight')
print('done')
