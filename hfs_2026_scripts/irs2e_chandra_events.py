"""IRS2E deep-dive (hfs_extreme_2026.html, planned slides): Chandra ACIS event quick-look at W51 IRS2E, 2026-11-30.

Public data: ObsIDs 2524 (53 ks, 2002-06-17) and 3711 (19 ks, 2002-06-18), the same ACIS-I pointing on W51A, plus 3840
(12 ks, 2002-12-08, a W51C pointing; IRS2E is far off-axis there).  Uses the archive evt2 files as they are (no reprocessing,
no ARF / RMF), so this is a first look only.  The spectral fit is irs2e_chandra_spectrum.py.
(2026-11-30 fix: the first version passed the 1-based event x, y to astropy as 0-based pixels, which put the 0.8" circle
0.69" SE of the source; its counts were too low.  Checked: the events in CIAO's 0.8" circle now centroid 0.05" from MOXC.)

For each ObsID: events within R_SRC of IRS2E (MOXC p1_367, Townsley+ 2014, = Tang+ 2022 CA1 to 0.13"), a background annulus,
the off-axis angle, net counts in 0.5-8 keV and in 5.5-7.5 keV, the median energy, and the event energies in the Fe K band
(6.0-7.2 keV), so the 6.4 keV (neutral / low-ionization Fe K-alpha, fluorescence) and 6.7 keV (Fe XXV, hot thermal plasma)
cases can be compared by eye.  Writes nothing.
"""
import warnings; warnings.filterwarnings('ignore')
import numpy as np
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u

D = '/Users/adam/work/w51/chandra/'
OBS = {2524: 'acisf02524N003_evt2.fits.gz', 3711: 'acisf03711N003_evt2.fits.gz', 3840: 'acisf03840N003_evt2.fits.gz'}
SRC = SkyCoord(290.917193, 14.518284, unit='deg')        # MOXC p1_367 (CXOU J192340.12+143105.8)
NBR = SkyCoord(290.917220, 14.518459, unit='deg')        # MOXC p1_366, 0.63" NNE (15 net counts, also hard)
R_SRC, BG = 0.8, (3.0, 6.0)                              # arcsec


def load(f):
    h = fits.open(D + f)[1]; e = h.data; hd = h.header
    ix = {hd[f'TTYPE{i}'].lower(): i for i in range(1, hd['TFIELDS'] + 1)}
    from astropy.wcs import WCS
    w = WCS(naxis=2)
    w.wcs.ctype = [hd[f'TCTYP{ix["x"]}'], hd[f'TCTYP{ix["y"]}']]
    w.wcs.crval = [hd[f'TCRVL{ix["x"]}'], hd[f'TCRVL{ix["y"]}']]
    w.wcs.crpix = [hd[f'TCRPX{ix["x"]}'], hd[f'TCRPX{ix["y"]}']]
    w.wcs.cdelt = [hd[f'TCDLT{ix["x"]}'], hd[f'TCDLT{ix["y"]}']]
    ra, de = w.wcs_pix2world(e['x'], e['y'], 1)          # event x, y are FITS (1-based) sky pixels
    c = SkyCoord(ra, de, unit='deg')
    pnt = SkyCoord(hd['RA_PNT'], hd['DEC_PNT'], unit='deg')
    return e, c, hd, pnt


for ob, f in OBS.items():
    e, c, hd, pnt = load(f)
    r = c.separation(SRC).arcsec
    en = e['energy'] / 1e3
    band = (en > 0.5) & (en < 8.0)
    s = (r < R_SRC) & band
    b = (r > BG[0]) & (r < BG[1]) & band & (c.separation(NBR).arcsec > 1.5)
    k = (R_SRC ** 2) / (BG[1] ** 2 - BG[0] ** 2)
    hard = (en > 5.5) & (en < 7.5)
    t = hd.get('EXPOSURE', np.nan) / 1e3
    print(f'ObsID {ob} ({hd["DATE-OBS"][:10]}, {t:.1f} ks): off-axis {pnt.separation(SRC).arcmin:.2f}\'; '
          f'r<{R_SRC}": {s.sum()} events (bkg expect {b.sum() * k:.1f}), 5.5-7.5 keV {np.sum(s & hard)} (bkg {np.sum(b & hard) * k:.1f}); '
          f'median E {np.median(en[s]) if s.any() else np.nan:.2f} keV; {s.sum() / t if t else np.nan:.2f} ct/ks')
    fe = s & (en > 6.0) & (en < 7.2)
    print('   Fe K band events (keV):', ' '.join(f'{x:.2f}' for x in np.sort(en[fe])))
    if s.sum():
        print('   0.5-8 keV energies, deciles:', np.round(np.percentile(en[s], np.arange(10, 100, 10)), 2))
