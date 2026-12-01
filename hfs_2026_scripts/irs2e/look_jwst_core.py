"""IRS2E (W51-IRS2) first look at the GO 6151 i2d mosaics, 2026-11-30.  GO 6151 data. Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").
For each filter: the saturated / NaN hole near IRS2E (SIMBAD-ish 290.91714 +14.518302, paper_w51_evla/regions/two_ostars.reg),
its centroid and size, and the DQ-flagged area, to scope a large-PSF wing fit."""
import warnings; warnings.filterwarnings('ignore')
import glob, numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy import ndimage
C = SkyCoord(290.91714, 14.518302, unit='deg')
for f in sorted(glob.glob('/Users/adam/work/w51/jwst/jw06151-o00*_i2d.fits')):
    h = fits.open(f); sci = h['SCI']; w = WCS(sci.header); d = sci.data
    x, y = (float(v) for v in w.world_to_pixel(C)); ps = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600
    r = int(6 / ps); xi, yi = int(round(x)), int(round(y))
    sub = d[yi - r:yi + r + 1, xi - r:xi + r + 1]
    dq = h['DQ'].data[yi - r:yi + r + 1, xi - r:xi + r + 1] if 'DQ' in h else None
    bad = ~np.isfinite(sub)
    if dq is not None:
        bad |= (dq & 2) > 0        # SATURATED bit
    lab, n = ndimage.label(bad)
    # the blob nearest the nominal position
    best = None
    for k in range(1, n + 1):
        yy, xx = np.nonzero(lab == k)
        dd = np.hypot(xx.mean() - r, yy.mean() - r)
        if best is None or dd < best[0]:
            best = (dd, len(xx), xx.mean(), yy.mean())
    tag = f.split('nircam_')[-1].split('miri_')[-1].replace('_i2d.fits', '') if 'nircam' in f else f.split('miri_')[-1].replace('_i2d.fits', '')
    fin = np.where(np.isfinite(sub), sub, -np.inf); jy, jx = np.unravel_index(np.argmax(fin), fin.shape)
    pk = w.pixel_to_world(xi - r + jx, yi - r + jy)
    if best:
        cw = w.pixel_to_world(xi - r + best[2], yi - r + best[3])
        print(f'{tag:14s} {ps:.4f}"/px  bad blob nearest: {best[1]:5d} px (~{2*np.sqrt(best[1]/np.pi)*ps:.2f}" diam) at {cw.to_string("hmsdms", precision=2)}, '
              f'{C.separation(cw).arcsec:.2f}" from nominal; brightest finite px {np.nanmax(sub):.3g} MJy/sr at {C.separation(pk).arcsec:.2f}"')
    else:
        print(f'{tag:14s} {ps:.4f}"/px  no bad px; peak {np.nanmax(sub):.3g} at {pk.to_string("hmsdms", precision=2)} ({C.separation(pk).arcsec:.2f}" from nominal)')
