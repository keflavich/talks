"""IRS2E deep-dive (hfs_extreme_2026.html, slide 12-irs2e-which-source): NIRCam point-source list of the GO 6151 F210M
mosaic, for registering the Chandra ACIS-I data of W51A onto the JWST (Gaia DR3) frame, 2026-12-01.
GO 6151 is public (Adam, 2026-11-30).  Feeds chandra_jwst_register.py.

* F210M i2d (epoch 2025.34, 0.0312"/px), in 1024 px tiles with 48 px overlap:
  photutils Background2D (32 px boxes, 3x3 median filter, sigma-clipped) -> background and rms maps;
  DAOStarFinder on (data - bkg) / rms, FWHM 2.3 px, threshold 5 sigma, sharpness 0.2-1.0, |roundness| < 0.8;
  pixel positions are numpy 0-based (astropy pixel_to_world with origin 0, the convention of WCS.pixel_to_world).
* aperture photometry (r = 3 px, background from the Background2D map) in F210M and, at the same positions, F182M;
  fluxes in mJy (no aperture correction: used for ranking and colours only).
* saturated stars: the i2d cores of the brightest stars are NaN (WHT = 0).  Each NaN blob of 3-3000 px that does not touch
  the mosaic edge becomes a source flagged sat = 1, at the blob centroid (good to ~0.5 px = 15 mas), with the flux of
  the finite pixels in a 6 px ring around the hole as a lower limit for ranking.
* nan_near = number of NaN pixels within 4 px of a DAOStarFinder source (partially saturated / next to a hole).
Writes <outdir>/jwst_f210m_cat.fits.
usage: python -I chandra_jwst_catalog.py <outdir>
"""
import warnings; warnings.filterwarnings('ignore')
import sys, os, time
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table, vstack
from astropy.stats import SigmaClip
from photutils.background import Background2D, MedianBackground
from photutils.detection import DAOStarFinder
from photutils.aperture import CircularAperture, aperture_photometry
from scipy import ndimage

OUT = sys.argv[1]
J = '/Users/adam/work/w51/jwst/jw06151-o001_t003_nircam_clear-{}_i2d.fits'
TILE, PAD, RAP = 1024, 48, 3.0

h10 = fits.open(J.format('f210m'), memmap=True); s10 = h10['SCI']; w = WCS(s10.header); d10 = s10.data
h82 = fits.open(J.format('f182m'), memmap=True); d82 = h82['SCI'].data
assert d82.shape == d10.shape and np.allclose(WCS(h82['SCI'].header).wcs.crval, w.wcs.crval, atol=1e-6)
pixar = s10.header['PIXAR_SR']
tojy = pixar * 1e6 * 1e3                      # MJy/sr * px -> mJy
ny, nx = d10.shape
t0 = time.time()


def tile_phot(d, x0, y0, xs, ys):
    sub = np.array(d[y0:y0 + ys, x0:x0 + xs], float)
    m = ~np.isfinite(sub)
    if m.mean() > 0.9:
        return None
    bk = Background2D(np.where(m, 0, sub), 32, filter_size=3, mask=m, sigma_clip=SigmaClip(3.0),
                      bkg_estimator=MedianBackground(), exclude_percentile=50)
    return sub, m, bk


rows = []
for y0 in range(0, ny, TILE):
    for x0 in range(0, nx, TILE):
        xa, ya = max(0, x0 - PAD), max(0, y0 - PAD)
        xs, ys = min(nx, x0 + TILE + PAD) - xa, min(ny, y0 + TILE + PAD) - ya
        try:
            r10 = tile_phot(d10, xa, ya, xs, ys)
        except ValueError:
            continue
        if r10 is None:
            continue
        sub, m, bk = r10
        snr = np.where(m, 0, (sub - bk.background) / bk.background_rms)
        f = DAOStarFinder(threshold=5.0, fwhm=2.3, sharplo=0.2, sharphi=1.0, roundlo=-0.8, roundhi=0.8, exclude_border=True)
        src = f(snr, mask=m)
        if src is None:
            continue
        x, y = np.asarray(src['xcentroid']), np.asarray(src['ycentroid'])
        own = (x + xa >= x0) & (x + xa < x0 + TILE) & (y + ya >= y0) & (y + ya < y0 + TILE)
        src = src[own]; x, y = x[own], y[own]
        if len(src) == 0:
            continue
        ap = CircularAperture(np.transpose([x, y]), r=RAP)
        f10 = aperture_photometry(np.where(m, 0, sub - bk.background), ap)['aperture_sum'] * tojy
        nn = aperture_photometry(m.astype(float), CircularAperture(np.transpose([x, y]), r=4.0))['aperture_sum']
        try:
            sub82, m82, bk82 = tile_phot(d82, xa, ya, xs, ys)
            f82 = aperture_photometry(np.where(m82, 0, sub82 - bk82.background), ap)['aperture_sum'] * tojy
        except (ValueError, TypeError):
            f82 = np.full(len(x), np.nan)
        t = Table({'x': x + xa, 'y': y + ya, 'f210': np.asarray(f10), 'f182': np.asarray(f82), 'snr_peak': np.asarray(src['peak']),
                   'sharp': np.asarray(src['sharpness']), 'round1': np.asarray(src['roundness1']),
                   'nan_near': np.asarray(nn).round().astype(int), 'sat': np.zeros(len(x), int)})
        rows.append(t)
    print(f'row y0={y0}: {sum(len(r) for r in rows)} sources so far, {time.time() - t0:.0f} s', flush=True)

cat = vstack(rows)

# saturated stars: NaN holes inside the mosaic
nan = ~np.isfinite(np.asarray(d10))
lab, n = ndimage.label(nan)
edge = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
sz = ndimage.sum(nan, lab, np.arange(1, n + 1))
edge = set(edge.tolist())
sat = [k for k in range(1, n + 1) if k not in edge and 3 <= sz[k - 1] <= 3000]
objs = ndimage.find_objects(lab)
srows = []
for k in sat:
    sl = objs[k - 1]
    ys0, xs0 = max(0, sl[0].start - 12), max(0, sl[1].start - 12)
    cut = lab[ys0:sl[0].stop + 12, xs0:sl[1].stop + 12] == k
    yy, xx = np.nonzero(cut)
    cx, cy = xx.mean() + xs0, yy.mean() + ys0
    r0 = np.sqrt(cut.sum() / np.pi)
    dd = np.array(d10[ys0:sl[0].stop + 12, xs0:sl[1].stop + 12], float)
    YY, XX = np.mgrid[:dd.shape[0], :dd.shape[1]]
    rr = np.hypot(XX + xs0 - cx, YY + ys0 - cy)
    ring = (rr > r0) & (rr < r0 + 6) & np.isfinite(dd)
    srows.append((cx, cy, np.nansum(dd[ring]) * tojy, np.nan, np.nan, np.nan, np.nan, int(cut.sum()), 1))
st = Table(rows=srows, names=cat.colnames, dtype=[float, float, float, float, float, float, float, int, int])
cat = vstack([cat, st])
c = w.pixel_to_world(cat['x'], cat['y'])
cat['ra'], cat['dec'] = c.ra.deg, c.dec.deg
cat.meta['comment'] = 'GO 6151 F210M i2d; x, y 0-based numpy pixels; f210/f182 mJy in r=3px apertures (no aperture corr.); sat=1: NaN-core star at hole centroid (f210 = ring flux, lower limit)'
os.makedirs(OUT, exist_ok=True)
cat.write(os.path.join(OUT, 'jwst_f210m_cat.fits'), overwrite=True)
print(f'{len(cat)} sources ({(cat["sat"] == 1).sum()} saturated NaN cores) -> {OUT}/jwst_f210m_cat.fits, {time.time() - t0:.0f} s')
