"""Coadd SPHEREx fractional residual maps (dI/I after star removal, >6' background removed) per wavelength band."""
import sys, glob, os; sys.path.insert(0, '.')
import numpy as np, warnings; warnings.filterwarnings('ignore')
from astropy import log; log.setLevel('ERROR')
from astropy.io import fits; from astropy.wcs import WCS
from astropy.coordinates import SkyCoord; import astropy.units as u
from scipy.ndimage import map_coordinates, median_filter, gaussian_filter, binary_dilation
from multiprocessing import Pool
SPX = '/tmp/claude-0/s/147542632975/scratchpad/spx/'
BOX = {'C1': (358.40, 357.90, -4.09, -3.58), 'C2': (357.80, 357.30, 5.31, 5.82)}
BANDS = [(0.74, 1.1), (1.1, 1.6), (1.6, 2.5), (2.5, 5.1)]
PIX = 12.0
def grid(cl):
    l0, l1, b0, b1 = BOX[cl]; nx = int((l0-l1)*3600/PIX); ny = int((b1-b0)*3600/PIX)
    l = l0 - (np.arange(nx)+0.5)*PIX/3600; b = b0 + (np.arange(ny)+0.5)*PIX/3600
    return l, b
GC = {}
for cl in BOX:
    l, b = grid(cl); L, B = np.meshgrid(l, b); c = SkyCoord(L*u.deg, B*u.deg, frame='galactic').icrs; GC[cl] = c
def one(args):
    cl, f = args
    try:
        h = fits.open(f); img = h['IMAGE'].data.astype(float) - h['ZODI'].data.astype(float)
        flg = h['FLAGS'].data; var = h['VARIANCE'].data; H = h['IMAGE'].header
        w = WCS(H); ww = WCS(H, fobj=h, key='W')
    except Exception:
        return None
    ny, nx = img.shape
    if nx < 150 or ny < 150: return None
    bad = ((flg & ~(1 << 21)) != 0) | ~np.isfinite(img) | ~np.isfinite(var)
    f0 = np.where(bad, np.nan, img); tmp = np.where(bad, np.nanmedian(f0), f0)
    med = median_filter(tmp, size=9); resid = tmp - med; mad = 1.4826*np.median(np.abs(resid[~bad]))
    star = binary_dilation(resid > 5*mad, iterations=1) | bad
    s2 = np.where(star, np.nanmedian(np.where(star, np.nan, tmp)), tmp)
    sm = median_filter(s2, size=9); bg = median_filter(sm, size=61)
    good = ~star
    num = gaussian_filter(np.where(good, sm - bg, 0), 2.0); den = gaussian_filter(good.astype(float), 2.0)
    frac = num/np.maximum(den, 1e-3)/np.median(sm)          # fractional residual, ~25" smoothing
    frac[den < 0.4] = np.nan; frac[:12] = frac[-12:] = np.nan; frac[:, :12] = frac[:, -12:] = np.nan
    x, y = w.world_to_pixel(GC[cl])
    v = map_coordinates(frac, [y, x], order=1, cval=np.nan)
    lam = float(np.nanmedian(ww.pixel_to_world_values(np.array([nx/2]), np.array([ny/2]))[0]))
    return cl, lam, v.astype(np.float32)
if __name__ == '__main__':
    jobs = [(cl, f) for cl in BOX for f in sorted(glob.glob(f'{SPX}{cl}/*.fits'))]
    with Pool(4) as p: out = [o for o in p.map(one, jobs, chunksize=4) if o]
    for cl in BOX:
        acc = {}
        for bi, (lo, hi) in enumerate(BANDS):
            vs = [o[2] for o in out if o[0] == cl and lo <= o[1] < hi]
            st = np.array(vs); n = np.sum(np.isfinite(st), 0)
            acc[f'band{bi}'] = np.where(n >= 3, np.nanmean(st, 0), np.nan); acc[f'n{bi}'] = n
            print(cl, (lo, hi), len(vs), 'exposures')
        l, b = grid(cl); np.savez(f'spherex_maps_{cl}.npz', l=l, b=b, **acc)
