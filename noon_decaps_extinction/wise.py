"""AllWISE W3/W4 emission toward the Noon+23 clouds, correlated with N_HI and N_H2."""
import sys, glob, json; sys.path.insert(0, '.')
import numpy as np, warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS
from astropy.coordinates import SkyCoord; import astropy.units as u
from scipy.ndimage import map_coordinates, median_filter, gaussian_filter, uniform_filter
from analyze import M
WD = '/tmp/claude-0/s/147542632975/scratchpad/wise/'
PIX_SR = (1.375/206265)**2
DN2MJY = {1: 1.9350e-6/PIX_SR/1e6, 3: 1.8326e-6/PIX_SR/1e6, 4: 5.2269e-5/PIX_SR/1e6}   # Jy/DN -> MJy/sr
CEN = {'C1': (358.149, -3.836), 'C2': (357.549, 5.563)}
PS = 6.0/3600                                     # 6" Galactic grid
def grid(cl, half=0.30):
    l0, b0 = CEN[cl]; n = int(2*half/PS)
    l = l0 + half - (np.arange(n)+0.5)*PS; b = b0 - half + (np.arange(n)+0.5)*PS   # l decreasing (east left)
    return l, b
def wise_on_grid(cl, band):
    l, b = grid(cl); L, B = np.meshgrid(l, b)
    c = SkyCoord(L*u.deg, B*u.deg, frame='galactic').icrs
    acc = np.zeros(L.shape); n = np.zeros(L.shape)
    for f in glob.glob(f'{WD}{cl}_*_w{band}.fits'):
        h = fits.open(f)[0]; w = WCS(h.header); x, y = w.world_to_pixel(c)
        v = map_coordinates(h.data.astype(float), [y, x], order=1, cval=np.nan)
        ok = np.isfinite(v) & (x > 2) & (y > 2) & (x < h.data.shape[1]-3) & (y < h.data.shape[0]-3)
        # match tile zero-points on the overlap
        if n.sum() > 0:
            ov = ok & (n > 0)
            if ov.sum() > 100: v = v - np.median(v[ov] - (acc[ov]/n[ov]))
        acc[ok] += v[ok]; n[ok] += 1
    img = np.where(n > 0, acc/np.maximum(n, 1), np.nan) * DN2MJY[band]
    return l, b, img
def gas_on_grid(cl, key, l, b):
    L, B = np.meshgrid(l, b); Lm, Bm = M[f'{cl}_l'], M[f'{cl}_b']
    ix = (np.mod(L, 360) - Lm[0])/(Lm[1]-Lm[0]); iy = (B - Bm[0])/(Bm[1]-Bm[0])
    v = map_coordinates(M[f'{cl}_{key}'], [iy, ix], order=1, cval=np.nan)
    v[(ix < 0) | (iy < 0) | (ix > len(Lm)-1) | (iy > len(Bm)-1)] = np.nan
    return v
def clean(img, star_box=9, bg_box=61):
    """remove point sources (median filter, ~54") and large-scale background (~6')"""
    f = img.copy(); bad = ~np.isfinite(f); f[bad] = np.nanmedian(f)
    s = median_filter(f, size=star_box)
    bg = median_filter(s, size=bg_box)
    out = s - bg; out[bad] = np.nan
    return out, s
if __name__ == '__main__':
    out = {}
    for cl in ['C1', 'C2']:
        for band in [1, 3, 4]:
            l, b, img = wise_on_grid(cl, band)
            np.save(f'wise_{cl}_w{band}.npy', img)
            print(cl, band, img.shape, 'finite frac %.2f' % np.isfinite(img).mean(), 'median %.2f MJy/sr' % np.nanmedian(img))
        np.save(f'wise_{cl}_lb.npy', np.array([l, b]))
