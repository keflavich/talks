"""Register assets/Wd1_lw_composite_onsky.png (EWOCS NIRCam long-wavelength composite of Westerlund 1, no WCS in the file)
against Gaia DR3, for the slide-2 proto-cluster build (2026-12-02).

Stars are local maxima of the PNG's luminance; Gaia DR3 G < 19 within 4.5' of Wd1 is in GAIA (VizieR asu-tsv, CfA mirror).
A brute-force search over pixel scale, rotation and parity cross-correlates the two point sets on a 0.5" grid; the best
solution is refined by a least-squares similarity transform on matched pairs.  Writes the TAN WCS to wd1_onsky_wcs.hdr.

    python register_wd1_png.py GAIA.tsv
"""
import os, sys
import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
import astropy.units as u

HERE = os.path.dirname(os.path.abspath(__file__))
PNG = os.path.join(HERE, '..', '..', 'assets', 'Wd1_lw_composite_onsky.png')
Image.MAX_IMAGE_PIXELS = None
C0 = SkyCoord(251.7667, -45.8514, unit='deg')

im = np.asarray(Image.open(PNG).convert('RGBA')).astype(float)
L = im[..., :3].mean(-1); A = im[..., 3]
ny, nx = L.shape
Ls = ndi.gaussian_filter(L, 1.5)
bg = ndi.median_filter(Ls[::4, ::4], 15); bg = ndi.zoom(bg, 4, order=1)[:ny, :nx]
D = Ls - bg
pk = (D == ndi.maximum_filter(D, 11)) & (D > 25) & (ndi.minimum_filter(A, 15) > 200)
yy, xx = np.nonzero(pk)
o = np.argsort(-D[yy, xx])[:900]
yy, xx = yy[o].astype(float), xx[o].astype(float)
print('PNG peaks', len(xx))

rows = [l.split('\t') for l in open(sys.argv[1]) if l[:1].isdigit()]
g = np.array([[float(r[0]), float(r[1]), float(r[2])] for r in rows if len(r) >= 3 and r[2].strip()])
gs = SkyCoord(g[:, 0], g[:, 1], unit='deg')
off = C0.spherical_offsets_to(gs)
gx, gy = off[0].to(u.arcsec).value, off[1].to(u.arcsec).value     # east, north
sel = g[:, 2] < 18
print('Gaia stars', sel.sum())

B, H = 0.5, 300.
nb = int(2 * H / B)
def grid(x, y):
    m = np.zeros((nb, nb))
    i = ((x + H) / B).astype(int); j = ((y + H) / B).astype(int)
    k = (i >= 0) & (i < nb) & (j >= 0) & (j < nb)
    np.add.at(m, (j[k], i[k]), 1)
    return ndi.gaussian_filter(m, 1.0)
G = np.fft.rfft2(grid(gx[sel], gy[sel]))
px, py = xx - nx / 2, (ny / 2 - yy)                                  # image right, image up
best = None
for parity in (1, -1):                                               # 1: east = left (sky view)
    for th in np.arange(-6, 6.01, 1.0):
        c, s_ = np.cos(np.radians(th)), np.sin(np.radians(th))
        for sc in np.geomspace(0.04, 0.5, 120):
            ex, ey = -parity * px * sc, py * sc                       # east, north before rotation
            ex, ey = c * ex - s_ * ey, s_ * ex + c * ey
            P = np.fft.rfft2(grid(ex, ey))
            cc = np.fft.irfft2(G * np.conj(P), s=(nb, nb))
            k = np.unravel_index(np.argmax(cc), cc.shape)
            v = cc[k] / (cc.std() + 1e-9)
            if best is None or v > best[0]:
                best = (v, parity, th, sc, k)
v, parity, th, sc, k = best
dj, di = [(kk if kk < nb / 2 else kk - nb) * B for kk in k]
print(f'best: score {v:.1f} parity {parity} rot {th:.1f} deg scale {sc:.4f}"/px shift E {di:.1f}" N {dj:.1f}"')

# refine: similarity transform on matches within 1"
c, s_ = np.cos(np.radians(th)), np.sin(np.radians(th))
ex, ey = -parity * px * sc, py * sc
ex, ey = c * ex - s_ * ey + di, s_ * ex + c * ey + dj
from scipy.spatial import cKDTree
for rad in (1.5, 0.8, 0.5):
    d, j = cKDTree(np.c_[gx, gy]).query(np.c_[ex, ey])
    m = d < rad
    # fit [E, N] = a*[x', y'] rotated + t with x' = -parity*px
    X = np.c_[-parity * px[m], py[m]]
    Y = np.c_[gx[j[m]], gy[j[m]]]
    M = np.zeros((2 * m.sum(), 4)); M[0::2, 0] = X[:, 0]; M[0::2, 1] = -X[:, 1]; M[0::2, 2] = 1
    M[1::2, 0] = X[:, 1]; M[1::2, 1] = X[:, 0]; M[1::2, 3] = 1
    sol, *_ = np.linalg.lstsq(M, Y.ravel(), rcond=None)
    a, b, tx, ty = sol
    ex = a * (-parity * px) - b * py + tx
    ey = b * (-parity * px) + a * py + ty
    res = np.hypot(ex[m] - gx[j[m]], ey[m] - gy[j[m]])
    print(f'  r<{rad}": {m.sum()} matches, scale {np.hypot(a, b):.5f}"/px rot {np.degrees(np.arctan2(b, a)):.2f} deg, rms {np.sqrt((res**2).mean()):.3f}"')
scale, rot = np.hypot(a, b), np.degrees(np.arctan2(b, a))
# pixel (nx/2, ny/2) sits at offset (tx, ty) from C0
cen = C0.spherical_offsets_by(tx * u.arcsec, ty * u.arcsec)
w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [cen.ra.deg, cen.dec.deg]
w.wcs.crpix = [nx / 2 + 1, ny / 2]       # FITS pixel where dx = dy = 0: FITS x = col + 1, FITS y = ny - row (array flipud = FITS order)
cr, sr = np.cos(np.radians(rot)), np.sin(np.radians(rot))
# intermediate xi = east offset, eta = north offset: CD1_1 = dE/dx = -parity*a, CD1_2 = dE/dy = -b, CD2_1 = dN/dx = -parity*b, CD2_2 = a
w.wcs.cd = np.array([[-parity * a, -b], [-parity * b, a]]) / 3600.
w.to_header().totextfile(os.path.join(HERE, 'wd1_onsky_wcs.hdr'), overwrite=True)
# check with the WCS: matched stars
xpix = xx[m] + 1; ypix = ny - yy[m]
wc = w.pixel_to_world(xpix - 1, ypix - 1)
print('WCS check rms ["]:', np.sqrt((wc.separation(gs[j[m]]).arcsec ** 2).mean()).round(3), ' field', (nx * scale / 60).round(2), 'x', (ny * scale / 60).round(2), "arcmin")
