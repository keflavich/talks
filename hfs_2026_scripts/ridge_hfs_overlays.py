"""Spatially matched overlays for slide 0.1.1 of hfs_extreme_2026.html (used by make_ridge_column.py modes hfs1, hfs2).

  W51-IRS2: ALMA-IMF 12 m N2H+ 1-0 three-colour image, colloquium_assets/W51-IRS2_B3_spw0_12M_n2hp.image.rgb.png,
            made by ~/work/alma-imf/analysis/n2hp_pretty_pictures.py (B / G / R = moment-0 slabs over 46-52 / 52-58 /
            59-65 km/s; a centred crop of the cube grid, drawn with origin='lower', no axes).
            The PNG carries no WCS, so its scale and offset on the cube grid are fit by cross-correlating its summed RGB
            with the N2H+ peak-intensity map of the same cube (~/work/alma-imf/collapsed_quicklooks/max/
            W51-IRS2_B3_spw0_12M_n2hp_max.fits, 2016 x 2016 px of 0.1"), both high-pass filtered.  Run this file to refit.
            Fit of 2026-11-28 (N2HP_FIT): 2.5419 / 2.5451 PNG px per cube px in x / y (equal to 0.1%), PNG centre within
            1 cube px (0.1") of the cube centre, as a centred crop should be; correlation 0.30, falling to 0.27 for a 0.4%
            change of scale and to 0.29 for a 2-px shift.
  Sgr B2 N: Schworer+ 2019 (A&A 628, A6) Fig. 1, colloquium_assets/schworer2019_fig1.svg: green 242 GHz continuum,
            red CH3OCHO, blue C2H5CN (peak intensities).  No axes: the white circle is 'the central core' at
            17:47:19.87 -28:22:18.43 (caption) and the scale bar is 2.5"; both are measured on a rsvg-convert rendering.
            North up, east left assumed (the N2 core sits ~5" north of the hub, as in the ALMA 3 mm mosaic).
Panel coordinates are those of make_ridge_column.py: X = HALF - (x + 0.5) PIX, Y = -HALF + (y + 0.5) PIX for pixel
(x, y) of the panel's TAN grid w (east = +X, drawn to the left).
"""
import os, shutil, subprocess, tempfile
import numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord

HERE = os.path.dirname(os.path.abspath(__file__))
N2HP_PNG = os.path.join(HERE, '..', 'colloquium_assets', 'W51-IRS2_B3_spw0_12M_n2hp.image.rgb.png')
N2HP_MAX = '/Users/adam/work/alma-imf/collapsed_quicklooks/max/W51-IRS2_B3_spw0_12M_n2hp_max.fits'
N2HP_BG = (71, 71, 71)                 # PNG colour outside the mosaic
N2HP_FIT = (2.5419, 2.5451, 120.93, 159.86)   # kx, ky [PNG px / cube px], x0, y0 [cube px of PNG px (0, 0), counted from the bottom]
SCHW_SVG = os.path.join(HERE, '..', 'colloquium_assets', 'schworer2019_fig1.svg')
SCHW_CORE = SkyCoord('17h47m19.87s -28d22m18.43s')
SCHW_BAR_ARCSEC = 2.5
Image.MAX_IMAGE_PIXELS = None


def _panel_xy(w, sky, HALF, PIX):
    x, y = w.world_to_pixel(sky)
    return HALF - (np.asarray(x) + 0.5) * PIX, -HALF + (np.asarray(y) + 0.5) * PIX


def n2hp(w, HALF, PIX):
    """RGBA array (row 0 = north) and imshow extent [left, right, bottom, top] in panel pc."""
    a = np.asarray(Image.open(N2HP_PNG).convert('RGB'))
    Hp, Wp = a.shape[:2]
    rgba = np.dstack([a, np.where(np.all(a == N2HP_BG, axis=2), 0, 255).astype(np.uint8)])
    kx, ky, x0, y0 = N2HP_FIT
    wc = WCS(fits.getheader(N2HP_MAX)).celestial
    cols = np.array([-0.5, Wp - 0.5, -0.5, Wp - 0.5])        # TL, TR, BL, BR pixel edges
    rows_b = np.array([Hp - 0.5, Hp - 0.5, -0.5, -0.5])       # same corners, rows counted from the bottom
    sky = wc.pixel_to_world(x0 + cols / kx, y0 + rows_b / ky)
    X, Y = _panel_xy(w, sky, HALF, PIX)
    assert abs(X[0] - X[2]) < 2e-3 and abs(Y[0] - Y[1]) < 2e-3, (X, Y)   # no rotation between the two grids
    return rgba, [X[[0, 2]].mean(), X[[1, 3]].mean(), Y[[2, 3]].mean(), Y[[0, 1]].mean()]


def _render_schworer(width=3000):
    exe = shutil.which('rsvg-convert') or '/Users/adam/mambaforge/bin/rsvg-convert'
    with tempfile.TemporaryDirectory() as td:
        out = os.path.join(td, 'f1.png')
        subprocess.run([exe, '-w', str(width), SCHW_SVG, '-o', out], check=True)
        return np.asarray(Image.open(out).convert('RGB'))


def schworer(w, HALF, PIX, dkpc, crop=3):
    """RGBA array and imshow extent in panel pc, plus the core's panel position."""
    a = _render_schworer()
    H, W = a.shape[:2]
    wh = a.min(2) > 235
    # scale bar: longest horizontal white run in the lower-right corner
    best = (0, 0)
    for y in range(int(0.8 * H), H):
        xs = np.nonzero(wh[y, int(0.7 * W):])[0]
        if len(xs) < 50:
            continue
        runs = np.split(xs, np.nonzero(np.diff(xs) != 1)[0] + 1)
        best = max(best, (max(len(r) for r in runs), y))
    bar = best[0]
    # the core circle: the only white feature outside the scale-bar corner
    m = wh.copy(); m[int(0.85 * H):, int(0.75 * W):] = False
    m[:crop + 2, :] = m[-crop - 2:, :] = False; m[:, :crop + 2] = m[:, -crop - 2:] = False   # thin frame
    ys, xs = np.nonzero(m)
    assert np.ptp(xs) < 40 and np.ptp(ys) < 40, (np.ptp(xs), np.ptp(ys))
    cx, cy = (xs.min() + xs.max()) / 2, (ys.min() + ys.max()) / 2
    pa = bar / SCHW_BAR_ARCSEC                      # rendered px per arcsec
    s = dkpc * 1e3 / 206265.                        # pc per arcsec
    Xc, Yc = _panel_xy(w, SCHW_CORE, HALF, PIX)
    ext = [Xc + (cx - (crop - 0.5)) / pa * s, Xc - ((W - crop - 0.5) - cx) / pa * s,
           Yc - ((H - crop - 0.5) - cy) / pa * s, Yc + (cy - (crop - 0.5)) / pa * s]
    print(f'Schworer Fig. 1: bar {bar} px = {SCHW_BAR_ARCSEC}" -> {W / pa:.2f}" x {H / pa:.2f}"; core at px ({cx:.1f}, {cy:.1f})')
    img = a[crop:H - crop, crop:W - crop]
    return np.dstack([img, np.full(img.shape[:2], 255, np.uint8)]), ext, (float(Xc), float(Yc))


def fit_n2hp(p0=N2HP_FIT, D=3):
    """Refit N2HP_FIT; prints kx, ky, x0, y0 and the correlation."""
    from scipy.ndimage import map_coordinates, gaussian_filter
    from scipy.optimize import minimize
    a = np.asarray(Image.open(N2HP_PNG).convert('RGB')).astype(float)
    g = a.sum(2); g[np.all(a == N2HP_BG, axis=2)] = 0
    G = g[:g.shape[0] // D * D, :g.shape[1] // D * D].reshape(g.shape[0] // D, D, g.shape[1] // D, D).mean((1, 3))
    G = np.flipud(G)                                # row 0 = bottom, as on the cube grid
    mx = np.nan_to_num(np.squeeze(fits.getdata(N2HP_MAX)).astype(float))
    mx = np.arcsinh(np.clip(mx, 0, None) / np.percentile(mx[mx > 0], 90))
    hp = lambda x: x - gaussian_filter(x, 8)
    Gh = hp(G); Gh = (Gh - Gh.mean()) / Gh.std()
    yy, xx = np.mgrid[0:G.shape[0], 0:G.shape[1]]

    def corr(p):
        kx, ky, x0, y0 = p
        smp = map_coordinates(mx, [y0 + (yy * D + D / 2 - 0.5) / ky, x0 + (xx * D + D / 2 - 0.5) / kx], order=1)
        smp = hp(smp); smp = (smp - smp.mean()) / smp.std()
        return (smp * Gh).mean()
    r = minimize(lambda p: -corr(p), p0, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-5, maxiter=600))
    print('N2HP_FIT = (%.4f, %.4f, %.2f, %.2f)   correlation %.4f' % (tuple(r.x) + (-r.fun,)))
    return r.x


if __name__ == '__main__':
    fit_n2hp()
