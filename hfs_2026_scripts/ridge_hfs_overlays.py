"""Spatially matched overlays for slide 3 of hfs_extreme_2026.html (used by make_ridge_column.py modes hfs1, hfs2).

  W51-IRS2: ALMA-IMF 12 m N2H+ 1-0 three-colour image, colloquium_assets/W51-IRS2_B3_spw0_12M_n2hp.image.rgb.png,
            made by ~/work/alma-imf/analysis/n2hp_pretty_pictures.py (B / G / R = moment-0 slabs over 46-52 / 52-58 /
            59-65 km/s; a centred crop of the cube grid, drawn with origin='lower', no axes).
            The PNG carries no WCS, so its scale and offset on the cube grid are fit by cross-correlating its summed RGB
            with the N2H+ peak-intensity map of the same cube (~/work/alma-imf/collapsed_quicklooks/max/
            W51-IRS2_B3_spw0_12M_n2hp_max.fits, 2016 x 2016 px of 0.1"), both high-pass filtered.  Run this file to refit.
            Fit of 2026-11-28 (N2HP_FIT): 2.5419 / 2.5451 PNG px per cube px in x / y (equal to 0.1%), PNG centre within
            1 cube px (0.1") of the cube centre, as a centred crop should be; correlation 0.30, falling to 0.27 for a 0.4%
            change of scale and to 0.29 for a 2-px shift.
  W51-E:    the same for the W51-E 12 m mosaic (same script and velocity slabs), assets/hfs_ridges/
            W51-E_B3_spw0_12M_n2hp.image.rgb.png (local only; the 4680 x 4680 copy dated 2025-09-18), fit to
            W51-E_B3_spw0_12M_n2hp_max.fits.  This PNG keeps its white page and a 5 px black axes frame, so the background
            is everything outside the frame plus the near-white area inside it that touches the frame (white emission
            peaks inside the mosaic are kept), grown by 3 px.  Fit of 2026-11-28 (W51E_FIT): 2.5061 / 2.5060 PNG px per
            cube px, PNG centre within 0.5 cube px of the cube centre; correlation 0.28, the same optimum from a start at
            the frame's own scale (2.541).  The scale implies the 2025 cube was ~2046 px across rather than the 2016 px
            of the peak map, so the fit, not the frame, sets the registration.  In the overlap the two independently
            fit images agree: their high-passed cross-correlation peaks at zero relative shift (0.004 pc steps).
            n2hp_merged (used by make_ridge_column.py) takes each overlap pixel from the field whose centre is nearer,
            as for the continuum, with a 0.15 pc blend; each PNG has its own stretch, so W51-E's channels are first
            quantile-matched to IRS2's over the overlap.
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
W51E_PNG = os.path.join(HERE, '..', 'assets', 'hfs_ridges', 'W51-E_B3_spw0_12M_n2hp.image.rgb.png')
W51E_MAX = '/Users/adam/work/alma-imf/collapsed_quicklooks/max/W51-E_B3_spw0_12M_n2hp_max.fits'
W51E_FIT = (2.5061, 2.5060, 74.05, 74.15)  # as N2HP_FIT, for W51-E
W51E_INNER = (33, 4648)                    # PNG rows / columns inside the axes frame
FIELDS = {'W51-IRS2': (N2HP_PNG, N2HP_MAX), 'W51-E': (W51E_PNG, W51E_MAX)}
SCHW_SVG = os.path.join(HERE, '..', 'colloquium_assets', 'schworer2019_fig1.svg')
SCHW_CORE = SkyCoord('17h47m19.87s -28d22m18.43s')
SCHW_BAR_ARCSEC = 2.5
Image.MAX_IMAGE_PIXELS = None


def _panel_xy(w, sky, HALF, PIX):
    x, y = w.world_to_pixel(sky)
    return HALF - (np.asarray(x) + 0.5) * PIX, -HALF + (np.asarray(y) + 0.5) * PIX


def _fit(field):
    return {'W51-IRS2': N2HP_FIT, 'W51-E': W51E_FIT}[field]


def _bg_mask(a, field):
    """True outside the mosaic, for a uint8 RGB array."""
    if field == 'W51-IRS2':
        return np.all(a == N2HP_BG, axis=2)
    # W51-E: white page, then a 5 px axes frame (PNG px 28-32 and 4648-4652 on every side), then the axes area,
    # white outside the mosaic.  Background = everything outside the frame's inner edge + the near-white regions
    # that touch that edge.
    from scipy.ndimage import label, binary_dilation
    i0, i1 = W51E_INNER
    m = np.ones(a.shape[:2], bool)
    inner = a[i0:i1, i0:i1]
    lab, _ = label((inner.min(2) >= 200) & ((inner.max(2) - inner.min(2)) <= 6))
    edge = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    m[i0:i1, i0:i1] = np.isin(lab, edge[edge > 0])
    return binary_dilation(m, iterations=3)


def n2hp(w, HALF, PIX, field='W51-IRS2'):
    """RGBA array (row 0 = north) and imshow extent [left, right, bottom, top] in panel pc."""
    png, mxf = FIELDS[field]
    a = np.asarray(Image.open(png).convert('RGB'))
    Hp, Wp = a.shape[:2]
    rgba = np.dstack([a, np.where(_bg_mask(a, field), 0, 255).astype(np.uint8)])
    kx, ky, x0, y0 = _fit(field)
    wc = WCS(fits.getheader(mxf)).celestial
    cols = np.array([-0.5, Wp - 0.5, -0.5, Wp - 0.5])        # TL, TR, BL, BR pixel edges
    rows_b = np.array([Hp - 0.5, Hp - 0.5, -0.5, -0.5])       # same corners, rows counted from the bottom
    sky = wc.pixel_to_world(x0 + cols / kx, y0 + rows_b / ky)
    X, Y = _panel_xy(w, sky, HALF, PIX)
    assert abs(X[0] - X[2]) < 2e-3 and abs(Y[0] - Y[1]) < 2e-3, (X, Y)   # no rotation between the two grids
    return rgba, [X[[0, 2]].mean(), X[[1, 3]].mean(), Y[[2, 3]].mean(), Y[[0, 1]].mean()]


def n2hp_merged(w, HALF, PIX, res=0.0025, fields=('W51-E', 'W51-IRS2'), match=True, feather=0.15):
    """W51-E and W51-IRS2 N2H+ RGBs resampled onto one panel grid of res pc; in the overlap each pixel comes from the
    field whose image centre (= cube centre) is nearer, as for the ALMA continuum, blended linearly over `feather` pc
    across the dividing line.  The two PNGs were stretched separately (0.1-99.5 percentile of each image) and the
    W51-E image has the higher noise floor, so with match=True each colour channel of fields[0] is mapped onto
    fields[1] by matching their pixel-value quantiles (0.5-99.9%) over the overlap: a monotonic display stretch.
    Returns RGBA (row 0 = north) and its extent [left, right, bottom, top] in panel pc."""
    from scipy.ndimage import map_coordinates
    ov = [n2hp(w, HALF, PIX, f) for f in fields]
    L = max(o[1][0] for o in ov); R = min(o[1][1] for o in ov)
    B = min(o[1][2] for o in ov); T = max(o[1][3] for o in ov)
    L, R, B, T = min(L, HALF), max(R, -HALF), max(B, -HALF), min(T, HALF)       # only what the panel shows
    nx, ny = int(round((L - R) / res)), int(round((T - B) / res))
    X = L - (np.arange(nx) + 0.5) * (L - R) / nx
    Y = T - (np.arange(ny) + 0.5) * (T - B) / ny
    YY, XX = np.meshgrid(Y, X, indexing='ij')
    cols, cover, dist = [], [], []
    for rgba, (l, r, b, t) in ov:
        Hp, Wp = rgba.shape[:2]
        c = (l - XX) / (l - r) * Wp - 0.5
        rr = (t - YY) / (t - b) * Hp - 0.5
        inside = (c >= 0) & (c <= Wp - 1) & (rr >= 0) & (rr <= Hp - 1)
        alpha = map_coordinates(rgba[..., 3], [rr, c], order=0, mode='constant', cval=0)
        cols.append(np.dstack([map_coordinates(rgba[..., k], [rr, c], order=1, mode='nearest') for k in range(3)]))
        cover.append(inside & (alpha > 127))
        dist.append(np.hypot(XX - (l + r) / 2, YY - (b + t) / 2))
    both = cover[0] & cover[1]
    if match:
        q = np.linspace(0.5, 99.9, 80)
        for k in range(3):
            qa, qb = np.percentile(cols[0][..., k][both], q), np.percentile(cols[1][..., k][both], q)
            cols[0][..., k] = np.interp(cols[0][..., k], qa, qb)
    # weight of fields[0]: 1 where only it covers, 0 where only fields[1] does; across the bisector a ramp
    # (dist1 - dist0 changes by ~2 per pc there, so the ramp is ~feather pc wide)
    wt = np.where(both, np.clip(0.5 + (dist[1] - dist[0]) / (2 * feather), 0, 1), cover[0].astype(float))
    use0 = wt >= 0.5
    out = wt[..., None] * cols[0] + (1 - wt[..., None]) * cols[1]
    a8 = np.where(cover[0] | cover[1], 255, 0)
    print('N2H+ merge: %s covers %.0f%%, %s %.0f%% of the overlay grid (%d x %d at %.4f pc)'
          % (fields[0], 100 * use0.mean(), fields[1], 100 * (cover[1] & ~use0).mean(), nx, ny, res))
    return np.dstack([np.clip(np.round(out), 0, 255), a8]).astype(np.uint8), [L, R, B, T]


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


def fit_n2hp(field='W51-IRS2', p0=None, D=3):
    """Refit N2HP_FIT (W51-IRS2) or W51E_FIT; prints kx, ky, x0, y0 and the correlation."""
    from scipy.ndimage import map_coordinates, gaussian_filter
    from scipy.optimize import minimize
    png, mxf = FIELDS[field]
    p0 = _fit(field) if p0 is None else p0
    a8 = np.asarray(Image.open(png).convert('RGB'))
    a = a8.astype(float)
    g = a.sum(2); g[_bg_mask(a8, field)] = 0
    G = g[:g.shape[0] // D * D, :g.shape[1] // D * D].reshape(g.shape[0] // D, D, g.shape[1] // D, D).mean((1, 3))
    G = np.flipud(G)                                # row 0 = bottom, as on the cube grid
    mx = np.nan_to_num(np.squeeze(fits.getdata(mxf)).astype(float))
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
    print('%s: (%.4f, %.4f, %.2f, %.2f)   correlation %.4f' % ((field,) + tuple(r.x) + (-r.fun,)))
    return r.x


if __name__ == '__main__':
    import sys
    for f in (sys.argv[1:] or ['W51-IRS2', 'W51-E']):
        fit_n2hp(f)
