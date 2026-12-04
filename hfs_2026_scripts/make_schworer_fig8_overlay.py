"""Slide 5 (5-inflow-rates-sgrb2n-vs-meeting) of hfs_extreme_2026.html, step 2 (URL /1): Schworer+ 2019 Fig. 8 registered on the backdrop.

Adam (2026-12-03): "5-inflow-rates-sgrb2n-vs-meeting/1: match the overlay figure spatially to the background image."

Backdrop: figures__sgrb2n_filamentaryaccretion.png (= Schworer+ 2019 Fig. 1, 1201 x 835), north up, its core circle at pixel
(467.0, 488.5) = 17:47:19.87 -28:22:18.43 and 2.5" = 176 px (constants from sgrb2n_frame_registration.py).
Fig. 8 (assets/cmz_papers/schworer2019_fig8.jpg, 1300 x 1084): north up; its axes are fitted from the tick marks outside the frame
(22 Dec ticks every 0.6", labels -28:22:12.0 ... 21.0 on every 5th; 14 RA ticks, 17:47:20.04 and 19.68 five ticks apart).

The output is Fig. 8 resampled onto the backdrop's own pixel grid (so the slide shows it in the backdrop's CSS box), as an overlay:
the figure's white paper and its gray continuum are made transparent; the filament dashes (with their black outlines), the black
dashed filament (drawn white here, so it shows on the black sky) and the white core circles are kept.  The frame, ticks, legend (redrawn in HTML on the slide), beam and 0.1 pc bar
are dropped (the backdrop has its own 2.5" = 0.1 pc bar).

Output: assets/hfs_builds/schworer2019_fig8_schworerframe.png (RGBA, 1201 x 835)
"""
import os
import numpy as np
from PIL import Image
from scipy import ndimage
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
F8 = os.path.join(ROOT, 'assets', 'cmz_papers', 'schworer2019_fig8.jpg')
SCHW = os.path.join(ROOT, 'assets', 'hfs_builds', 'figures__sgrb2n_filamentaryaccretion.png')
OUT = os.path.join(ROOT, 'assets', 'hfs_builds', 'schworer2019_fig8_schworerframe.png')

# backdrop frame (sgrb2n_frame_registration.py)
SW, SH = 1201, 835
CX, CY = 467.0, 488.5
PS = 2.5 / 176.                                    # arcsec per backdrop px

COS = np.cos(np.radians(-(28 + 22 / 60 + 18.43 / 3600)))
FRAME = (277, 949, 1181, 47)                       # Fig. 8 frame lines: left x, bottom y, right x, top y (measured)


def runs(v):
    idx = np.nonzero(v)[0]
    out, st, pr = [], idx[0], idx[0]
    for i in idx[1:]:
        if i != pr + 1:
            out.append((st + pr) / 2); st = i
        pr = i
    return np.array(out + [(st + pr) / 2])


def fig8_axes(gray):
    """Return (x_core, y_core, px/arcsec in x, px/arcsec in y) of the Schworer core 17:47:19.87 -28:22:18.43 in Fig. 8 pixels."""
    dark = gray < 110
    ty = runs(dark[:, 255:274].sum(1) >= 8)          # Dec ticks, outside the left frame
    tx = runs(dark[953:975, :].sum(0) >= 8)          # RA ticks, outside the bottom frame
    assert len(ty) == 22 and len(tx) == 14, (len(ty), len(tx))
    ky, kx = np.arange(len(ty)), np.arange(len(tx))
    by = np.polyfit(ky, ty, 1); bx = np.polyfit(kx, tx, 1)
    # labelled: Dec -28:22:12.0 on tick 2 (y 159.5), 15.0 / 18.0 / 21.0 on 7 / 12 / 17; RA 20.04 s on tick 4 (x 579), 19.68 s on tick 9 (x 898)
    sy = by[0] / 0.6                                 # px per arcsec (Dec)
    sx = 5 * bx[0] / (0.36 * 15 * COS)               # px per arcsec (RA, on the sky)
    y_core = np.polyval(by, 2) + (18.43 - 12.0) * sy
    x_core = np.polyval(bx, 4) + (20.04 - 19.87) * 15 * COS * sx
    rms = max(np.abs(ty - np.polyval(by, ky)).max(), np.abs(tx - np.polyval(bx, kx)).max())
    return x_core, y_core, sx, sy, rms


def overlay_rgba(rgb):
    """Fig. 8 -> RGBA with the paper and the gray continuum transparent."""
    H, W = rgb.shape[:2]
    mx, mn = rgb.max(2), rgb.min(2)
    sat = mx - mn
    inside = np.zeros((H, W), bool)
    inside[FRAME[3] + 4:FRAME[1] - 3, FRAME[0] + 4:FRAME[2] - 3] = True
    inside[:175, :] = False                          # legend
    inside[840:, :420] = False                       # beam box
    inside[840:, 960:] = False                       # 0.1 pc bar + label
    colored = (sat > 70) & inside
    # gray continuum: smooth, large; the outlines and dashed lines are thin and survive no 9-px opening
    d = np.where(sat < 40, 255. - mx, 0.)
    cont = ndimage.grey_opening(d, size=(9, 9))
    near_col = ndimage.binary_dilation(colored, iterations=5)
    outl = near_col & (mx < 140) & inside            # the dashes' black outlines
    black_dash = (d > 150) & (cont < 40) & ~near_col & inside
    black_dash = ndimage.binary_opening(black_dash, iterations=1) | (black_dash & ndimage.binary_dilation(ndimage.binary_opening(black_dash, iterations=1), iterations=2))
    # white core circles and the hub dot: small white regions closed by a black ring
    white = (mn > 215) & inside
    lab, n = ndimage.label(white)
    sizes = ndimage.sum(np.ones_like(lab), lab, np.arange(1, n + 1))
    dots = np.isin(lab, np.nonzero((sizes > 15) & (sizes < 900))[0] + 1)
    ring = ndimage.binary_dilation(dots, iterations=4) & (mx < 150) & ~colored
    keep = colored | outl | black_dash | ring
    # antialiased edge: within 1 px of the kept pixels, colour-to-alpha against the white paper
    band = ndimage.binary_dilation(keep, iterations=1) & inside & ~dots
    a_ctw = np.clip((255. - rgb.min(2)) / 255., 0, 1)
    a_ctw = np.maximum(a_ctw, np.clip(sat / 255. * 2, 0, 1))
    alpha = np.where(keep, 1., np.where(band, a_ctw, 0.))
    alpha[dots] = 1.
    col = rgb.copy()
    e = band & ~keep & (alpha > 0)
    col[e] = np.clip((rgb[e] - 255. * (1 - alpha[e, None])) / alpha[e, None], 0, 255)
    col[dots] = 255.
    wd = ndimage.binary_dilation(black_dash, iterations=1) & ~near_col   # the black dashed filament, drawn white
    alpha[wd] = np.maximum(alpha[wd], np.clip((255. - mx[wd]) / 255., 0, 1))
    col[wd] = 235.
    return np.dstack([col, alpha * 255.])


if __name__ == '__main__':
    f8 = np.asarray(Image.open(F8).convert('RGB')).astype(float)
    xc, yc, sx, sy, rms = fig8_axes(f8.mean(2))
    print(f'Fig. 8 axes: {sx:.2f} px/" (RA), {sy:.2f} px/" (Dec); tick-fit residual max {rms:.2f} px; core at ({xc:.1f}, {yc:.1f})')
    wl = (f8.min(2) > 230); wl[:, :680] = False; wl[:, 780:] = False; wl[:540] = False; wl[640:] = False
    lab, n = ndimage.label(wl); sz = ndimage.sum(np.ones_like(lab), lab, np.arange(1, n + 1))
    k = np.argmin(np.where(sz < 900, np.abs(sz - 150), 1e9)) + 1
    dy, dx = ndimage.center_of_mass(lab == k)
    print(f'  hub dot drawn at ({dx:.1f}, {dy:.1f}): {(dx - xc) / sx:+.3f}" x, {(dy - yc) / sy:+.3f}" y from the axes position')

    rgba = overlay_rgba(f8)
    # backdrop px -> Fig. 8 px (both north up, east left)
    YY, XX = np.mgrid[0:SH, 0:SW].astype(float)
    u = xc + (XX - CX) * PS * sx
    v = yc + (YY - CY) * PS * sy
    pm = rgba[..., :3] * rgba[..., 3:4] / 255.
    res = [map_coordinates(pm[..., i], [v, u], order=1, mode='constant', cval=0) for i in range(3)]
    a = map_coordinates(rgba[..., 3], [v, u], order=1, mode='constant', cval=0)
    col = np.dstack(res) / np.maximum(a[..., None] / 255., 1e-6)
    out = np.dstack([np.clip(col, 0, 255), np.clip(a, 0, 255)]).round().astype(np.uint8)
    out[..., :3][out[..., 3] == 0] = 0
    Image.fromarray(out).save(OUT, optimize=True)
    print(OUT, os.path.getsize(OUT) // 1024, 'kB')

    # check: Fig. 8's gray continuum vs the backdrop's green (dust) channel, as a function of a shift of Fig. 8 (arcsec)
    sch = np.asarray(Image.open(SCHW).convert('RGB')).astype(float)
    g = sch[..., 1]
    cont = ndimage.grey_opening(np.where(f8.max(2) - f8.min(2) < 40, 255. - f8.max(2), 0.), size=(9, 9))
    cont[:175] = 0
    bad = (sch.min(2) > 200); bad[int(.85 * SH):, int(.8 * SW):] = True
    bad = gaussian_filter(bad.astype(float), 2) > 0.01

    def ncc(p):
        m = map_coordinates(gaussian_filter(cont, 2), [v + p[1] * sy, u + p[0] * sx], order=1, mode='constant', cval=np.nan)
        ok = ~bad & np.isfinite(m) & (np.hypot(XX - CX, YY - CY) * PS < 3.0)
        aa, bb = g[ok] - g[ok].mean(), m[ok] - m[ok].mean()
        return -(aa * bb).sum() / np.sqrt((aa * aa).sum() * (bb * bb).sum())

    best = minimize(ncc, (0., 0.), method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-6))
    print(f'  continuum check (r < 3"): NCC {-ncc((0, 0)):.3f} as placed; best {-best.fun:.3f} for a Fig. 8 shift of '
          f'{best.x[0]:+.3f}" (+ = west), {best.x[1]:+.3f}" (+ = south)')
