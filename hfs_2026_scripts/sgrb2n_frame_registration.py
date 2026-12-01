"""One sky frame for slides 4 and 5 of hfs_extreme_2026.html (Sgr B2 N), 2026-11-28. Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Usage:  python sgrb2n_frame_registration.py      (run from anywhere; writes into assets/hfs_builds/)

Slide 4's backdrop is the NSF-proposal figure figures__sgrb2n_filamentaryaccretion.png (= Schworer+ 2019 Fig. 1, 1201 x 835),
shown 768 px tall at left -194.64 px.  Its 2.5" bar is 176 px and its white circle marks the Schworer+ 2019 core position
17:47:19.87 -28:22:18.43 (the same anchor ridge_hfs_overlays.schworer() uses); north up, east left.

  1. figures__SgrB2N_RGB_schworerframe.png: ~/work/sgrb2/alma_lb/figures/SgrB2N_RGB.png (VLA 7 mm / ALMA 3 mm / 1.3 mm,
     2048^2 at 0.015"/px, AVM WCS, north up) resampled onto the Schworer pixel grid through its AVM, so the slide can show it
     with the backdrop's own CSS box.  Checked by cross-correlating the RGB's 1.3 mm (blue) channel, smoothed to 0.4", with
     the figure's 242 GHz (green) channel.  Result (2026-11-28): NCC 0.667 at the AVM position; the optimum is broad
     (+0.06" W, +0.24" S, NCC 0.686) because the figure's hub is saturated and line-contaminated, so it is not applied.
     Instead the RGB's 1.3 mm and 3 mm peaks, smoothed to 0.4", sit within 0.04" of the coordinate the circle marks.
     The published SVG (colloquium_assets/schworer2019_fig1.svg) draws the bar with stroke-linecap:butt, so the 176 px
     run is the bar length (a free-scale fit is degenerate and was discarded).
  2. schworer_fig1_scalebar.png: the figure's own 2.5" / 0.1 pc bar and labels as a white RGBA overlay (alpha = the
     pixel's minimum channel), placed over the backdrop's bar so it survives the RGB build and slide 5.
  3. The Budaiev+ 2026 panels of slide 5 (assets/hfs_builds/sgrb2n_*_budaiev2026.png, 1000 x 956, one shared frame) are
     placed by fitting scale + shift of the 3 mm panel against the RGB's 3 mm (green) channel, which is the same ALMA
     Band 3 long-baseline continuum; orange contours, the bar and the frame are masked; both images are high-passed
     (minus a 10 px Gaussian) so the different stretches do not matter.  Result: 48.94 px/arcsec, NCC 0.75 (at the scale
     of the 249 px bar, 49.80 px/arcsec, NCC 0.56); free x / y scales agree to 0.1%.  Prints the slide-5 CSS box.
"""
import os
import numpy as np
from PIL import Image
import pyavm
from astropy.coordinates import SkyCoord
from scipy.ndimage import map_coordinates, gaussian_filter
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
A = os.path.join(ROOT, 'assets', 'hfs_builds')
SCHW = os.path.join(A, 'figures__sgrb2n_filamentaryaccretion.png')
RGB = os.path.join(A, 'figures__SgrB2N_RGB.png')
BUD = os.path.join(ROOT, 'assets', 'hfs_builds', 'sgrb2n_3mm_budaiev2026.png')
CORE = SkyCoord('17h47m19.87s -28d22m18.43s')

SW, SH = 1201, 835
CX, CY = 467.0, 488.5                  # core circle centre (pixel-centre coords), measured
PS = 2.5 / 176.                        # arcsec per figure px (bar 176 px at y 770-773, x 994-1169)
K = 768. / SH                          # slide px per figure px
L = -194.63                            # slide left of the backdrop (CSS)


def to_slide(X, Y):
    return L + K * (X + 0.5), K * (Y + 0.5)


# ---------- 1. RGB on the Schworer grid ----------
avm = pyavm.AVM.from_image(RGB)
w = avm.to_wcs()
rgb = np.asarray(Image.open(RGB).convert('RGB')).astype(float)
RH = rgb.shape[0]
assert abs(abs(w.wcs.cdelt[0]) * 3600 - 0.015) < 1e-6 and np.allclose(w.wcs.get_pc(), np.eye(2))
RP = abs(w.wcs.cdelt[0]) * 3600        # arcsec per RGB px
cx, cy = (float(v) for v in w.world_to_pixel(CORE))
C0, R0 = cx, RH - 1 - cy               # core in PNG (col, row)


def schw_to_rgb(X, Y, dx=0., dy=0.):
    """RGB (col, row) of figure px (X, Y); dx, dy shift the figure in arcsec (+x west, +y south)."""
    return C0 + ((X - CX) * PS + dx) / RP, R0 + ((Y - CY) * PS + dy) / RP


YY, XX = np.mgrid[0:SH, 0:SW].astype(float)
col, row = schw_to_rgb(XX, YY)
out = np.dstack([map_coordinates(rgb[..., i], [row, col], order=3, mode='constant', cval=0) for i in range(3)])
o1 = os.path.join(A, 'figures__SgrB2N_RGB_schworerframe.png')
Image.fromarray(out.clip(0, 255).round().astype(np.uint8)).save(o1)
print(f'1. {o1}: core at RGB px ({C0:.1f}, {R0:.1f}); {PS / RP:.4f} RGB px per figure px')

# check: 242 GHz (figure green) vs RGB 1.3 mm (blue) smoothed to 0.4"
sch = np.asarray(Image.open(SCHW).convert('RGB')).astype(float)
g = sch[..., 1].copy()
bad = sch.min(2) > 200                                  # circle, bar, labels
bad[int(.85 * SH):, int(.8 * SW):] = True
bad = gaussian_filter(bad.astype(float), 2) > 0.01
blue = gaussian_filter(rgb[..., 2], 0.4 / 2.355 / RP)


def ncc(p):
    c, r = schw_to_rgb(XX, YY, *p)
    m = map_coordinates(blue, [r, c], order=1, mode='constant', cval=np.nan)
    ok = ~bad & np.isfinite(m)
    a, b = g[ok] - g[ok].mean(), m[ok] - m[ok].mean()
    return -(a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum())


grid = [(ncc((dx, dy)), dx, dy) for dx in np.arange(-0.6, 0.61, 0.1) for dy in np.arange(-0.6, 0.61, 0.1)]
f0 = min(grid)
res = minimize(ncc, f0[1:], method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-5))
print(f'   check: NCC at the AVM position {-ncc((0, 0)):.3f}; best {-res.fun:.3f} for a figure shift of '
      f'{res.x[0]:+.3f}" (+ = west), {res.x[1]:+.3f}" (+ = south)')

# ---------- 2. the figure's scale bar as an overlay ----------
x0, x1, y0, y1 = 988, 1176, 728, 821
cut = sch[y0:y1, x0:x1]
alpha = np.clip((cut.min(2) - 8) / (255 - 8), 0, 1)
bar = np.dstack([np.full(cut.shape[:2], 255.), np.full(cut.shape[:2], 255.), np.full(cut.shape[:2], 255.), 255 * alpha])
o2 = os.path.join(A, 'schworer_fig1_scalebar.png')
Image.fromarray(bar.round().astype(np.uint8), 'RGBA').save(o2)
bx, by = to_slide(x0 - 0.5, y0 - 0.5)
print(f'2. {o2}: CSS left {bx:.2f}px top {by:.2f}px width {(x1 - x0) * K:.2f}px height {(y1 - y0) * K:.2f}px')

# ---------- 3. Budaiev+ 2026 frame ----------
bud = np.asarray(Image.open(BUD).convert('RGB')).astype(float)
BH, BW = bud.shape[:2]
gray = bud.mean(2)
bm = (np.ptp(bud, 2) > 12) | (bud.min(2) > 235)       # orange contours, bar + labels
bm[int(.85 * BH):, int(.7 * BW):] = True
bm[:12, :] = bm[-12:, :] = True; bm[:, :12] = bm[:, -12:] = True; bm[-40:, :60] = True   # ticks, beam
bm = gaussian_filter(bm.astype(float), 1.5) > 0.01
s0 = (1 / 49.8) / RP                   # from the 5" bar = 249 px
gray = gray - gaussian_filter(gray, 10)
green = rgb[..., 1] - gaussian_filter(rgb[..., 1], 10 * s0)
VV, UU = np.mgrid[0:BH, 0:BW].astype(float)


def bud_to_rgb(p, U, V):
    s, u0, v0 = p                       # RGB px per Budaiev px; Budaiev px of the core
    return C0 + s * (U - u0), R0 + s * (V - v0)


def ncc_b(p, sm=0.):
    c, r = bud_to_rgb(p, UU, VV)
    src = gaussian_filter(green, sm) if sm else green
    m = map_coordinates(src, [r, c], order=1, mode='constant', cval=np.nan)
    ok = ~bm & np.isfinite(m)
    a, b = gray[ok] - gray[ok].mean(), m[ok] - m[ok].mean()
    return -(a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum())


coarse = min((ncc_b((s0, u, v), 3), u, v) for u in range(300, 701, 10) for v in range(250, 651, 10))
p = minimize(lambda q: ncc_b(q, 1.5), (s0, coarse[1], coarse[2]), method='Nelder-Mead',
             options=dict(xatol=1e-3, fatol=1e-6)).x
p = minimize(ncc_b, p, method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-6)).x
s, u0, v0 = p
print(f'3. Budaiev 3 mm panel: NCC {-ncc_b(p):.3f}; {1 / (s * RP):.2f} px/arcsec (bar says 49.80); core at panel px '
      f'({u0:.1f}, {v0:.1f})')
# Budaiev px -> figure px -> slide
fx = lambda U: CX + s * (U - u0) * RP / PS
fy = lambda V: CY + s * (V - v0) * RP / PS
left, top = to_slide(fx(-0.5) - 0.5, fy(-0.5) - 0.5)
right, bot = to_slide(fx(BW - 0.5) - 0.5, fy(BH - 0.5) - 0.5)
print(f'   slide-5 stack: left {left:.2f}px top {top:.2f}px width {right - left:.2f}px height {bot - top:.2f}px')
cs = to_slide(CX, CY)
print(f'   core on the slide: ({cs[0]:.1f}, {cs[1]:.1f})')
