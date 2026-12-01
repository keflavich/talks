"""Slide 6 of hfs_extreme_2026.html (*-outflow-escape-valve): one multi-scale view of the Sgr B2 N outflow, 2026-11-30.

Adam (TODO on slide 6): "rebuild this slide's figures to merge them.  I want one multi-scale view with the continuum contours,
the SiO 5-4 from Nazar's paper, the SiO 2-1 from ACES, and Nazar's masers all shown."

The slide's MIRI layer (assets/hfs_builds/sgrb2n_miri_sio_budaiev2026.png, the published Budaiev+ 2026 panel) already holds
the ACES SiO 2-1 lobes (red / blue) and the 3 mm continuum (white).  This script puts the two small-scale layers of the
Budaiev+ 2025 zoom figure (assets/hfs_builds/sgrb2n_sio_masers_budaiev2025.png) onto the same sky frame, as a transparent
overlay that the slide zooms into:
  * SiO 5-4, 5-55 km/s (cyan) and 65-115 km/s (magenta): the published contours themselves, lifted out of the figure by color
    and resampled.  (The local long-baseline cube, ~/work/sgrb2/alma_lb/FITS/SgrB2_N_SiO_medsub_cutout.fits, does not
    reproduce them: its 5-55 km/s map is a broad blob on the hot core, presumably line confusion left by the median
    subtraction, and the 65-115 km/s lobe peaks at ~4 sigma.  Nazar's own cube is not on this laptop.)
  * the H2O masers, drawn from the Budaiev+ 2025 catalog (499 masers; ~/work/sgrb2/rgb_2025/
    cat_final_unitless_pb_with_matched_columns.fits, 'velocity' in km/s), colored by velocity.
Registration.  Slide frame (the slide-6 .b2n-stack box, CSS px): the Budaiev+ 2026 panels sit on the long-baseline AVM frame
(hfs_2026_scripts/sgrb2n_frame_registration.py: 48.94 panel px/arcsec shown at 1323.07 / 1000 = 64.7511 CSS
px/arcsec, north up, the core 17:47:19.87 -28:22:18.43 at stack px (686.278, 580.702)); checked here with the long-baseline
3 mm image, whose contours fall on the panel's own white 3 mm contours.  Figure: north up, square pixels; scale and centre
fit to the catalog masers, red ones (> 90 km/s) on red cross pixels and blue ones (< 40 km/s) on blue ones.
Outputs (assets/hfs_builds/, untracked):
  sgrb2n_outflow_overlay_x1.png    RGBA, stack x OX0-OX1, y OY0-OY1 at R px per CSS px; line widths and markers for the
                                   unzoomed stack (the default since 2026-11-30, Adam: "6-outflow-escape-valve/1 should be kept
                                   at the same zoom level as 6-outflow-escape-valve/0")
  sgrb2n_outflow_zoom_overlay.png  the same for the former x1.9 zoom build, with HFS06_ZOOM=1.9 in the environment
  sgrb2n_outflow_maser_cbar.png    the maser velocity color bar
Maser markers (2026-12-01, Adam: "on 6-outflow-escape-valve/1, the circle points obscure the background too much.  let's replace
them with +'s and make them monochrome (just white pluses) instead of showing the velocity"): HFS06_MASERS=plus (the default)
draws white + marks and writes sgrb2n_outflow_overlay_x1_plus.png (or ..._zoom_overlay_plus.png); HFS06_MASERS=velocity gives
the earlier velocity-colored circles under the earlier names, plus the color bar.  HFS06_PLUS_EDGE (CSS px, default 0.35) is a
thin dark rim on the pluses so they stay visible on the white 3 mm contours and bright MIRI emission; 0 for none.
And, with a scratch directory as argv[1], check images there.
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys
import numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
from scipy.ndimage import maximum_filter, gaussian_filter, map_coordinates
from scipy.optimize import minimize
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds')
F_FIG = os.path.join(OUT, 'sgrb2n_sio_masers_budaiev2025.png')
F_MIRI = os.path.join(OUT, 'sgrb2n_miri_sio_budaiev2026.png')
F_B3 = '/Users/adam/work/sgrb2/alma_lb/FITS/sgr_b2m.N.B3.allspw.continuum.r-2.clean1000.image.tt0.pbcor.fits'
F_MAS = '/Users/adam/work/sgrb2/rgb_2025/cat_final_unitless_pb_with_matched_columns.fits'

CORE = SkyCoord('17h47m19.87s -28d22m18.43s')
CX, CY, PXAS = 686.278, 580.702, 64.7511          # core in stack CSS px; CSS px per arcsec
STACK = (1323.07, 1264.85)                         # stack box, CSS px
OX0, OX1, OY0, OY1, R = 440, 1300, 370, 800, 4     # overlay footprint (stack CSS px) and its resolution
ZOOM = float(os.environ.get('HFS06_ZOOM', '1'))    # the slide's zoom (line widths and marker sizes are set for it); was 1.9
MASERS = os.environ.get('HFS06_MASERS', 'plus')    # 'plus' (white +, the default since 2026-12-01) or 'velocity' (colored circles)
PLUS_SIZE, PLUS_LW = 10., 1.3                      # + arm-to-arm and line width, CSS px on the slide
PLUS_EDGE = float(os.environ.get('HFS06_PLUS_EDGE', '0.35'))   # dark rim, CSS px each side
AX = (1, 1028)                                     # the figure's axes frame lines, x and y (figure px)
VMIN, VMAX, VSYS = -25., 155., 64.                 # maser colors: the Budaiev+ 2025 color bar range; systemic, km/s
W, H = (OX1 - OX0) * R, (OY1 - OY0) * R

# ------------------------------------------------------------------ masers; figure registration
t = Table.read(F_MAS)
mc = SkyCoord(t['ra_fit'], t['dec_fit'], unit='deg')
dE, dN = [q.to(u.arcsec).value for q in CORE.spherical_offsets_to(mc)]
vel = np.array(t['velocity'], float)
fig_rgb = np.asarray(Image.open(F_FIG).convert('RGB')).astype(float)
Rr, Gg, Bb = fig_rgb[..., 0], fig_rgb[..., 1], fig_rgb[..., 2]
red = maximum_filter(np.clip(Rr - np.maximum(Gg, Bb), 0, None), 5)
blu = maximum_filter(np.clip(Bb - np.maximum(Rr, Gg), 0, None), 5)
legend = np.zeros(Rr.shape, bool); legend[775:, :430] = True       # legend box, lower left
red[legend] = blu[legend] = 0
ir, ib = vel > 90, vel < 40


def on_axes(x, y):
    return (x > AX[0] + 1) & (x < AX[1] - 1) & (y > AX[0] + 1) & (y < AX[1] - 1)


def score(p):
    s, x0, y0 = p; tot = 0.
    for sel, img in ((ir, red), (ib, blu)):
        x, y = x0 - s * dE[sel], y0 - s * dN[sel]; ok = on_axes(x, y)
        tot += img[np.round(y[ok]).astype(int), np.round(x[ok]).astype(int)].sum()
    return -tot


g0 = min((score((s, x0, y0)), s, x0, y0) for s in np.arange(166, 187, 1.) for x0 in np.arange(492, 553, 3.) for y0 in np.arange(431, 492, 3.))
FS, FX0, FY0 = minimize(score, g0[1:], method='Nelder-Mead', options=dict(xatol=0.05, fatol=1)).x
hits = []
for sel, img in ((ir, red), (ib, blu)):
    x, y = FX0 - FS * dE[sel], FY0 - FS * dN[sel]; ok = on_axes(x, y)
    hits.append((ok.sum(), (img[np.round(y[ok]).astype(int), np.round(x[ok]).astype(int)] > 60).sum()))
print(f'figure: {FS:.2f} px/arcsec, core at figure px ({FX0:.1f}, {FY0:.1f}); red masers on red crosses {hits[0][1]}/{hits[0][0]}, '
      f'blue on blue {hits[1][1]}/{hits[1][0]}; axes field {(AX[1] - AX[0]) / FS:.3f}" square')
k = PXAS / FS                                        # stack CSS px per figure px


def fig_to_stack(fx, fy):
    return CX + k * (fx - FX0), CY + k * (fy - FY0)


bl, bt = fig_to_stack(AX[0], AX[0]); br, bb = fig_to_stack(AX[1], AX[1])
print(f'  the figure field on the stack: left {bl:.2f} top {bt:.2f} width {br - bl:.2f} height {bb - bt:.2f} CSS px = '
      f'left:{100 * bl / STACK[0]:.3f}%; top:{100 * bt / STACK[1]:.3f}%; width:{100 * (br - bl) / STACK[0]:.3f}%; height:{100 * (bb - bt) / STACK[1]:.3f}%')

# ------------------------------------------------------------------ SiO 5-4 contours out of the figure
cy_ = np.clip((np.minimum(Gg, Bb) - Rr - 40) / 120, 0, 1)            # cyan-ness
mg_ = np.clip((np.minimum(Rr, Bb) - Gg - 40) / 120, 0, 1)            # magenta-ness
inside = np.zeros(Rr.shape, bool); inside[AX[0] + 2:AX[1] - 1, AX[0] + 2:AX[1] - 1] = True
for a_ in (cy_, mg_):
    a_[~inside | legend] = 0
print(f'  SiO pixels lifted: cyan {(cy_ > 0.5).sum()}, magenta {(mg_ > 0.5).sum()}')
jj, ii = np.mgrid[0:H, 0:W].astype(float)
fx = FX0 + (OX0 + (ii + 0.5) / R - CX) / k; fy = FY0 + (OY0 + (jj + 0.5) / R - CY) / k
LINE = 1.0 if ZOOM >= 1.9 else 2.0                    # widen the published lines by this many figure px (each side)
cyan = map_coordinates(maximum_filter(cy_, 2 * int(LINE) + 1), [fy, fx], order=1, cval=0)
mag = map_coordinates(maximum_filter(mg_, 2 * int(LINE) + 1), [fy, fx], order=1, cval=0)
lines = np.clip(cyan + mag, 0, 1)
halo = np.clip(gaussian_filter(lines, 1.6 * R / ZOOM) * 3, 0, 1) * 0.6

ov = np.zeros((H, W, 4))
ov[..., 3] = halo                                     # black halo first
for a_, c in ((cyan, (0, 229, 255)), (mag, (255, 61, 245))):
    al = a_; ov[..., :3] = ov[..., :3] * (1 - al[..., None]) + np.array(c) / 255 * al[..., None]
    ov[..., 3] = al + ov[..., 3] * (1 - al)

# ------------------------------------------------------------------ masers on top
cmap = LinearSegmentedColormap.from_list('mas', ['#2b5bff', '#8fd3ff', '#ffffff', '#ffb36b', '#ff3b2f'])
norm = Normalize(VMIN, VMAX)                          # VSYS falls at 49% of the range, so white ~ systemic
mx = (CX - PXAS * dE - OX0) * R - 0.5; my = (CY - PXAS * dN - OY0) * R - 0.5
use = (mx > -20) & (mx < W + 20) & (my > -20) & (my < H + 20)
fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(-0.5, W - 0.5); ax.set_ylim(H - 0.5, -0.5); ax.axis('off'); fig.patch.set_alpha(0)
ax.imshow(ov, interpolation='nearest', extent=(-0.5, W - 0.5, H - 0.5, -0.5))
order = np.argsort(np.abs(vel[use] - VSYS))           # the most shifted masers on top
PT = 72 / 100 * R / ZOOM                              # points per CSS px on the overlay (dpi 100)
if MASERS == 'velocity':
    ax.scatter(mx[use][order], my[use][order], c=vel[use][order], cmap=cmap, norm=norm, s=(8 * R / ZOOM) ** 2, marker='o',
               edgecolors='#000', linewidths=1.2 * R / ZOOM * 0.72, zorder=5)
else:
    import matplotlib.patheffects as pe
    fx_ = [pe.Stroke(linewidth=(PLUS_LW + 2 * PLUS_EDGE) * PT, foreground='#000', alpha=0.75), pe.Normal()] if PLUS_EDGE > 0 else []
    ax.plot(mx[use], my[use], ls='none', marker='+', ms=PLUS_SIZE * PT, mew=PLUS_LW * PT, color='#fff', zorder=5, path_effects=fx_)
F_OV = 'sgrb2n_outflow_zoom_overlay.png' if ZOOM == 1.9 else f'sgrb2n_outflow_overlay_x{ZOOM:g}.png'
if MASERS != 'velocity':
    F_OV = F_OV.replace('.png', '_plus.png')
p = os.path.join(OUT, F_OV)
fig.savefig(p, dpi=100, transparent=True); plt.close(fig)
print(f'masers: {use.sum()} of {len(t)} on the overlay ({on_axes(FX0 - FS * dE, FY0 - FS * dN).sum()} inside the figure field)')
print(f'wrote {os.path.relpath(p, ROOT)} {W} x {H} ({os.path.getsize(p) / 1e3:.0f} kB): stack x {OX0}-{OX1}, y {OY0}-{OY1} at {R} px per CSS px')

if MASERS == 'velocity':
    g = np.linspace(VMIN, VMAX, 880)[None, :].repeat(64, 0)
    p = os.path.join(OUT, 'sgrb2n_outflow_maser_cbar.png'); Image.fromarray((cmap(norm(g))[..., :3] * 255).round().astype(np.uint8)).save(p)
    print(f'wrote {os.path.relpath(p, ROOT)}; {VMIN:.0f} to {VMAX:.0f} km/s, systemic {VSYS:.0f} at {100 * norm(VSYS):.1f}%')

# ------------------------------------------------------------------ checks
if len(sys.argv) > 1:
    wt = WCS(naxis=2); wt.wcs.ctype = ['RA---TAN', 'DEC--TAN']; wt.wcs.crval = [CORE.ra.deg, CORE.dec.deg]
    wt.wcs.crpix = [(CX - OX0) * R + 0.5, (CY - OY0) * R + 0.5]; wt.wcs.cdelt = [-1 / (PXAS * R) / 3600, -1 / (PXAS * R) / 3600]
    h = fits.open(F_B3)[0]; b3 = reproject_interp((np.squeeze(h.data), WCS(h.header).celestial), wt, shape_out=(H, W), order='bilinear')[0]
    b3r = 1.4826 * np.nanmedian(np.abs(b3 - np.nanmedian(b3)))
    km = STACK[0] / 1000
    mi = Image.open(F_MIRI).convert('RGBA').crop((OX0 / km, OY0 / km, OX1 / km, OY1 / km)).resize((W, H), Image.BICUBIC)
    mi.alpha_composite(Image.open(os.path.join(OUT, F_OV)))
    f2 = plt.figure(figsize=(W / 100, H / 100), dpi=100); a2 = f2.add_axes([0, 0, 1, 1]); a2.imshow(np.asarray(mi)); a2.axis('off')
    a2.contour(b3, levels=b3r * np.array([10, 40, 160]), colors='lime', linewidths=1.0)
    a2.add_patch(plt.Rectangle(((bl - OX0) * R, (bt - OY0) * R), (br - bl) * R, (bb - bt) * R, fill=False, ec='w', ls='--', lw=1))
    o = os.path.join(sys.argv[1], 'check_overlay_b3.png'); f2.savefig(o, dpi=30); plt.close(f2)
    print('wrote', o)
