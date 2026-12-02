"""Slide 8 of hfs_extreme_2026.html, step 8 (URL #/8-w51e-zoom/7), 2026-12-02: the W51 e2 long-baseline inset over the CO-outflow
frame, with the fragmentation plots in the text column.  Adam (2026-12-02): "add a slide after 8-w51e-zoom/6 that zooms out to
w51e2_inset_labeled.png, except without the labels, and add on the right side (where we usually put text) the left half of the plot
from `18-massive-cores-fragment-more` stacked above the plot from 19-massive-cores-massive-fragments".

Usage:  python make_e2_fragmentation_build.py          (no arguments; paths are relative to the repo)

Writes
  assets/hfs_ridges/w51e2_inset_nolabels.png
      The long-baseline e2 inset of almaimf_assets/W51-E_almaimf_lb_zoom.png, cropped and rendered exactly as make_e2w_figures.py
      makes w51e2_inset_labeled.png (same crop, same 2x matplotlib render), without the e2e / e2w / e2nw labels.  The PNG's own
      "5000.0 AU" bar is painted out with the empty background just above it: that bar implies ~5.1 kpc, while the deck uses 5.4 kpc
      (Sato+ 2010), so the slide draws its own 5000 au bar (.wz-sbar).
  assets/hfs_builds/frag_flux_20250808_left.png
      The left panel of assets/Taehwa/frag_flux_20250808.png (number of fragments vs core 3 mm flux; W51-E, W51-IRS2, Sgr B2), cut
      in the empty gap between the two panels.

Prints the CSS for the inset in slide 8's CO-outflow frame.  At step 7 (wzC end) .wz-Lb sits at its own view: translate(0,0)
scale(1), i.e. the 768 px view = the 618 px crop of colloquium_assets/e2e_withzoom.png (constants copied from
w51_zoom/make_e2e_outflow.py).  The inset is placed north up, at its own pixel scale (from the parent image's RA/Dec ticks and the
blue zoom box, as in make_e2w_figures.py), with the e2e peak of the inset on e2e (the L4 centre).
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
from scipy.ndimage import gaussian_filter

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
DEC_E2E = 14 + 30 / 60. + 34.495 / 3600.                        # +14:30:34.495 (E2E in make_e2e_outflow.py)
COSD = np.cos(np.radians(DEC_E2E))
D_AU_PER_ARCSEC = 5400.

# ---------------------------------------------------------------- 1. the inset crop (make_e2w_figures.py section 1, no labels)
im = Image.open(os.path.join(ROOT, 'almaimf_assets', 'W51-E_almaimf_lb_zoom.png')).convert('RGB')
X0, Y0, X1, Y1 = 142, 49, 641, 492                              # inside the black frame (make_e2w_figures.py)
BOX = (402, 561, 479, 629)                                      # blue zoom box in the parent image
crop = np.asarray(im.crop((X0, Y0, X1, Y1))).astype(float)
h, w = crop.shape[:2]

# paint out the "5000.0 AU" bar + text (top left; no sources there): dark pixels in that corner, grown by 6 px, replaced by the
# background directly above them, blended over a 3 px feather
gray = crop.mean(axis=2)
yy, xx = np.mgrid[:h, :w]
dark = (gray < 150) & (xx < 190) & (yy > 60) & (yy < 130)
ys, xs = np.nonzero(dark)
assert 300 < dark.sum() < 3000, dark.sum()
bx0, bx1, by0, by1 = xs.min() - 6, xs.max() + 7, ys.min() - 6, ys.max() + 7
print(f'bar + text: crop px x {bx0}-{bx1}, y {by0}-{by1} ({dark.sum()} dark px)')
dy = by1 - by0 + 4
assert by0 - dy >= 0
src = crop[by0 - dy:by1 - dy, bx0:bx1]
assert (src.mean(axis=2) > 150).all(), 'the patch above the bar is not empty background'
m = np.zeros((h, w)); m[by0:by1, bx0:bx1] = 1
m = np.clip(gaussian_filter(m, 3) * 2, 0, 1)[..., None]       # 1 inside, feathered edge
fill = crop.copy(); fill[by0:by1, bx0:bx1] = src
crop = crop * (1 - m) + fill * m
crop = np.clip(crop, 0, 255).astype(np.uint8)

fig = plt.figure(figsize=(w / 100., h / 100.), dpi=200)
ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(crop); ax.set_axis_off()
out1 = os.path.join(ROOT, 'assets', 'hfs_ridges', 'w51e2_inset_nolabels.png')
fig.savefig(out1, dpi=200); plt.close(fig)
R = np.asarray(Image.open(out1).convert('RGB')).astype(float)
print(f'wrote {os.path.relpath(out1, ROOT)} {R.shape[1]}x{R.shape[0]} ({os.path.getsize(out1) / 1e3:.0f} kB)')
S2 = R.shape[1] / w                                             # render px per crop px (2)


# ---------------------------------------------------------------- 2. sky scale and the e2e / e2w peaks in the inset
def parent_xy(ra_s, dec_as):                                    # make_e2w_figures.py: RA ticks 175.5 px/s, Dec 12.1 px/arcsec
    return 433 + (44.0 - ra_s) * 175.5, 533 + (40.0 - dec_as) * 12.1


sx = (X1 - X0) / (BOX[2] - BOX[0]); sy = (Y1 - Y0) / (BOX[3] - BOX[1])
pas_x = 175.5 / (15 * COSD) * sx; pas_y = 12.1 * sy             # crop px per arcsec
PAS = (pas_x + pas_y) / 2
print(f'inset: {pas_x:.2f} (x), {pas_y:.2f} (y) crop px/arcsec -> {PAS:.2f}; FOV {w / PAS:.2f}" x {h / PAS:.2f}"')


def crop_uv(ra_s, dec_as):                                      # crop edge coordinates (0 = left/top edge)
    px, py = parent_xy(ra_s, dec_as)
    return (px - BOX[0]) * sx + 0.5, (py - BOX[1]) * sy + 0.5


sat = R.max(axis=2) - R.min(axis=2)                             # colored = above the gray stretch (the peaks)


def peak(u, v, r=30, thr=40, want=None):
    i0, j0 = int(u * S2), int(v * S2)
    s = sat[j0 - r:j0 + r, i0 - r:i0 + r].copy()
    if want is not None:                                        # e2w: brightest = most yellow (R + G high)
        s = np.where(R[j0 - r:j0 + r, i0 - r:i0 + r, 1] > 200, s, 0)
    mm = s > thr
    jj, ii = np.nonzero(mm)
    return ((i0 - r + np.average(ii, weights=s[mm]) + 0.5) / S2, (j0 - r + np.average(jj, weights=s[mm]) + 0.5) / S2)


e2e_t = crop_uv(43.965, 34.495)                                 # E2E of make_e2e_outflow.py (= L4 centre)
e2e_m = peak(*e2e_t)
e2w_t = crop_uv(43.910, 34.61)                                  # Ginsburg+ 2017 table
e2w_m = peak(*e2w_t, r=40, want='yellow')
for lab, t, mm_ in (('e2e', e2e_t, e2e_m), ('e2w', e2w_t, e2w_m)):
    print(f'  {lab}: ticks ({t[0]:.1f}, {t[1]:.1f}), peak ({mm_[0]:.1f}, {mm_[1]:.1f}) crop px; '
          f'diff {(mm_[0] - t[0]) / PAS:+.3f}" x, {(mm_[1] - t[1]) / PAS:+.3f}" y')
sep = np.hypot(e2w_m[0] - e2e_m[0], e2w_m[1] - e2e_m[1]) / PAS
print(f'  e2e-e2w peak separation in the inset {sep:.3f}" (Ginsburg+ 2017 table 0.77"; L3/L4 image peaks 0.74")')

# ---------------------------------------------------------------- 3. CSS in the Lb frame (make_e2e_outflow.py constants)
XB, YB, NB = 252, 21, 618
PXAS = (148.67 / (0.12 * 15 * COSD) + 85.33) / 2
xe = 621.0 - 0.045 * 15 * COSD * PXAS
ye = 629.0 - (34.495 - 31.0) * 85.33
kb = 768. / NB
eb = ((xe - XB + 0.5) * kb, (ye - YB + 0.5) * kb)               # e2e in the 768 px view at step 7
css_as = PXAS * kb                                              # view CSS px per arcsec
k = css_as / PAS                                                # CSS px per inset crop px
left, top = eb[0] - e2e_m[0] * k, eb[1] - e2e_m[1] * k
print(f'view: {css_as:.2f} CSS px/arcsec; e2e at ({eb[0]:.1f}, {eb[1]:.1f})')
print(f'  <img> style: left:{left:.2f}px; top:{top:.2f}px; width:{w * k:.2f}px; height:{h * k:.2f}px;')
print(f'  5000 au bar at 5.4 kpc: {5000 / D_AU_PER_ARCSEC * css_as:.1f}px')

# ---------------------------------------------------------------- 4. left panel of frag_flux_20250808.png
ff = Image.open(os.path.join(ROOT, 'assets', 'Taehwa', 'frag_flux_20250808.png'))
F = np.asarray(ff).astype(int)
ink = ((F[..., 3] > 40) & (F[..., :3].min(axis=2) < 200)).sum(axis=0)
X_GAP = 538                                                     # in the gap between the panels (checked by eye)
assert ink[X_GAP] == 0
lo = X_GAP
while ink[lo - 1] == 0: lo -= 1
hi = X_GAP
while ink[hi + 1] == 0: hi += 1
cut = (lo + hi + 1) // 2
print(f'frag_flux: empty columns {lo}-{hi}; cut at x = {cut}')
out2 = os.path.join(ROOT, 'assets', 'hfs_builds', 'frag_flux_20250808_left.png')
ff.crop((0, 0, cut, ff.size[1])).save(out2, optimize=True)
print(f'wrote {os.path.relpath(out2, ROOT)} {cut}x{ff.size[1]} ({os.path.getsize(out2) / 1e3:.0f} kB)')
