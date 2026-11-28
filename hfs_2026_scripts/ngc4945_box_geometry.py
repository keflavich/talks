"""Geometry for build 5 of slide 0.01-iaus412-gallery in hfs_extreme_2026.html: Sgr B2 vs. NGC 4945.

Usage:  python ngc4945_box_geometry.py   (run from anywhere; prints the SVG numbers pasted into the deck)

The overlay is colloquium_assets/emig_cont_n4945.png, unmodified (1292 x 850 px; Spitzer IRAC 8 um + ALMA 93 GHz
free-free continuum of NGC 4945 at 2.2 pc, Emig+ 2020, ApJ 903, 50).  A red box drawn over its 93 GHz panel marks a
10 pc x 10 pc field (= one gallery panel) centered on the compact source at the SW end of the chain, the source that
ascona2022_feedback.html slide 13 (colloquium_assets/ngc4945_zoom_sgrb2_crop.png) tied to Sgr B2.  Red lines join it to
the gallery's own Sgr B2 panel (10 pc, at slide (386.29, 579.43), 188.57 px).

Scale: the Dec labels -49:28:02, 04, 06, 08 sit 165 px apart, so 82.5 px/arcsec; D = 3.8 Mpc (Emig+ 2020) gives
18.42 pc/arcsec, so 10 pc = 44.8 px.  The crop is the same rendering shifted by +114 px in y (checked by matching).
"""
import os
import numpy as np
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, '..', 'colloquium_assets', 'emig_cont_n4945.png')

PX_PER_ARCSEC = 165.0 / 2.0
PC_PER_ARCSEC = 3.8e6 * np.pi / 180 / 3600
BOX_PX = 10.0 / PC_PER_ARCSEC * PX_PER_ARCSEC

# overlay placement on the 1024 x 768 slide
LEFT, TOP, WIDTH = 4.0, 10.0, 760.0
GAL = (386.29, 579.43, 188.57)                 # gallery Sgr B2 panel: x, y, size (slide px)

im = np.asarray(Image.open(FIG).convert('RGB')).astype(float)
W, H = im.shape[1], im.shape[0]
s = WIDTH / W
# brightest (yellow) pixel near the source the Ascona lines bracketed: crop (1119, 470) -> figure (1119, 584)
x0, y0, r = 1119, 584, 25
sub = im[y0 - r:y0 + r, x0 - r:x0 + r]
yellow = sub[..., 0] + sub[..., 1] - sub[..., 2]
yy, xx = np.unravel_index(np.argmax(yellow), yellow.shape)
cx, cy = x0 - r + xx, y0 - r + yy
print(f'figure {W} x {H}; source peak at figure px ({cx}, {cy}); 10 pc = {BOX_PX:.1f} px')
print(f'overlay: left {LEFT}, top {TOP}, width {WIDTH}, height {H * s:.1f}  (scale {s:.4f})')
bx, by, bw = LEFT + (cx - BOX_PX / 2) * s, TOP + (cy - BOX_PX / 2) * s, BOX_PX * s
print(f'box on slide: x {bx:.1f} y {by:.1f} size {bw:.1f}')
gx, gy, gs = GAL
print(f'lines: ({bx:.1f},{by + bw:.1f}) -> ({gx:.1f},{gy:.1f});  ({bx + bw:.1f},{by + bw:.1f}) -> ({gx + gs:.1f},{gy:.1f})')
red = im[(im[..., 0] > 180) & (im[..., 1] < 80) & (im[..., 2] < 80)]
print('figure red', '#%02x%02x%02x' % tuple(int(v) for v in np.median(red, 0)))
