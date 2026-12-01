"""Slide 3 of hfs_extreme_2026.html: Taehwa Yoo's W51 NIRCam CMD with the O / B star bands, as a build that shows roughly
how many O stars W51 has.  2026-11-30.  Taehwa Yoo's unpublished work (his CMD slide, sent by Adam).
Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Adam: "here's Taehwa's CMD slide.  Let's mask out the excess text but use this to show roughly how many O-stars there are in W51."
Input:  assets/hfs_builds/yoo_inprep_cmd_v5_source.png (1790 x 990, two panels: (a) existing catalog, (b) v5
        catalog with forced photometry; both N_O = 67).
Output: assets/hfs_builds/yoo_inprep_cmd_v5_masked.png = panel (b) with panel (a)'s y-axis labels (shared y axis),
        the panel titles (catalog file names) cut off, the O / B count text replaced by plain "O stars" / "B stars" labels in the
        same colors (the numbers go on the slide, in HTML), the legend counts dropped, and "CT06, " dropped from the reddening
        vector label.  Fonts: DejaVu Sans (matplotlib's default, as in the original).
All pixel positions were measured on the source image (frame of panel b: x 965-1781, y 58-901).
"""
import os
import numpy as np
from PIL import Image, ImageDraw, ImageFont
import matplotlib

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
A = os.path.join(ROOT, 'assets', 'hfs_builds')
FONTS = os.path.join(os.path.dirname(matplotlib.__file__), 'mpl-data', 'fonts', 'ttf')
src = Image.open(os.path.join(A, 'yoo_inprep_cmd_v5_source.png')).convert('RGB')
a = np.asarray(src).copy()
W = (255, 255, 255)
ink = a.astype(int).sum(2) < 600


def col(x0, x1, y0, y1):          # the text colour: the darkest saturated pixels of a block
    b = a[y0:y1, x0:x1].reshape(-1, 3).astype(int); s = b.max(1) - b.min(1)
    return tuple(int(v) for v in np.median(b[s > 0.7 * s.max()], axis=0))


PURPLE, GREEN = col(1170, 1760, 87, 107), col(1335, 1760, 162, 181)
cap_rows = np.where(ink[805:835, 1034:1047].any(1))[0]          # the "P" of "PARSEC": cap height and baseline
CAP, BASE1 = cap_rows.max() - cap_rows.min() + 1, 805 + cap_rows.max()
# 1. whiten: O / B count text (on white, right of the bands), legend rows 2-3 text, "CT06, "
a[84:133, 1165:1762] = W
a[159:208, 1330:1762] = W
a[833:886, 1028:1230] = W
blk = a[411:446, 1076:1139].astype(int)                         # everything but the red isochrone (x ~1070) in the "CT06, " box,
red = (blk[..., 0] > 150) & (blk[..., 1] < 120) & (blk[..., 2] < 120)   # including the anti-aliased edges
a[411:446, 1076:1139][~red] = W
a[:57, 941:] = W                                                  # panel (b) title (above its frame; panel (a)'s strip has none)
im = Image.fromarray(a); d = ImageDraw.Draw(im)


def font(bold, cap):              # DejaVu cap height = 0.729 em
    return ImageFont.truetype(os.path.join(FONTS, 'DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf'), int(round(cap / 0.729)))


# 2. new labels: band names where the counts were (right-aligned at the old right edge), legend entries without counts
fb = font(True, 15)
d.text((1754, 105), 'O stars', fill=PURPLE, font=fb, anchor='rs')
d.text((1754, 180), 'B stars', fill=GREEN, font=fb, anchor='rs')
fr = font(False, CAP)
d.text((1034, BASE1 + 26), 'catalog', fill=(0, 0, 0), font=fr, anchor='ls')
d.text((1034, BASE1 + 53), 'forced photometry', fill=(0, 0, 0), font=fr, anchor='ls')
# 3. panel (a)'s y-axis labels + panel (b), titles cut
Y0, Y1 = 46, 982
out = Image.new('RGB', (107 + 1790 - 950, Y1 - Y0), W)
out.paste(im.crop((0, Y0, 107, Y1)), (0, 0)); out.paste(im.crop((950, Y0, 1790, Y1)), (107, 0))
p = os.path.join(A, 'yoo_inprep_cmd_v5_masked.png'); out.save(p, optimize=True)
print(f'wrote {os.path.relpath(p, ROOT)} {out.size}; text colours O {PURPLE} B {GREEN}; legend cap height {CAP} px')
print(f'  panel (b) frame in the output: x {965 - 950 + 107}-{1781 - 950 + 107}, y {58 - Y0}-{901 - Y0}')
