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

(2026-12-01) Adam: "remove the 'forced photometry' qualifier from the figure on 3-ridge-column-matchedscale/1.  Move the O- and
B-stars labels closer to the data and make them bigger".  Output is now yoo_inprep_cmd_v5_masked2.png (the 11-30 version,
yoo_inprep_cmd_v5_masked.png, is unchanged): the legend's third row (diamond, "forced photometry") is gone; the band labels
are 24 px cap height (was 15), rotated to run along their bands (46.0 deg: the band edges are x = 0.9665 y + b, with
b = 807.0 / 859.6 / 1027.7 for the B band's lower edge, the B / O boundary and the O band's upper edge), and sit where the
bands and the data begin: "B stars" centred in the B band at y = 320, "O stars" at the same position along the band, 45% of
the way across the O band.  Both spots were chosen by a search for positions where the text, grown by 5 px, touches
only band fill (no points, lines or labels).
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
a[865:886, 990:1012] = W                                          # (2026-12-01) the legend's diamond marker (row 3)
blk = a[411:446, 1076:1139].astype(int)                         # everything but the red isochrone (x ~1070) in the "CT06, " box,
red = (blk[..., 0] > 150) & (blk[..., 1] < 120) & (blk[..., 2] < 120)   # including the anti-aliased edges
a[411:446, 1076:1139][~red] = W
a[:57, 941:] = W                                                  # panel (b) title (above its frame; panel (a)'s strip has none)
im = Image.fromarray(a); d = ImageDraw.Draw(im)


def font(bold, cap):              # DejaVu cap height = 0.729 em
    return ImageFont.truetype(os.path.join(FONTS, 'DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf'), int(round(cap / 0.729)))


# 2. new labels: band names where the counts were (right-aligned at the old right edge), legend entries without counts
# (2026-12-01) band names along their bands, next to where the data begin (see the docstring); no "forced photometry" row
M_BAND = 0.9665
ANG = np.degrees(np.arctan2(1, M_BAND))


def along_band(txt, colour, xc, yc, cap=24):
    f = font(True, cap)
    l, t, r, b = f.getbbox(txt)
    t_im = Image.new('RGBA', (r + 20, b + 20), (0, 0, 0, 0))
    ImageDraw.Draw(t_im).text((10, 10), txt, fill=colour + (255,), font=f)
    t_im = t_im.rotate(-ANG, expand=True, resample=Image.BICUBIC)
    im.paste(t_im, (int(round(xc - t_im.size[0] / 2)), int(round(yc - t_im.size[1] / 2))), t_im)


along_band('B stars', GREEN, M_BAND * 320 + 807.0 + 0.5 * 52.6, 320)
along_band('O stars', PURPLE, M_BAND * 268 + 859.6 + 0.45 * 168.1, 268)
fr = font(False, CAP)
d.text((1034, BASE1 + 26), 'catalog', fill=(0, 0, 0), font=fr, anchor='ls')
# 3. panel (a)'s y-axis labels + panel (b), titles cut
Y0, Y1 = 46, 982
out = Image.new('RGB', (107 + 1790 - 950, Y1 - Y0), W)
out.paste(im.crop((0, Y0, 107, Y1)), (0, 0)); out.paste(im.crop((950, Y0, 1790, Y1)), (107, 0))
p = os.path.join(A, 'yoo_inprep_cmd_v5_masked2.png'); out.save(p, optimize=True)
print(f'wrote {os.path.relpath(p, ROOT)} {out.size}; text colours O {PURPLE} B {GREEN}; legend cap height {CAP} px')
print(f'  panel (b) frame in the output: x {965 - 950 + 107}-{1781 - 950 + 107}, y {58 - Y0}-{901 - Y0}')
