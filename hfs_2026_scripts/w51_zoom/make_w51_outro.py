"""Slide 6 -> 7 hand-over of hfs_extreme_2026.html, 2026-11-28.  Reads the slide 6 / 7 geometry; the N2H+
PNGs are ALMA-IMF. Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Adam: "6-w51e-zoom/4 -> 7-w51irs2-end-state should start by zooming out to the full FOV (E+IRS2) N2H+ image, then pan over
to W51-IRS2, _then_ switch to nircam".  So slide 6 gets two more steps and slide 7 starts on N2H+:
  6 (written fragment 6, trigger .wz-t6)  zoom out from the e2e level through L3, L2, L1, L0 to the full W51-E + W51-IRS2
                                          N2H+ field (an exponential zoom, ~340x in 4.2 s)
  7 (written fragment 7, trigger .wz-t7)  pan over to W51-IRS2 and zoom in to slide 7's frame (3.0 s)
  slide 7                                 its bottom layer is the same N2H+ image on its own frame; NIRCam fades in on top
                                          (0.8 s) when the slide opens, so the change of slide is the switch to NIRCam.

Usage:  python make_w51_outro.py
  writes assets/hfs_builds/w51_outro_wide_n2hp.jpg   the full field: 6.3 pc square, north up, on the union of the two
                                                     mosaics (2048 px shown at 768 CSS px)
         assets/hfs_builds/w51_outro_irs2_n2hp.jpg   the same on slide 7's frame (make_irs2_end.py: 1.2 pc on
                                                     19h23m39.54s +14d31m06.50s, 1536 px)
         outro_keyframes.css (next to this file)     the @keyframes for the deck, and prints the label positions.

Images: the W51-E and W51-IRS2 ALMA-IMF 12 m N2H+ RGB PNGs and their registration from ridge_hfs_overlays.py (slide 3),
remapped as slide 6's L0 is (make_w51e_zoom.py).  In the overlap each pixel comes from the field whose centre is nearer,
blended over 0.15 pc (as ridge_hfs_overlays.n2hp_merged).  Unlike slide 3, W51-IRS2's channels are quantile-matched to
W51-E's (0.5-99.9%, over the overlap on the wide grid; the same mapping on the IRS2 grid), so the W51-E part is the slide 6
L0 image and the L0 -> wide hand-over does not show.

Camera.  'World' = the wide image's 768 CSS px frame.  L0 is placed from the sky (its centre and FOV from
make_w51e_zoom.py), L1-L4 by the zoom chain of the deck CSS (their 'future' transforms), the IRS2 frame from the sky.
A layer with world origin O and width S seen through a view (origin V, width W) gets
transform: translate((O - V) * 768 / W) scale(S / W).
  Zoom out: W grows exponentially (sinusoidal ease in log W) about the fixed point of the similarity that maps the e2e
  view onto the full frame, so every intermediate view nests between the two.  A level stays opaque while it is at least
  0.7 of the view across and fades out by 0.3 (L0 by 0.5, the wide image taking over); boxes and labels are hidden.
  Pan: W51-IRS2's screen position glides to the centre (done by 65% of the time) while the zoom (from 20%) brings the view
  down to slide 7's frame; the IRS2 image fades in from 0.35 to 0.75 of the view across.
The keyframes are sampled finely (49 / 31 samples, linear in between), so the zoom is exponential to < 1%.
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys
import numpy as np, cv2
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds')
sys.path.insert(0, os.path.join(ROOT, 'hfs_2026_scripts'))
import ridge_hfs_overlays as R
Image.MAX_IMAGE_PIXELS = None
CSS = 768.
D_PC = 5400.
AS_PER_PC = 206264.806 / D_PC
FEATHER = 0.15

# the frames
WIDE_C = SkyCoord(290.924970, 14.512945, unit='deg')     # centre of the union of the two mosaics' footprints
WIDE_PC, WIDE_N = 6.3, 2048
IRS2_C = SkyCoord('19h23m39.95s +14d31m06.5s').spherical_offsets_by(-6 * u.arcsec, 0 * u.arcsec)   # = make_irs2_end.py
IRS2_PC, IRS2_N = 1.2, 1536
L0_C, L0_FOV = SkyCoord('19h23m43.111s +14d30m38.527s'), 122.231                                  # make_w51e_zoom.py
CHAIN = [('L1', (212.601, 333.866), 0.250000), ('L2', (311.615, 239.363), 0.163625),
         ('L3', (313.639, 248.337), 0.344000), ('L4', (49.409, 242.233), 0.406977)]                 # deck CSS
LABELS = {'W51-E': SkyCoord('19h23m43.93s +14d30m34.6s'), 'W51-IRS2': SkyCoord('19h23m40.051s +14d31m05.47s')}


def tgt(c, fov_as, n):
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [c.ra.deg, c.dec.deg]
    w.wcs.crpix = [(n + 1) / 2] * 2; s = fov_as / n / 3600; w.wcs.cdelt = [-s, s]; return w


def css_xy(w, n, c):
    x, y = w.world_to_pixel(c); k = CSS / n
    return float((x + 0.5) * k), float(CSS - (y + 0.5) * k)


PNG = {}
for f in ('W51-E', 'W51-IRS2'):
    a = np.asarray(Image.open(R.FIELDS[f][0]).convert('RGB'))
    PNG[f] = (a, R._bg_mask(a, f))


def on_grid(w, n, f):
    """field f's RGB (float, bottom-up), its coverage and the distance (pc) from its centre on grid w."""
    a, bg = PNG[f]; Hp, Wp = a.shape[:2]
    kx, ky, x0, y0 = R._fit(f); wc = WCS(fits.getheader(R.FIELDS[f][1])).celestial
    yy, xx = np.mgrid[0:n, 0:n]; g = w.pixel_to_world(xx, yy)
    xc, yc = wc.world_to_pixel(g)
    U = ((xc - x0) * kx).astype(np.float32); V = (Hp - 1 - (yc - y0) * ky).astype(np.float32)
    rgb = cv2.remap(a, U, V, cv2.INTER_LINEAR, borderMode=cv2.BORDER_CONSTANT, borderValue=0).astype(float)
    m = cv2.remap(bg.astype(np.uint8), U, V, cv2.INTER_NEAREST, borderMode=cv2.BORDER_CONSTANT, borderValue=1).astype(bool)
    cen = wc.pixel_to_world(x0 + (Wp - 1) / 2 / kx, y0 + (Hp - 1) / 2 / ky)
    return rgb, ~m, g.separation(cen).arcsec / AS_PER_PC


def merged(w, n, qmap=None):
    (e, ce, de), (i, ci, di) = on_grid(w, n, 'W51-E'), on_grid(w, n, 'W51-IRS2')
    both = ce & ci
    if qmap is None:
        q = np.linspace(0.5, 99.9, 80)
        qmap = [(np.percentile(i[..., k][both], q), np.percentile(e[..., k][both], q)) for k in range(3)]
    for k, (qa, qb) in enumerate(qmap):
        i[..., k] = np.interp(i[..., k], qa, qb)
    we = np.where(both, np.clip(0.5 + (di - de) / (2 * FEATHER), 0, 1), ce.astype(float))
    out = we[..., None] * e + (1 - we[..., None]) * i
    out[~(ce | ci)] = 0
    print(f'  {n} px: W51-E {100 * ce.mean():.0f}%, W51-IRS2 {100 * ci.mean():.0f}%, overlap {100 * both.mean():.0f}% of the frame')
    return np.clip(np.round(out), 0, 255).astype(np.uint8), qmap


def save(a_bottom_up, name):
    p = os.path.join(OUT, name)
    Image.fromarray(np.flipud(a_bottom_up)).save(p, quality=90, subsampling=0, optimize=True)
    print(f'  wrote {name} ({os.path.getsize(p) / 1e3:.0f} kB)')


wide_as, irs2_as = WIDE_PC * AS_PER_PC, IRS2_PC * AS_PER_PC
Ww, Wi = tgt(WIDE_C, wide_as, WIDE_N), tgt(IRS2_C, irs2_as, IRS2_N)
print('wide N2H+'); img, QMAP = merged(Ww, WIDE_N); save(img, 'w51_outro_wide_n2hp.jpg')
print('IRS2-frame N2H+'); img, _ = merged(Wi, IRS2_N, QMAP); save(img, 'w51_outro_irs2_n2hp.jpg')

# ---------------------------------------------------------------- world rects (origin x, origin y, width), world = wide CSS px
rect = {'Lw': (0., 0., CSS)}
cx, cy = css_xy(Ww, WIDE_N, L0_C); s0 = CSS * L0_FOV / wide_as
rect['L0'] = (cx - s0 / 2, cy - s0 / 2, s0)
for name, (tx, ty), k in CHAIN:
    px, py, ps = list(rect.values())[-1]
    rect[name] = (px + ps / CSS * tx, py + ps / CSS * ty, ps * k)
cx, cy = css_xy(Ww, WIDE_N, IRS2_C); s7 = CSS * irs2_as / wide_as
rect['L7'] = (cx - s7 / 2, cy - s7 / 2, s7)
for k, v in rect.items():
    print(f'  {k}: world origin ({v[0]:.3f}, {v[1]:.3f}), width {v[2]:.5f}')


def ease(t):
    return 0.5 - 0.5 * np.cos(np.pi * np.clip(t, 0, 1))


def xf(name, view):
    ox, oy, s = rect[name]; vx, vy, vw = view
    return (ox - vx) * CSS / vw, (oy - vy) * CSS / vw, s / vw


def ramp(x, lo, hi):
    return float(np.clip((x - lo) / (hi - lo), 0, 1))


# zoom out: the e2e view -> the full frame
V4, VW = np.array(rect['L4']), np.array(rect['Lw'])
r = VW[2] / V4[2]
fp = (VW[:2] - V4[:2] * r) / (1 - r)
A = {n: [] for n in ('Lw', 'L0', 'L1', 'L2', 'L3', 'L4')}
for t in np.linspace(0, 1, 49):
    wv = V4[2] * r ** ease(t)
    view = (*(fp + (V4[:2] - fp) * wv / V4[2]), wv)
    for n in A:
        tx, ty, sc = xf(n, view)
        if n == 'Lw':
            op = 1.0 if view[2] > 0.2 * rect['L0'][2] else 0.0
        elif n == 'L0':
            op = ramp(sc, 0.5, 0.9)
        else:
            op = ramp(sc, 0.3, 0.7)
        A[n].append((t, tx, ty, sc, op))
# pan: the full frame -> slide 7's frame
P0 = np.array(css_xy(Ww, WIDE_N, IRS2_C)); z7 = CSS / rect['L7'][2]
B = {n: [] for n in ('Lw', 'L7')}
for t in np.linspace(0, 1, 31):
    p = P0 + (np.array([CSS / 2, CSS / 2]) - P0) * ease(t / 0.65)
    z = z7 ** ease((t - 0.2) / 0.8)
    view = (*(P0 - p / z), CSS / z)          # IRS2's world position P0 lands on screen position p
    for n in B:
        tx, ty, sc = xf(n, view)
        B[n].append((t, tx, ty, sc, 1.0 if n == 'Lw' else ramp(sc, 0.35, 0.75)))
    if t == 1:
        print(f'  pan end: view {view}, IRS2-frame layer transform {xf("L7", view)}')


def kf(name, rows):
    lines = [f'    @keyframes {name} {{']
    for t, tx, ty, sc, op in rows:
        lines.append(f'      {100 * t:.4g}% {{ transform:translate({tx:.3f}px,{ty:.3f}px) scale({sc:.6g}); opacity:{op:.3g}; }}')
    return '\n'.join(lines + ['    }'])


css = ['    /* generated by hfs_2026_scripts/w51_zoom/make_w51_outro.py (2026-11-28) */']
css += [kf(f'wzA-{n}', v) for n, v in A.items()] + [kf(f'wzB-{n}', v) for n, v in B.items()]
open(os.path.join(HERE, 'outro_keyframes.css'), 'w').write('\n'.join(css) + '\n')
print(f'  wrote outro_keyframes.css ({sum(len(v) for v in A.values()) + sum(len(v) for v in B.values())} keyframes)')
for k, c in LABELS.items():
    print(f'  label {k}: wide frame CSS {tuple(round(v, 1) for v in css_xy(Ww, WIDE_N, c))}')
print(f'  scale bars: wide 1 pc = {CSS / WIDE_PC:.1f} px; IRS2 frame 0.2 pc = {CSS / IRS2_PC * 0.2:.1f} px')
