"""Slide 8 of hfs_extreme_2026.html: e2e outflow build, 2026-11-29.  Part of the w51_zoom set. Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Adam (TODO on slide 8): "Add a build that zooms back out to the hot core but uses the CH3OH moment0 plus the outflow
... first show 69-w51e2e then zoom out to 71-e2e-withzoom".

Two new layers in slide 8's zoom, after step 5 (L4, Goddi 1.3 mm on e2e):
  La  assets/w51e2e.png = Goddi+ 2020 Fig. 1 (W51e2e): green 1.3 mm continuum, red / blue SiO 5-4 lobes.  Placed on the
      sky by fitting its green channel to the Goddi 1.3 mm FITS (F_G, the L4 data): template match over scale and offset,
      north up assumed (sqrt stretch; best normalized cross-correlation ~0.81).  Its own '1000 AU' bar is ~4% long at 5.4 kpc.
  Lb  colloquium_assets/e2e_withzoom.png (Ginsburg+ 2017; methanol_and_outflow.py: CH3OH 8(0,8)-7(1,6) moment 0 in gray, CO 2-1
      blue 0-45 / red 73-130 km/s filled contours), cropped inside its tick marks.  Placed on the sky from its axis ticks (major
      ticks found in the PNG: 44.16 / 44.04 / 43.92 / 43.80 s at x = 324 / 473 / 621 / 770; Dec 37" ... 31" every 85.33 px).
      Its inset (a smaller copy of La, NOT to scale: 26% too small) ends up under La, which stays on as the to-scale inset.
Camera (same conventions as make_w51_outro.py: world = the wide frame, view = (origin x, origin y, width)):
  wzC  step 7: the e2e view (L4) -> the Lb view, pure zoom about the fixed point (= ~e2e), cosine ease in log width, 2.4 s.
  wzD  step 8 (was 6): the Lb view -> the full frame (the end of wzA, so wzB / slide 9 are unchanged), same easing, 3.4 s.
  World rects of Lw, L0-L4 come from the wzA keyframes at 100% (view = the full frame); La shares L4's frame.
  Opacities as make_w51_outro.py (L1-L4 ramp(sc, 0.3, 0.7), L0 ramp(sc, 0.5, 0.9), Lw on once the view > 0.2 L0); Lb fades
  in while La stops covering the view, and La + Lb fade out together with Lb's ramp(sc, 0.3, 0.7).
Writes assets/hfs_builds/w51e2e_g17_ch3oh_co_frame.png and e2e_outflow_keyframes.css (next to this file); prints the CSS numbers.
"""
import warnings; warnings.filterwarnings('ignore')
import os, re
import numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from reproject import reproject_interp
from skimage.feature import match_template

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
CSS = 768.
F_G = '/Users/adam/work/w51/alma/cycle3goddi/W51e2.cont.image.pbcor.fits'
E2E = SkyCoord('19h23m43.965s +14d30m34.495s')       # = L4 centre in make_w51e_zoom.py (LEVELS use the unrefined SRC)
FOV4 = 0.70                                           # L4 FOV, arcsec
DECK = os.path.join(ROOT, 'hfs_extreme_2026.html')

# ------------------------------------------------------------------ La: register w51e2e.png on the Goddi 1.3 mm image
h = fits.open(F_G)[0]; d = np.squeeze(h.data); w = WCS(h.header).celestial
im = np.asarray(Image.open(os.path.join(ROOT, 'assets/w51e2e.png')).convert('RGB')).astype(float)
H, W = im.shape[:2]
g = im[..., 1] - 0.5 * (im[..., 0] + im[..., 2])     # green excess: the continuum
g[1000:, 800:] = np.nan; g[1060:, :120] = np.nan      # bar, beam


def fit(scales, D):
    gs = np.nanmean(np.nanmean(g[:H // D * D, :W // D * D].reshape(H // D, D, W // D, D), axis=3), axis=1)
    gs = np.nan_to_num(gs, nan=np.nanmedian(gs)); best = None
    for sc in scales:
        sd = sc / D; nx, ny = int(gs.shape[1] * 1.25), int(gs.shape[0] * 1.25)
        tw = WCS(naxis=2); tw.wcs.ctype = ['RA---TAN', 'DEC--TAN']; tw.wcs.crval = [E2E.ra.deg, E2E.dec.deg]
        tw.wcs.crpix = [(nx + 1) / 2, (ny + 1) / 2]; tw.wcs.cdelt = [-1 / sd / 3600, 1 / sd / 3600]
        r, _ = reproject_interp((d, w), tw, shape_out=(ny, nx))
        R = np.sqrt(np.clip(np.nan_to_num(r), 0, None))[::-1]
        m = match_template(R, gs); j = np.unravel_index(np.argmax(m), m.shape)
        if best is None or m[j] > best[0]:
            # e2e (canvas centre) in full-res La pixel coordinates (0-based pixel centres)
            ex = ((nx - 1) / 2 - j[1]) * D + (D - 1) / 2; ey = ((ny - 1) / 2 - j[0]) * D + (D - 1) / 2
            best = (float(m[j]), float(sc), ex, ey)
    return best


cc, SC, EX, EY = fit(np.arange(1000, 1320, 8), 4)
cc, SC, EX, EY = fit(np.arange(SC - 10, SC + 10.1, 1), 2)
print(f'La: {SC:.0f} px/arcsec (cc {cc:.3f}); e2e at La px ({EX:.1f}, {EY:.1f}); FOV {W / SC:.3f} x {H / SC:.3f}"; '
      f"its 1000 AU bar (243 px) = {243 / SC * 5400:.0f} au at 5.4 kpc")
k5 = CSS / FOV4 / SC
la_css = (384 - (EX + 0.5) * k5, 384 - (EY + 0.5) * k5, W * k5, H * k5)
print('  La <img> in the L4 frame: left %.2fpx; top %.2fpx; width %.2fpx; height %.2fpx' % la_css)

# ------------------------------------------------------------------ Lb: crop e2e_withzoom.png to its frame; sky from the ticks
big = Image.open(os.path.join(ROOT, 'colloquium_assets/e2e_withzoom.png')).convert('RGB')
X0, Y0, N = 252, 21, 618                        # frame lines at x = 241 / 881, y = 10 / 650; tick marks reach 9-10 px in
PXAS = (148.67 / (0.12 * 15 * np.cos(np.radians(E2E.dec.deg))) + 85.33) / 2    # px per arcsec (x, y agree to 0.03%)
xe = 621.0 - 0.045 * 15 * np.cos(np.radians(E2E.dec.deg)) * PXAS                # e2e RA 43.965 s vs the 43.92 s tick
ye = 629.0 - (34.495 - 31.0) * 85.33                                            # e2e Dec 34.495" vs the 31" tick
out = os.path.join(ROOT, 'assets/hfs_builds/w51e2e_g17_ch3oh_co_frame.png')
big.crop((X0, Y0, X0 + N, Y0 + N)).save(out, optimize=True)
print(f'wrote {os.path.relpath(out, ROOT)} ({N} px, {os.path.getsize(out) / 1e3:.0f} kB); FOV {N / PXAS:.3f}"; '
      f'e2e at PNG px ({xe:.1f}, {ye:.1f})')
kb = CSS / N
eb = ((xe - X0 + 0.5) * kb, (ye - Y0 + 0.5) * kb)          # e2e in Lb CSS
m6 = (N / PXAS) / FOV4                                       # L4 CSS px per Lb CSS px
d6 = (384 - eb[0] * m6, 384 - eb[1] * m6)
print(f'  Lb in the L4 frame: translate({d6[0]:.3f}px,{d6[1]:.3f}px) scale({m6:.5f})')

# ------------------------------------------------------------------ world rects from the deck's wzA keyframes (100% = full frame)
s = open(DECK).read()
rect = {}
for n in ('Lw', 'L0', 'L1', 'L2', 'L3', 'L4'):
    body = re.search(r'@keyframes wzA-' + n + r' \{(.*?)\n    \}', s, re.S).group(1)
    last = re.findall(r'100% \{ transform:translate\(([-\d.]+)px,([-\d.]+)px\) scale\(([-\d.e]+)\)', body)[-1]
    rect[n] = (float(last[0]), float(last[1]), float(last[2]) * CSS)
rect['La'] = rect['L4']
o4x, o4y, s4 = rect['L4']
rect['Lb'] = (o4x + d6[0] * s4 / CSS, o4y + d6[1] * s4 / CSS, s4 * m6)
for k, v in rect.items():
    print(f'  world {k}: ({v[0]:.4f}, {v[1]:.4f}), width {v[2]:.6f}')


def ease(t):
    return 0.5 - 0.5 * np.cos(np.pi * np.clip(t, 0, 1))


def ramp(x, lo, hi):
    return float(np.clip((x - lo) / (hi - lo), 0, 1))


def xf(name, view):
    ox, oy, sc = rect[name]; vx, vy, vw = view
    return (ox - vx) * CSS / vw, (oy - vy) * CSS / vw, sc / vw


def path(V0, V1, nsamp, layers, op):
    V0, V1 = np.array(V0), np.array(V1); r = V1[2] / V0[2]
    fp = (V1[:2] - V0[:2] * r) / (1 - r)
    A = {n: [] for n in layers}
    for t in np.linspace(0, 1, nsamp):
        wv = V0[2] * r ** ease(t)
        view = (*(fp + (V0[:2] - fp) * wv / V0[2]), wv)
        for n in layers:
            tx, ty, sc = xf(n, view)
            A[n].append((t, tx, ty, sc, op(n, sc, view)))
    return A, fp


def op_std(n, sc, view):
    if n == 'Lw':
        return 1.0 if view[2] > 0.2 * rect['L0'][2] else 0.0
    if n == 'L0':
        return ramp(sc, 0.5, 0.9)
    if n in ('La', 'Lb'):
        return ramp(rect['Lb'][2] / view[2], 0.3, 0.7)
    return ramp(sc, 0.3, 0.7)


def op_C(n, sc, view):
    if n == 'La':
        return 1.0
    if n == 'Lb':          # comes in as La stops covering the view
        return ramp(view[2] / rect['La'][2], 0.95, 1.25)
    return op_std(n, sc, view)


C, fpC = path(rect['L4'], rect['Lb'], 41, ('L0', 'L1', 'L2', 'L3', 'L4', 'La', 'Lb'), op_C)
D, fpD = path(rect['Lb'], rect['Lw'], 49, ('Lw', 'L0', 'L1', 'L2', 'L3', 'L4', 'La', 'Lb'), op_std)
print(f'  wzC fixed point (world) {fpC}, = L4 CSS {((fpC[0] - o4x) * CSS / s4):.1f}, {((fpC[1] - o4y) * CSS / s4):.1f} (e2e = 384, 384)')


def kf(name, rows):
    lines = [f'    @keyframes {name} {{']
    for t, tx, ty, sc, o in rows:
        lines.append(f'      {100 * t:.4g}% {{ transform:translate({tx:.3f}px,{ty:.3f}px) scale({sc:.6g}); opacity:{o:.3g}; }}')
    return '\n'.join(lines + ['    }'])


css = ['    /* generated by hfs_2026_scripts/w51_zoom/make_e2e_outflow.py (2026-11-29) */']
css += [kf(f'wzC-{n}', v) for n, v in C.items()] + [kf(f'wzD-{n}', v) for n, v in D.items()]
open(os.path.join(HERE, 'e2e_outflow_keyframes.css'), 'w').write('\n'.join(css) + '\n')
print(f'wrote e2e_outflow_keyframes.css ({len(css) - 1} @keyframes)')
# the wzD end state must equal wzA's (wzB and slide 9 start from it)
for n in ('Lw', 'L0', 'L4'):
    print(f'  wzD-{n} 100%: {D[n][-1][1:4]}')
tb = xf('Lb', rect['Lb']); print(f'  check: Lb at its own view {tb} (want 0, 0, 1); 1000 au in La at step 6 = {1000 / 5400 * CSS / FOV4:.1f} CSS px')
