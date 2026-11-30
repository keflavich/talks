"""Slides 10 -> 12 of hfs_extreme_2026.html: the closing zoom-out, 2026-11-29.

Adam (TODO after slide 10): "zoom from 10-survive-into-hii-phase/3 out to 12-sgrb2-sf-history in two stages: first change
from mm to miri and hide the rest of the slide, then twist and zoom out to 12-sgrb2-sf-history."

Stage 1 (slide 10 build 5) is plain CSS.  Stage 2 (build 6) is computed here: slide 10's Sgr B2 M MIRI panel
(assets/hfs_builds/sgrb2m_2pc_miri.jpg, 2.0 x 1.82 pc north up, shown 460 x 419 at (519, 59.344)) is registered onto the
press-release MIRI mosaic that slide 12 shows (assets/sgrb2/SGR-B2_MIRI_Mosaic.png, 2487 x 1095, shown 755.75 x 332.75 at
left 93.654 / top 233.683, rotate -3.333 deg about its top-left).  Neither PNG has a usable WCS, so the registration is
image to image: SIFT + RANSAC similarity (both are MIRI; no flips needed, checked).  A camera then pulls back from the panel's
slide-10 pose to slide 12's framing: a spiral similarity about its fixed point, cosine ease in log scale, angle linear in
the same eased parameter.  Panel and mosaic copy get the same camera, so the mosaic appears around the panel as one image.
Writes hfs_2026_scripts/local_only/closing_zoom_keyframes.css (to paste into the deck) and a registration check PNG in the
scratch directory given as argv[1] (default: none).
(2026-11-30) 2:1 deck (1536 x 768, PR #1's layout): slide 10's panels now sit in a .w2 figure column, the Sgr B2 M panel at
(492, 59.344) (measured in the browser), and slide 12's map layers are x1.4 and shifted (+107, -178): mosaic 1058.05 x 465.85
at (238.12, 149.16).  The 1024-px numbers were P_XY (519, 59.344), M_LT (93.654, 233.683), M_WH (755.75, 332.75).
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys
import numpy as np, cv2
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
PANEL = os.path.join(ROOT, 'assets/hfs_builds/sgrb2m_2pc_miri_wcsfix.jpg')   # (2026-11-30) was sgrb2m_2pc_miri.jpg, whose JWST layers sat 1.57" off (AVM of the source PNG)
MOS = os.path.join(ROOT, 'assets/sgrb2/SGR-B2_MIRI_Mosaic.png')
P_XY, P_WH = (492.0, 59.344), (460.0, 419.0)              # slide 10 right-hand .stack (measured in the deck, 2:1 layout)
M_LT, M_WH, M_ROT = (238.12, 149.16), (1058.05, 465.85), -3.333   # slide 12 <img> (copied from the deck, 2:1 layout)
DUR, MOVE_END, NK = 3.2, 0.78, 40                           # s; motion ends at this fraction, then the panel fades


def load_gray(p):
    a = np.asarray(Image.open(p).convert('RGB'))
    return a, cv2.createCLAHE(clipLimit=3.0, tileGridSize=(8, 8)).apply(cv2.cvtColor(a, cv2.COLOR_RGB2GRAY))


pa, pg = load_gray(PANEL)
ma, mg = load_gray(MOS)
sift = cv2.SIFT_create(nfeatures=20000)
kp, dp = sift.detectAndCompute(pg, None)
km, dm = sift.detectAndCompute(mg, None)
good = [a for a, b in cv2.BFMatcher().knnMatch(dp, dm, k=2) if a.distance < 0.75 * b.distance]
src = np.float32([kp[g.queryIdx].pt for g in good]); dst = np.float32([km[g.trainIdx].pt for g in good])
A, inl = cv2.estimateAffinePartial2D(src, dst, method=cv2.RANSAC, ransacReprojThreshold=2.0)
inl = inl.ravel().astype(bool)
res = np.hypot(*((src[inl] @ A[:, :2].T + A[:, 2]) - dst[inl]).T)
sc, th = np.hypot(A[0, 0], A[1, 0]), np.degrees(np.arctan2(A[1, 0], A[0, 0]))
print(f'SIFT: {inl.sum()} inliers of {len(good)}; scale {sc:.5f} mosaic px per panel px, rotation {th:.3f} deg; '
      f'residual rms {np.sqrt(np.mean(res ** 2)):.2f} mosaic px')


def H(m2x3):
    return np.vstack([m2x3, [0, 0, 1]])


def tr(x, y):
    return np.array([[1, 0, x], [0, 1, y], [0, 0, 1.]])


def rs(s, deg):
    c, n = np.cos(np.radians(deg)), np.sin(np.radians(deg))
    return np.array([[s * c, -s * n, 0], [s * n, s * c, 0], [0, 0, 1.]])


def sc2(sx, sy):
    return np.diag([sx, sy, 1.])


# panel local CSS -> panel px (pixel centres) -> mosaic px -> mosaic local CSS -> slide CSS
ph, pw = pa.shape[:2]; mh, mw = ma.shape[:2]
panel_css_to_px = tr(-0.5, -0.5) @ sc2(pw / P_WH[0], pw / P_WH[0])   # isotropic: 837 px are shown in 419 CSS px, a 0.1% stretch, ignored so the camera stays a similarity
mos_px_to_css = sc2(M_WH[0] / mw, M_WH[1] / mh) @ tr(0.5, 0.5)
M1 = tr(*M_LT) @ rs(1, M_ROT)                         # mosaic element local -> slide (= slide 12's left/top/rotate)
P1 = M1 @ mos_px_to_css @ H(A) @ panel_css_to_px     # panel element local -> slide, at the end of the zoom
P0 = tr(*P_XY)                                       # ... at the start (its slide-10 layout)
C0 = P0 @ np.linalg.inv(P1)                          # camera at t=0 (C = identity at t=1)
s0 = np.hypot(C0[0, 0], C0[1, 0]); th0 = np.degrees(np.arctan2(C0[1, 0], C0[0, 0]))
fp = np.linalg.solve(np.eye(2) - C0[:2, :2], C0[:2, 2])
s1 = np.hypot(P1[0, 0], P1[1, 0]); r1 = np.degrees(np.arctan2(P1[1, 0], P1[0, 0]))
print(f'panel end pose: scale {s1:.5f}, rotation {r1:.3f} deg, origin ({P1[0, 2]:.2f}, {P1[1, 2]:.2f}); '
      f'camera at t=0: x{s0:.4f}, {th0:.3f} deg about slide ({fp[0]:.1f}, {fp[1]:.1f})')
c_end = P1 @ np.array([P_WH[0] / 2, P_WH[1] / 2, 1])
print(f'  Sgr B2 M panel centre lands at slide ({c_end[0]:.1f}, {c_end[1]:.1f}) on slide 12')


def ease(t):
    return 0.5 - 0.5 * np.cos(np.pi * np.clip(t, 0, 1))


def cam(e):
    s = s0 ** (1 - e); R = rs(s, th0 * (1 - e))
    return tr(*fp) @ R @ tr(-fp[0], -fp[1])


def mat(m):
    return 'matrix(%.6f,%.6f,%.6f,%.6f,%.3f,%.3f)' % (m[0, 0], m[1, 0], m[0, 1], m[1, 1], m[0, 2], m[1, 2])


def ramp(x, lo, hi):
    return float(np.clip((x - lo) / (hi - lo), 0, 1))


rowsP, rowsM = [], []
for t in np.linspace(0, 1, NK + 1):
    e = ease(t / MOVE_END)
    C = cam(e)
    XP = tr(-P_XY[0], -P_XY[1]) @ C @ P1             # panel transform relative to its own layout box
    XM = C @ M1                                       # mosaic copy at left:0 top:0
    rowsP.append((t, mat(XP), 1 - ramp(t, MOVE_END, 1.0)))
    rowsM.append((t, mat(XM), ramp(e, 0.05, 0.45)))
assert np.allclose(tr(-P_XY[0], -P_XY[1]) @ cam(0) @ P1, np.eye(3), atol=1e-2)   # the panel starts where slide 10 has it (the mosaic <img> is 4e-6 anisotropic)
css = ['    /* generated by hfs_2026_scripts/make_10_closing_zoom.py (2026-11-29): slide 10 build 6, the twist + zoom-out onto slide 12 */']
for name, rows in (('zo10P', rowsP), ('zo10M', rowsM)):
    css.append(f'    @keyframes {name} {{')
    css += [f'      {100 * t:.4g}% {{ transform:{m}; opacity:{o:.3g}; }}' for t, m, o in rows]
    css.append('    }')
out = os.path.join(HERE, 'local_only', 'closing_zoom_keyframes.css')
open(out, 'w').write('\n'.join(css) + '\n')
print(f'wrote {os.path.relpath(out, ROOT)}; duration {DUR} s, motion ends at {MOVE_END:.0%}')
print('  t=0 panel', rowsP[0][1], '; t=1 mosaic', rowsM[-1][1])

if len(sys.argv) > 1:   # registration check: the panel warped onto the mosaic, as a red/cyan blend
    W = cv2.warpAffine(pg, A, (mw, mh), flags=cv2.INTER_LINEAR, borderValue=0)
    x0, y0 = np.min(np.argwhere(W > 0), axis=0)[::-1]; x1, y1 = np.max(np.argwhere(W > 0), axis=0)[::-1]
    pad = 40; sl = (slice(max(y0 - pad, 0), y1 + pad), slice(max(x0 - pad, 0), x1 + pad))
    chk = np.dstack([W[sl], mg[sl], mg[sl]])
    p = os.path.join(sys.argv[1], 'check_sgrb2m_panel_on_mosaic.png'); Image.fromarray(chk).save(p)
    print('wrote', p)
