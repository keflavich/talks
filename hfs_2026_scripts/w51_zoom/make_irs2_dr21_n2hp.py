"""Slide 9-w51irs2-end-state, build 5 (after the N2H+ build; URL /4): DR21 in N2H+ 1-0 beside W51-IRS2 on the same spatial scale, 2026-12-01.
Adam: "add a cutout of DR 21 (top left of the figure attached) from Jens Kauffman as a build on 9-w51irs2-end-state/3 to show the
regions on the same spatial scale, emphasizing (visually, not with text) that there is strong N2H+ emission in DR21 but none toward IRS2"
Then: "in 9-w51irs2-end-state/4, I wanted the W51 data to stay the same, just add DR21 rescaled to W51.  It'll be super blurry and
maybe fill the whole screen; that's OK."
REMOVED from the deck the same day, Adam: "let's skip the n2h+ comparison here until/unless I get access to higher-res data".
The slide markup, CSS and notes are in irs2_dr21_build_snippet.html.  The DR21 outputs derive from Jens' unpublished map: keep them
out of the public repo (local copies in dropbox_only/hfs_extreme_assets/) until he agrees.

Usage:  python make_irs2_dr21_n2hp.py [--smoothed] [DR21_PNG]      (default PNG ~/Downloads/JensKauffmann_DR21.png)
  default     the slide build: writes assets/hfs_builds/w51irs2_dr21cmp_dr21_frame.jpg (764 x 768), DR21 at the scale of slide 9's
              1.2 pc W51 frame (640 CSS px per pc), for the right half of the slide.  The W51 half is slide 9's own N2H+ build, unchanged.
              DR21's HII region is placed where W51d (the IRS2 HII region) sits in the W51 frame, so the like-for-like pair line up.
  --smoothed  the first version (superseded): both fields 4.2 pc across, W51 smoothed to the DR21 resolution; writes
              w51irs2_dr21cmp_w51.jpg (768 x 768) and w51irs2_dr21cmp_dr21.jpg (764 x 768).

DR21: only Jens Kauffmann's quick-look figure exists here ("DR21_N2H+_93 Maximum Intensity (-44.0 to 36.0 km/s)", colorbar in K).
  - K values are read back from the colours by nearest match to the figure's own colorbar, calibrated on its 1-4 K ticks.  The colours
    are close to, but not exactly, matplotlib viridis (median offset ~8/255), as if a screen colour profile had been applied, so the
    colorbar is the reference, not viridis.  Pixels off the colorbar by > 25/255 (resampling blends at sharp edges, ~1% of the ridge)
    are filled from their neighbours.
  - Geometry from the ticks: the 2' Dec minor ticks are 78.0 px apart, so 1.5385"/px, north up; RA 20:39:00 is the vertical line at
    x = 652.5 px, Dec 42:00 is y = 1408.5 px (on the left axis).
  - The colour scale stops at 4.83 K: the ridge (and the compact source at 20:37:00 +42:11.6) are clipped there; the true peaks are higher.
  - Resolution [check: telescope and beam]: the smallest isolated features are 35-50" FWHM; the noise autocorrelation gives ~17", which
    is the gridding kernel, not the beam.  Taken as 35".  Intensity scale [check: T_A* or T_mb; if T_A*, DR21 is ~1.2-2x brighter still].
  - In the default (frame) build, 1.2 pc at 1.5 kpc is 165" = 107 PNG px, so the cut-out is magnified ~7x and the 35" beam is 163 CSS px.
    The figure's 10" data blocks are softened (sigma 4.6") and the cut-out is resampled with a cubic spline; it is meant to look blurry.
  - The colours are not on a common intensity scale with the W51 half: W51 is slide 9's moment 0 (46-72 km/s, K km/s, asinh to
    220 K km/s), DR21 is the peak T (K, linear), on the figure's own scale.
W51 (--smoothed only): the ALMA-IMF N2H+ 1-0 feathered 7m+12m JvM cube that slide 9's N2H+ build uses (in K, 0.41 x 0.37").
  - Same physical resolution: smoothed to 35" x 1.50 / 5.4 = 9.7" (0.25 pc).  Convolving a T_B map with a unit-area Gaussian gives T_B at
    the coarser resolution.  Pixels with < 60% of the smoothing kernel on data are left black (no data).
  - A 3-channel (0.69 km/s) boxcar removes the single-channel artifacts noted in make_irs2_end.py; then the peak over 46-72 km/s.
  - 7m+12m only: emission smoother than ~40" (~1 pc) is filtered out [check], so the W51 map is a lower limit on those scales.
  - Same spatial scale: both panels 4.2 pc tall in 768 CSS px.  Same colour scale: the figure's own (viridis, linear, -0.385 to 4.83 K).
d(W51) = 5.4 kpc (Sato+ 2010), d(DR21) = 1.50 kpc (Rygl+ 2012).
Result of --smoothed (2026-12-01): toward IRS2 1.3 K, toward DR21 4.2 K and DR21(OH) >= 4.8 K (clipped); but the W51 filament ~1 pc west
of IRS2 peaks at 14 K (three clean hyperfine groups), brighter than anything in the DR21 cut-out at the same resolution.  The W51 cube
also has negative bowls / absorption of -2 to -4 K at 0.25 pc, so its peak map is not a total-power map.
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys
import numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
from scipy.ndimage import gaussian_filter, map_coordinates, uniform_filter1d
from scipy.spatial import cKDTree
from matplotlib import colormaps

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.abspath(os.path.join(HERE, '..', '..')), 'assets', 'hfs_builds')
ARGS = [a for a in sys.argv[1:] if not a.startswith('--')]
SMOOTHED = '--smoothed' in sys.argv[1:]
PNG = ARGS[0] if ARGS else os.path.expanduser('~/Downloads/JensKauffmann_DR21.png')
F_N2HP = '/Users/adam/work/w51/alma/FITS/W51-IRS2_feathered_n2hp_pbcorr_JvM.fits'
D_W51, D_DR21 = 5400., 1500.
CSS, W_DR21 = 768, 764                            # the DR21 image sits 4 px in from the slide's centre line
FOV_PC = 4.2 if SMOOTHED else 1.2                 # 1.2 pc = slide 9's frame (make_irs2_end.py)
PX_PER_PC = CSS / FOV_PC
BEAM_DR21 = 35.                                   # arcsec, effective [check]
VWIN = (46., 72.)
VMIN, VMAX = -0.385, 4.83                         # the figure's colour scale
CEN_W51 = SkyCoord('19h23m39.95s +14d31m06.5s').spherical_offsets_by(-6 * u.arcsec, 0 * u.arcsec)   # as make_irs2_end.py
W51D = SkyCoord('19h23m39.97s +14d31m08.6s')      # W51d / IRS2W, the IRS2 HII region
AS_PX_PNG = 120. / 78.0
VIR = colormaps['viridis']


def render(t, valid=None):
    x = np.clip((t - VMIN) / (VMAX - VMIN), 0, 1)
    rgb = VIR(np.nan_to_num(x))[..., :3]
    if valid is not None:
        rgb[~valid] = 0.
    return (rgb * 255).round().astype(np.uint8)


def png_xy(ra_s, dec_am):
    """PNG px of a position given as seconds of RA past 20:39:00 and arcmin of Dec past +42:00."""
    return 652.5 - ra_s * 15 * np.cos(np.radians(42 + dec_am / 60)) / AS_PX_PNG, 1408.5 - dec_am * 39.0


def frame_wcs(fov_pc):
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [CEN_W51.ra.deg, CEN_W51.dec.deg]
    w.wcs.crpix = [(CSS + 1) / 2] * 2; st = fov_pc * 206264.806 / D_W51 / CSS / 3600; w.wcs.cdelt = [-st, st]
    return w


def css(w, c):
    x, y = w.world_to_pixel(c); return round(float(x + 0.5), 1), round(float(CSS - (y + 0.5)), 1)


DR21_SRC = {'DR21': (1.1, 19 + 43 / 60), 'DR21(OH)': (0.8, 22 + 48 / 60)}

# ---------------- DR21 ----------------
a = np.asarray(Image.open(PNG).convert('RGB')).astype(float)
ty = np.array([1208.5, 914.5, 618.5, 324.5])      # colorbar ticks 1-4 K (y px)
p = np.polyfit(ty, [1., 2., 3., 4.], 1)
ys = np.arange(86, 1614)                          # inside the colorbar outline
lut, vals = a[86:1614, 1808:1826].mean(1), np.polyval(p, ys)
d, i = cKDTree(lut).query(a.reshape(-1, 3))
K = vals[i].reshape(a.shape[:2]); K[d.reshape(a.shape[:2]) > 25] = np.nan
good = np.isfinite(K)
fill = gaussian_filter(np.where(good, K, 0), 2) / np.maximum(gaussian_filter(good * 1., 2), 1e-6)
K = gaussian_filter(np.where(good, K, fill), 3.)  # softens the figure's ~6.5 px (10") data blocks; sigma 4.6" << the 35" resolution
s = (1 / PX_PER_PC) * (206264.806 / D_DR21) / AS_PX_PNG          # PNG px per CSS px
yy, xx = np.mgrid[0:CSS, 0:W_DR21]
if SMOOTHED:
    anchor_png, anchor_css = (652.5, 1408.5 - 22.5 * 39.0), ((W_DR21 - 1) / 2 + 0.5, (CSS - 1) / 2 + 0.5)   # RA 20:39:00, Dec 42:22:30 at the centre
else:
    cx9, cy9 = css(frame_wcs(FOV_PC), W51D)       # W51d in the W51 half; the DR21 image starts 4 px into the right half
    anchor_png, anchor_css = png_xy(*DR21_SRC['DR21']), (cx9 - (CSS - W_DR21), cy9)
    print(f'W51d at CSS ({cx9}, {cy9}) of the W51 frame: DR21 goes at the same place in the right half')
py = anchor_png[1] + (yy + 0.5 - anchor_css[1]) * s; px = anchor_png[0] + (xx + 0.5 - anchor_css[0]) * s
kd = map_coordinates(K, [py, px], order=1 if SMOOTHED else 3)
print(f'DR21: {s:.4f} PNG px per CSS px ({1 / s:.1f}x magnified); cut-out x {px.min():.0f}-{px.max():.0f}, y {py.min():.0f}-{py.max():.0f} (PNG px); '
      f'filled {np.mean(~good[int(py.min()):int(py.max()) + 1, int(px.min()):int(px.max()) + 1]) * 100:.1f}%; '
      f'range {kd.min():.2f}-{kd.max():.2f} K, {np.mean(kd > VMAX - 0.05) * 100:.1f}% of the panel at the 4.83 K ceiling; '
      f'35" beam = {BEAM_DR21 / AS_PX_PNG / s:.0f} CSS px')
Image.fromarray(render(kd)).save(os.path.join(OUT, 'w51irs2_dr21cmp_dr21.jpg' if SMOOTHED else 'w51irs2_dr21cmp_dr21_frame.jpg'), quality=92)
for nm, pos in DR21_SRC.items():
    xq, yq = png_xy(*pos)
    cx, cy = (xq - anchor_png[0]) / s + anchor_css[0], (yq - anchor_png[1]) / s + anchor_css[1]
    inside = 0 <= cx < W_DR21 and 0 <= cy < CSS
    print(f'  {nm} at CSS ({cx:.1f}, {cy:.1f}) of the DR21 image' + (f'; {kd[int(cy), int(cx)]:.2f} K' if inside else ' (outside)'))
print(f'colorbar: 0 K at {(0 - VMIN) / (VMAX - VMIN) * 100:.1f}%, 4 K at {(4 - VMIN) / (VMAX - VMIN) * 100:.1f}%; '
      f'0.2 pc = {0.2 * PX_PER_PC:.1f} px, 1 pc = {PX_PER_PC:.1f} px')
if not SMOOTHED:
    sys.exit()

# ---------------- W51 (--smoothed only) ----------------
cube = fits.open(F_N2HP, memmap=True)[0]; ch = cube.header
v = (ch['CRVAL3'] + (np.arange(ch['NAXIS3']) + 1 - ch['CRPIX3']) * ch['CDELT3']) / 1e3
pix = abs(ch['CDELT1']) * 3600
bw = np.sqrt(ch['BMAJ'] * ch['BMIN']) * 3600
tgt_beam = BEAM_DR21 * D_DR21 / D_W51
sig = np.sqrt(tgt_beam ** 2 - bw ** 2) / 2.3548 / pix
print(f'W51: smoothing {bw:.2f}" -> {tgt_beam:.2f}" ({tgt_beam / 206264.806 * D_W51:.3f} pc), sigma {sig:.1f} px')


def smooth(plane):
    ok = np.isfinite(plane)
    num = gaussian_filter(np.where(ok, plane, 0.), sig, mode='constant')
    den = gaussian_filter(ok * 1., sig, mode='constant')
    return num / np.maximum(den, 1e-6), den


sel = np.where((v >= VWIN[0] - 0.5) & (v <= VWIN[1] + 0.5))[0]
sm = np.empty((len(sel),) + cube.data.shape[1:], np.float32)
for k, c in enumerate(sel):
    sm[k], den = smooth(np.asarray(cube.data[c], float))
sm = uniform_filter1d(sm, 3, axis=0)
inwin = (v[sel] >= VWIN[0]) & (v[sel] <= VWIN[1])
pk = sm[inwin].max(0)
off = np.where((v < 30) | (v > 85))[0][::12]
offs = np.array([uniform_filter1d(np.array([smooth(np.asarray(cube.data[c + j], float))[0] for j in (-1, 0, 1)]), 3, axis=0)[1]
                 for c in off if 1 <= c < len(v) - 1])
rms = np.nanstd(offs, axis=0)
valid = den > 0.6
print(f'W51: peak over {VWIN} km/s; smoothed rms median {np.median(rms[valid]):.3f} K; peak in footprint max {pk[valid].max():.2f} K, '
      f'pct 50/90/99 {np.round(np.percentile(pk[valid], [50, 90, 99]), 2)}')

w = frame_wcs(FOV_PC)
wc = WCS(ch).celestial
t, _ = reproject_interp((np.where(valid, pk, np.nan), wc), w, shape_out=(CSS, CSS), order='bilinear')
vm, _ = reproject_interp((valid * 1., wc), w, shape_out=(CSS, CSS), order='bilinear')
vm = np.nan_to_num(vm) > 0.5
Image.fromarray(render(t, vm)[::-1]).save(os.path.join(OUT, 'w51irs2_dr21cmp_w51.jpg'), quality=92)
print(f'W51 panel: {np.mean(vm) * 100:.0f}% has data; peak {np.nanmax(t):.2f} K')
fr = 1.2 * PX_PER_PC
print(f'CSS: slide-9 1.2 pc frame box: left/top {(CSS - fr) / 2:.1f}, size {fr:.1f}')
for nm, c in {'W51 North': SkyCoord('19h23m40.051s +14d31m05.47s'), 'W51d HII': W51D}.items():
    print(f'  {nm} at CSS {css(w, c)}; peak there {t[CSS - 1 - int(css(w, c)[1]), int(css(w, c)[0])]:.2f} K')
