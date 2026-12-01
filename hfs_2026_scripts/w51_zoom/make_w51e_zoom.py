"""Slide 6 of hfs_extreme_2026.html: one zoom from the W51-E N2H+ filaments down to e2e, 2026-11-28. Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Usage:  python make_w51e_zoom.py [check]   (writes assets/hfs_builds/w51e_zoom_*; prints the slide geometry)

Every level is a north-up TAN grid on its own centre, NPIX^2 px shown at 768 CSS px, so the zoom between two levels
is a pure CSS translate + scale and the layers stay registered (positions from the FITS WCS; the N2H+ PNG through the
ridge_hfs_overlays W51E_FIT registration).
  L0  ALMA-IMF 12 m N2H+ 1-0 RGB of W51-E (B / G / R = 46-52 / 52-58 / 59-65 km/s), FOV 3.2 pc
  L1  ALMA-IMF B3 continuum (12 m, robust 0, 0.29 x 0.26"), FOV 0.8 pc; T_B log 0.6-200 K, inferno (slide 14: 0.3-300 K)
  L2  CH3OH rotational-diagram temperature map of e2 (Ginsburg+ 2017), FOV 5" = the map, centred on e2e; 'hot' 0-600 K
      as the published figure.  Pixels with no fit (0) are black; > 400 K values more than 1.5" from e2e (isolated
      fit failures at the map edge, white blobs in the published figure) are blanked; the hot region is untouched.
  L3  ALMA B3 long baselines (2017-10-06, 0.066 x 0.042"), FOV 1.72" on the e2w-e2e midpoint, log T_B
  L3c VLA Q band (45 GHz, 2016-12-26, 0.052 x 0.035") contours on L3.  The VLA image sits 28 mas W and 27 mas S of the
      ALMA images: cross-correlating e2w (free-free at both frequencies), smoothed to 0.075", gives a shift of
      -28.0 mas in x (= 28 mas E) and +26.8 mas N for the VLA; Goddi's 1.3 mm agrees with the ALMA B3 image to <10 mas
      (e2e +6.8 / -5.0, e2w +8.8 / -5.6 mas), so only the VLA is shifted.
  L4  ALMA 1.3 mm long baselines (Goddi+ 2020, 2015-10-30, 0.032 x 0.025"), FOV 0.7" on the e2e peak, log T_B
T_B = 1.222e6 S / (nu^2 bmaj bmin) [K; Jy/beam, GHz, arcsec], Rayleigh-Jeans.  Distance 5.4 kpc.
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys, json
import numpy as np, cv2
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import cm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'hfs_2026_scripts'))
import ridge_hfs_overlays as R
Image.MAX_IMAGE_PIXELS = None
OUT = os.path.join(ROOT, 'assets', 'hfs_builds')
W = '/Users/adam/work/w51/'
NPIX, CSS = 1536, 768.
D_PC = 5400.
AS_PER_PC = 206264.806 / D_PC
CHECK = 'check' in sys.argv[1:]

F_IMF = W + 'alma/almaimf/W51-E_B3_uid___A001_X1296_X10b_continuum_merged_12M_robust0_selfcal6_finaliter.image.tt0.pbcor.fits'
F_T = W + 'alma/FITS/12m/moments/CH3OH_e2_cutout_temperaturemap.fits'
F_LB = W + 'alma/w51e2.spw0thru19.14500.robust0.thr0.075mJy.mfs.I.startmod.selfcal7.image.tt0.pbcor.fits'
F_VQ = W + 'vla_q/FITS/W51e2w_QbandAarray_cont_spws_continuum_cal_clean_robust0_wproj.image.pbcor.fits'
F_G = W + 'alma/cycle3goddi/W51e2.cont.image.pbcor.fits'
VLA_SHIFT_MAS = (28.0, 26.8)          # move the VLA image this far east, north (see docstring)
VLA_RMS = 0.045e-3                    # Jy/beam, off-source MAD

SRC = {   # labels; e2w / e2e refined to the L3 peaks below
    'e2w': SkyCoord('19h23m43.910s +14d30m34.56s'), 'e2e': SkyCoord('19h23m43.965s +14d30m34.495s'),
    'e2nw': SkyCoord('19h23m43.874s +14d30m35.99s'), 'e8': SkyCoord('19h23m43.898s +14d30m28.28s'),
    'e1': SkyCoord(290.93274823, 14.50737698, unit='deg'), 'IRS2': SkyCoord('19h23m40.051s +14d31m05.47s'),
}


def tgt(c, fov):
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [c.ra.deg, c.dec.deg]
    w.wcs.crpix = [(NPIX + 1) / 2] * 2; s = fov / NPIX / 3600; w.wcs.cdelt = [-s, s]; return w


def css_xy(w, c):
    """CSS px (768 frame, y down) of sky position c on grid w."""
    x, y = w.world_to_pixel(c)
    k = CSS / NPIX
    return float((x + 0.5) * k), float(CSS - (y + 0.5) * k)


def tb(f, wt, shift_mas=None, nu=None):
    h = fits.open(f)[0]; hd = h.header.copy(); d = np.squeeze(h.data)
    if nu is None:
        nu = hd['CRVAL3'] / 1e9 if 'FREQ' in str(hd.get('CTYPE3', '')) else hd['RESTFRQ'] / 1e9
    bm = hd['BMAJ'] * 3600, hd['BMIN'] * 3600
    k = 1.222e6 / (nu ** 2 * bm[0] * bm[1])
    wc = WCS(hd).celestial
    if shift_mas:
        dec = np.deg2rad(wc.wcs.crval[1])
        wc.wcs.crval = [wc.wcs.crval[0] + shift_mas[0] / 3.6e6 / np.cos(dec), wc.wcs.crval[1] + shift_mas[1] / 3.6e6]
    o, _ = reproject_interp((np.nan_to_num(d), wc), wt, shape_out=(NPIX, NPIX), order='bicubic')   # NaN would spread through the spline
    print(f'  {os.path.basename(f)[:44]}: {nu:.2f} GHz, beam {bm[0]:.3f} x {bm[1]:.3f}", 1 mJy/beam = {k * 1e-3:.2f} K, '
          f'T_B max in frame {np.nanmax(o) * k:.0f} K')
    return o * k, o, k


def logmap(t, lo, hi, cmap='inferno'):
    x = np.clip(np.log10(np.clip(np.nan_to_num(t, nan=0), lo, None) / lo) / np.log10(hi / lo), 0, 1)
    return (cm.get_cmap(cmap)(x)[..., :3] * 255).round().astype(np.uint8)


def save(rgb_bottom_up, name, q=92):
    """rgb array with row 0 = south -> file with row 0 = north"""
    a = np.flipud(rgb_bottom_up)
    p = os.path.join(OUT, name)
    if name.endswith('.jpg'):
        Image.fromarray(a).save(p, quality=q, subsampling=0, optimize=True)
    else:
        Image.fromarray(a).save(p, optimize=True)
    print(f'  wrote {name} ({os.path.getsize(p) / 1e3:.0f} kB)')


# ------------------------------------------------------------------------------------------------ levels
mid = SkyCoord((SRC['e2w'].ra + SRC['e2e'].ra) / 2, (SRC['e2w'].dec + SRC['e2e'].dec) / 2)
hT = fits.open(F_T)[0]
cT = WCS(hT.header).celestial.pixel_to_world((hT.data.shape[1] - 1) / 2, (hT.data.shape[0] - 1) / 2)
LEVELS = [   # name, centre, FOV (arcsec)
    ('L0', mid.spherical_offsets_by(-12 * u.arcsec, 4 * u.arcsec), 3.2 * AS_PER_PC),
    ('L1', SkyCoord(mid.ra, mid.dec - 3.3 * u.arcsec), 0.8 * AS_PER_PC),
    ('L2', cT, 5.0),
    ('L3', mid, 1.72),
    ('L4', SRC['e2e'], 0.70),
]
WT = {n: tgt(c, f) for n, c, f in LEVELS}
FOV = {n: f for n, c, f in LEVELS}
yy, xx = np.mgrid[0:NPIX, 0:NPIX]

# L3 first: refine e2w / e2e to the long-baseline 3 mm peaks
print('L3 ALMA B3 long baselines')
t3, raw3, k3 = tb(F_LB, WT['L3'])
for nm in ['e2w', 'e2e']:
    x, y = WT['L3'].world_to_pixel(SRC[nm]); r = int(0.12 / (FOV['L3'] / NPIX))
    x, y = int(round(float(x))), int(round(float(y)))
    sub = t3[y - r:y + r + 1, x - r:x + r + 1]
    j, i = np.unravel_index(np.nanargmax(sub), sub.shape)
    c = WT['L3'].pixel_to_world(x - r + i, y - r + j)
    print(f'  {nm} peak {c.to_string("hmsdms", precision=4)} ({c.separation(SRC[nm]).to(u.mas):.0f} from the label position), '
          f'{np.nanmax(sub):.0f} K')
    SRC[nm] = c
print(f'  e2w-e2e: {SRC["e2w"].separation(SRC["e2e"]).arcsec:.3f}" = {SRC["e2w"].separation(SRC["e2e"]).arcsec * D_PC:.0f} au, '
      f'PA {SRC["e2w"].position_angle(SRC["e2e"]).deg:.0f} deg')
if not CHECK:
    save(logmap(t3, 4., 2000.), 'w51e_zoom_L3_lb3mm.jpg')

# L3c: VLA Q contours, shifted
print('L3c VLA Q contours')
_, rawq, kq = tb(F_VQ, WT['L3'], shift_mas=VLA_SHIFT_MAS, nu=45.)   # header has no frequency; Q band ~45 GHz
lev = np.array([20, 80, 320]) * VLA_RMS
print('  levels (mJy/beam):', np.round(lev * 1e3, 2), ' peak in frame', round(np.nanmax(rawq) * 1e3, 1))
for nm in ['e2w', 'e2e']:
    x, y = WT['L3'].world_to_pixel(SRC[nm]); r = int(0.06 / (FOV['L3'] / NPIX))
    x, y = int(round(float(x))), int(round(float(y)))
    print(f'  VLA Q near {nm}: {np.nanmax(rawq[y - r:y + r + 1, x - r:x + r + 1]) * 1e3:.2f} mJy/beam '
          f'({np.nanmax(rawq[y - r:y + r + 1, x - r:x + r + 1]) / VLA_RMS:.0f} sigma); ALMA 3 mm {np.nanmax(raw3[y - r:y + r + 1, x - r:x + r + 1]) * 1e3:.1f}')
if not CHECK:
    fig = plt.figure(figsize=(NPIX / 100, NPIX / 100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(-0.5, NPIX - 0.5); ax.set_ylim(NPIX - 0.5, -0.5); ax.axis('off')
    ax.contour(np.flipud(np.nan_to_num(rawq)), levels=lev, colors=['#5ff4ff'], linewidths=[2.6, 3.0, 3.4])
    p = os.path.join(OUT, 'w51e_zoom_L3c_vla7mm.png'); fig.savefig(p, transparent=True, dpi=100); plt.close(fig)
    print(f'  wrote {os.path.basename(p)} ({os.path.getsize(p) / 1e3:.0f} kB)')

if not CHECK:
    # L0: N2H+ RGB
    print('L0 N2H+')
    png, mxf = R.FIELDS['W51-E']
    a = np.asarray(Image.open(png).convert('RGB')); Hp = a.shape[0]
    bg = R._bg_mask(a, 'W51-E')
    kx, ky, x0, y0 = R.W51E_FIT
    wc = WCS(fits.getheader(mxf)).celestial
    xc, yc = wc.world_to_pixel(WT['L0'].pixel_to_world(xx, yy))
    U = ((xc - x0) * kx).astype(np.float32); V = (Hp - 1 - (yc - y0) * ky).astype(np.float32)
    rgb = cv2.remap(a, U, V, cv2.INTER_LINEAR, borderMode=cv2.BORDER_CONSTANT, borderValue=0)
    m = cv2.remap(bg.astype(np.uint8), U, V, cv2.INTER_NEAREST, borderMode=cv2.BORDER_CONSTANT, borderValue=1).astype(bool)
    rgb[m] = 0
    print(f'  outside the mosaic: {100 * m.mean():.1f}% of the frame')
    save(rgb, 'w51e_zoom_L0_n2hp.jpg')

    # L1: ALMA-IMF B3
    print('L1 ALMA-IMF B3')
    t1, _, _ = tb(F_IMF, WT['L1'])
    save(logmap(t1, 0.6, 200.), 'w51e_zoom_L1_almaimf3mm.jpg')

    # L2: CH3OH temperature
    print('L2 CH3OH temperature')
    T = np.array(hT.data, float); wT = WCS(hT.header).celestial
    ok = (T > 0) & np.isfinite(T)
    jj, ii = np.mgrid[0:T.shape[0], 0:T.shape[1]]
    xe, ye = wT.world_to_pixel(SRC['e2e'])
    rr = np.hypot(ii - xe, jj - ye) * abs(wT.wcs.cdelt[1]) * 3600
    bad = ok & (T > 400) & (rr > 1.5)
    print(f'  fitted px {ok.sum()}, blanked edge failures {bad.sum()}, T > 600 K within 1.5" of e2e: {(ok & (T > 600) & (rr <= 1.5)).sum()} px')
    ok &= ~bad
    Tz = np.where(ok, np.clip(T, 0, 600), 0.)
    num, _ = reproject_interp((Tz, wT), WT['L2'], shape_out=(NPIX, NPIX), order='bilinear')
    den, _ = reproject_interp((ok.astype(float), wT), WT['L2'], shape_out=(NPIX, NPIX), order='bilinear')
    Ti = np.where(np.nan_to_num(den) > 0.5, np.nan_to_num(num) / np.clip(np.nan_to_num(den), 1e-3, None), 0)
    x = np.clip(Ti / 600., 0, 1)
    save((cm.get_cmap('hot')(x)[..., :3] * 255).round().astype(np.uint8), 'w51e_zoom_L2_ch3ohT.jpg')
    g = [mpl for mpl in (cm.get_cmap('hot')(np.linspace(0, 1, 7))[:, :3] * 255).round().astype(int)]
    print('  colourbar CSS: linear-gradient(to right, ' + ', '.join(f'rgb({r},{gg},{b})' for r, gg, b in g) + ')')

    # L4: Goddi 1.3 mm
    print('L4 ALMA 1.3 mm (Goddi+ 2020)')
    t4, _, _ = tb(F_G, WT['L4'])
    save(logmap(t4, 12., 700.), 'w51e_zoom_L4_goddi1mm.jpg')

# ------------------------------------------------------------------------------------------------ geometry for the slide
print('\nGEOMETRY (CSS px in the 768 x 768 frame)')
geo = {}
for (n0, c0, f0), (n1, c1, f1) in zip(LEVELS[:-1], LEVELS[1:]):
    Qx, Qy = css_xy(WT[n0], c1)
    S = f0 / f1
    geo[n1] = dict(S=S, Q=(Qx, Qy))
    print(f'{n0} -> {n1}: S = {S:.4f}; {n1} centre in {n0} at ({Qx:.2f}, {Qy:.2f}); box left {Qx - 384 / S:.2f} top {Qy - 384 / S:.2f} '
          f'size {768 / S:.2f}')
    print(f'   {n1} future: translate({Qx - 384 / S:.3f}px,{Qy - 384 / S:.3f}px) scale({1 / S:.6f})')
    print(f'   {n0} past:   translate({384 - S * Qx:.3f}px,{384 - S * Qy:.3f}px) scale({S:.5f})')
for n, c, f in LEVELS:
    pxas = CSS / f
    labs = {k: tuple(round(v, 1) for v in css_xy(WT[n], s)) for k, s in SRC.items()}
    labs = {k: v for k, v in labs.items() if -20 < v[0] < 788 and -20 < v[1] < 788}
    print(f'{n}: centre {c.to_string("hmsdms", precision=3)}, FOV {f:.3f}" = {f / AS_PER_PC:.4f} pc = {f * D_PC:.0f} au; '
          f'{pxas:.3f} px/arcsec; 1 pc = {pxas * AS_PER_PC:.1f} px, 0.1 pc = {pxas * AS_PER_PC / 10:.1f} px, '
          f'5000 au = {pxas * 5000 / D_PC:.1f} px, 1000 au = {pxas * 1000 / D_PC:.1f} px, 500 au = {pxas * 500 / D_PC:.1f} px')
    print('   sources:', labs)
