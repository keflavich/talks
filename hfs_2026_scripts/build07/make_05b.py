"""Companion of make_07.py for the new slide after 5-outflow-escape-valve (temporary id 5.1-w51e-sgrb2n-layers), 2026-11-29:
W51-E and Sgr B2 N "just like" slide 14 (W51-IRS2 / Sgr B2 M).  Generated from make_07.py with only the centres, the W51 ALMA
file and the output names changed (Adam: "make a side-by-side of W51e and Sgr B2 N just like we have in current slide 14").
Centres: W51-E midway between e2 and e8 (19h23m43.92s +14d30m31.4s); Sgr B2 N on the N hot core (17h47m19.87s -28d22m18.4s).
Original docstring follows.

Slide 0.7 build (now slide 14, 14-survive-into-hii-phase, of hfs_extreme_2026.html): W51-IRS2 and Sgr B2 M, each in ONE north-up frame at the SAME physical scale
(2.0 x 1.82 pc, 920 x 837 px -> 0.002174 pc/px), layers NIRCam short -> NIRCam long -> MIRI -> ALMA 3 mm.

Orientation (verified 2026-11-27, not taken from memory):
  W51 PNGs (5645x2506) are the f480m i2d grid; FITS = flipud(PNG) (r = 0.993 vs the f480m FITS).
  assets/w51irs2_nircam.png = w51_RGB_182-162-140 rotated ~180 deg at 0.5x pixel (SIFT, 68 inliers), brighter stretch.
  Sgr B2 11463x5195 PNGs: pyavm WCS with FITS = flipud(PNG) (r = 0.81 vs the MIRI f770w i2d).
  Sgr B2 5650x2508 PNGs: their AVM is 180 deg off; mapped onto the 11463 grid by SIFT + ECC (scale 2.015, rot 179.52 deg).
Distances: W51 5.4 kpc; Sgr B2 8.2 kpc.
"""
import warnings; warnings.filterwarnings('ignore')
import sys, os, numpy as np, cv2, pyavm
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
Image.MAX_IMAGE_PIXELS = None

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
NX, NY = 920, 837
FIELD_PC = 2.0
PCPX = FIELD_PC / NX
J = '/Users/adam/work/w51/jwst/'
JS = '/Users/adam/work/sgrb2/jwst/'


def target(center, d_pc):
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [center.ra.deg, center.dec.deg]
    w.wcs.crpix = [(NX + 1) / 2, (NY + 1) / 2]
    s = PCPX / d_pc * 206264.806 / 3600
    w.wcs.cdelt = [-s, s]
    return w


def grid_world(wt):
    yy, xx = np.mgrid[0:NY, 0:NX]
    return wt.pixel_to_world(xx, yy)            # FITS-convention target (row 0 = bottom)


def remap(png_rgb, xs, ys):
    """sample a PNG (top-down rows) at PNG pixel coords; return FITS-convention target array, then flip for display"""
    out = cv2.remap(png_rgb, xs.astype(np.float32), ys.astype(np.float32), cv2.INTER_LINEAR, borderMode=cv2.BORDER_CONSTANT, borderValue=0)
    return np.flipud(out)                        # display orientation (north up)


from scipy import ndimage as ndi


def fill_sat(rgb, thr=230, low=40, max_frac=0.06, bfrac=0.6, iters=3, chanfill=False):
    """saturated cores -> white.  A pixel run is treated as saturated if, in some channel, it is a near-zero hole
    (median <= low) enclosed by >= bfrac bright (>= thr) boundary, smaller than max_frac of the frame.
    Holes may touch the frame edge (edge counted as enclosing, but not in the boundary fraction)."""
    rgb = np.clip(rgb, 0, 255).astype(np.uint8).copy()
    H, W = rgb.shape[:2]
    sat = np.zeros((H, W), bool)
    for it in range(iters):
        for c in range(3):
            ch = rgb[:, :, c]
            B = ch >= thr
            holes = ndi.binary_fill_holes(np.pad(B, 1, constant_values=True))[1:-1, 1:-1] & ~B
            lab, n = ndi.label(holes)
            for i, sl in enumerate(ndi.find_objects(lab), start=1):
                if sl is None: continue
                sl2 = tuple(slice(max(q.start - 3, 0), q.stop + 3) for q in sl)
                comp = lab[sl2] == i
                if comp.sum() > max_frac * H * W or np.median(ch[sl2][comp]) > low: continue
                ring = ndi.binary_dilation(comp, iterations=2) & ~comp
                if ring.sum() and B[sl2][ring].mean() < bfrac: continue
                sat[sl2] |= comp
            rgb[sat] = 255
            # pass B: colour-anomalous runs (this channel ~0 while another is at the top) bordered by this channel's bright pixels
            oth = np.max(np.delete(rgb, c, axis=2), axis=2)
            cand = (rgb[:, :, c] <= low) & (oth >= thr) & ~sat
            lab, n = ndi.label(cand)
            Bc = (rgb[:, :, c] >= thr) | sat
            for i, sl in enumerate(ndi.find_objects(lab), start=1):
                if sl is None: continue
                sl2 = tuple(slice(max(q.start - 3, 0), q.stop + 3) for q in sl)
                comp = lab[sl2] == i
                if comp.sum() > 2.5 * max_frac * H * W: continue
                ring = ndi.binary_dilation(comp, iterations=2) & ~comp & ~cand[sl2]
                if ring.sum() and Bc[sl2][ring].mean() >= 0.5:
                    sat[sl2] |= comp
            rgb[sat] = 255
    # pass D: per channel, a clipped-to-zero run enclosed by that same channel's bright pixels is a saturated
    # core in that filter -> set only that channel to the top (cyan M core in Sgr B2 25.5 um, green star centres)
    for c in (range(3) if chanfill else []):
        ch = rgb[:, :, c]
        lab, n = ndi.label((ch <= 8) & ~sat)
        for i, sl in enumerate(ndi.find_objects(lab), start=1):
            if sl is None: continue
            sl2 = tuple(slice(max(q.start - 3, 0), q.stop + 3) for q in sl)
            comp = lab[sl2] == i
            if comp.sum() > 0.07 * H * W: continue
            ring = ndi.binary_dilation(comp, iterations=3) & ~comp
            small = comp.sum() <= 200                      # star cores: halo in this filter is fainter
            if ring.sum() and (ch[sl2][ring] >= (80 if small else 120)).mean() >= (0.6 if small else 0.55):
                rim = ndi.binary_dilation(comp, iterations=1) & ~comp
                sub = ch[sl2]
                sub[rim] = np.maximum(sub[rim], (sub[rim].astype(int) + 255) // 2)
                sub[comp] = 255
    # pass C: small saturated star cores (dark or off-colour pixels) inside a bright halo
    mx, mn = rgb.max(2), rgb.min(2)
    cand = ((mx <= 60) | ((mn <= low) & (mx >= thr))) & ~sat
    lab, n = ndi.label(cand)
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        if sl is None: continue
        sl2 = tuple(slice(max(q.start - 3, 0), q.stop + 3) for q in sl)
        comp = lab[sl2] == i
        if comp.sum() > 400: continue
        ring = ndi.binary_dilation(comp, iterations=2) & ~comp & ~cand[sl2]
        if ring.sum() and (mn[sl2][ring] >= 150).mean() >= 0.7:
            sat[sl2] |= comp
    sat = ndi.binary_dilation(sat, iterations=1)          # swallow the 1-px antialiased rim
    rgb[sat] = 255
    return rgb, sat


def save(arr, name, fill=True, chanfill=False):
    arr = np.clip(arr, 0, 255).astype(np.uint8)
    if fill:
        arr, sat = fill_sat(arr, chanfill=chanfill)
        print('  saturated -> white:', round(100 * sat.mean(), 2), '% of', name)
    Image.fromarray(arr).save(os.path.join(OUT, name), optimize=True)
    print('wrote', name)


def asinh_stretch(d, lo, hi, soft):
    x = np.clip((d - lo) / (hi - lo), 0, None)
    return np.clip(np.arcsinh(x / soft) / np.arcsinh(1 / soft), 0, 1)


# ----------------------------------------------------------------------------- W51-IRS2
w480 = WCS(fits.getheader(J + 'jw06151-o001_t003_nircam_clear-f335m_i2d.fits', 'SCI'))
H51 = 2506
ex = np.asarray(Image.open('/Users/adam/Dropbox (Personal)/talks/talks/assets/w51irs2_nircam.png').convert('RGB'))
Mex = np.array([[-0.4961, 0.0041, 2796.0421], [-0.0041, -0.4961, 1323.401]])     # existing (u,v) -> W51 PNG (x,y)
cx, cy = Mex @ np.array([ex.shape[1] / 2, ex.shape[0] / 2, 1])
c51 = SkyCoord('19h23m43.92s +14d30m31.4s')                     # W51-E: between e2 and e8
print('W51-E field center:', c51.to_string('hmsdms'))
wt51 = target(c51, 5400.)
g = grid_world(wt51)
x, y = w480.world_to_pixel(g)
xs, ys = x, H51 - 1 - y

# tone curve: 182-162-140 PNG -> the look of the existing image (per channel, monotone LUT)
p = np.asarray(Image.open(J + 'w51_RGB_182-162-140.png').convert('RGB'))
wex = cv2.warpAffine(p, Mex, (ex.shape[1], ex.shape[0]), flags=cv2.WARP_INVERSE_MAP | cv2.INTER_LINEAR)
luts = []
for c in range(3):
    src, dst = wex[:, :, c].ravel(), ex[:, :, c].ravel()
    lut = np.array([np.median(dst[src == v]) if (src == v).sum() > 20 else np.nan for v in range(256)])
    ok = np.isfinite(lut); lut = np.interp(np.arange(256), np.arange(256)[ok], lut[ok])
    luts.append(np.maximum.accumulate(lut).astype(np.uint8))
np.save(os.path.join(OUT, 'w51_short_luts.npy'), np.array(luts))
s51 = remap(p, xs, ys)
s51 = np.stack([luts[c][s51[:, :, c]] for c in range(3)], -1)
save(s51, 'w51e_nircam_short.png')

lng = remap(np.asarray(Image.open(J + 'w51_RGB_410-405-360.png').convert('RGB')), xs, ys)
save(lng, 'w51e_nircam_long.png')

# MIRI from the i2d FITS: R = F2100W, G = F1280W, B = F770W (closest to Sgr B2's 25.5 / 12.8 / 7.7 um).
# Coverage gaps (NaN strips, different per filter) are filled from the adjacent filter, cosmetic only.
x = {}
for f in ['f560w', 'f770w', 'f1000w', 'f1280w']:
    hd = fits.open(J + f'jw06151-o002_t001_miri_{f}_i2d.fits')['SCI']
    d, _ = reproject_interp((hd.data, WCS(hd.header)), wt51, shape_out=(NY, NX))
    d = np.flipud(d)
    d0 = d.copy()
    bad = ~np.isfinite(d) | (d < 0)                     # negative = saturated-ramp garbage (IRS2), or IR-dark lanes (W51-E, below)
    d[ndi.binary_dilation(bad, iterations=4)] = np.nan  # and the few-pixel garbage rim around it
    lo, hi = np.nanpercentile(d, 5), np.nanpercentile(d, 99.7)
    v = asinh_stretch(d, lo, hi, 0.08); v[~np.isfinite(d)] = np.nan
    # bad runs enclosed by bright emission are saturated cores -> top of the stretch; the rest are coverage gaps
    lab, n = ndi.label(np.isnan(v)); nsat = 0
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        sl2 = tuple(slice(max(q.start - 4, 0), q.stop + 4) for q in sl)
        comp = lab[sl2] == i
        ring = ndi.binary_dilation(comp, iterations=3) & ~comp & np.isfinite(v[sl2])
        if ring.sum() and np.median(v[sl2][ring]) >= 0.5:
            v[sl2][comp] = 1.0; nsat += comp.sum()
        else:
            # W51-E: most negative runs are the IR-dark lanes (10 um silicate absorption below the i2d background pedestal),
            # real dark sky, not saturation: restore the data there (clipped at 0) instead of the neighbour-filter fill
            fin = comp & np.isfinite(d0[sl2])
            v[sl2][fin] = asinh_stretch(np.clip(d0[sl2][fin], 0, None), lo, hi, 0.08)
    print('  MIRI', f, 'saturated px set to top:', nsat, ' gap px left for neighbour fill:', int(np.isnan(v).sum()))
    x[f] = v
def chain(*fs):
    out = x[fs[0]].copy()
    for f in fs[1:]:
        both = np.isfinite(out) & np.isfinite(x[f]) & (out > 0.05) & (out < 0.9)
        k = np.median(out[both] / np.clip(x[f][both], 1e-3, None)) if both.sum() > 100 else 1.0
        m = np.isnan(out); out[m] = np.clip(k * x[f][m], 0, 1)
    return np.nan_to_num(out, nan=0)
# F2100W i2d: 67% of finite pixels < 0 (median -2500 MJy/sr: background pedestal) -> not used; R/G/B = F1280W/F1000W/F770W
mir = np.stack([chain('f1280w', 'f1000w', 'f770w'), chain('f1000w', 'f1280w', 'f770w'), chain('f770w', 'f1000w', 'f560w')], -1)
save(mir * 255, 'w51e_miri.png')


# ----------------------------------------------------------------------------- ALMA helper (same T_B colour scale)
def alma_tb(f, wt):
    h = fits.open(f)[0]; hd = h.header
    d = np.squeeze(h.data)
    nu = hd.get('CRVAL3') if 'FREQ' in str(hd.get('CTYPE3', '')) else hd.get('RESTFRQ')
    nu = nu / 1e9 if nu else 96.0                           # Sgr B2 2014 mosaic header has no frequency: 96 GHz assumed [check]
    bm = hd['BMAJ'] * 3600, hd['BMIN'] * 3600
    tb = 1.222e6 * d / (nu ** 2 * bm[0] * bm[1])          # Jy/beam -> K (Rayleigh-Jeans)
    out, _ = reproject_interp((tb, WCS(hd).celestial), wt, shape_out=(NY, NX))
    print(os.path.basename(f)[:40], 'nu', round(nu, 2), 'GHz beam', np.round(bm, 3), 'Tb max in field', round(np.nanmax(out), 1))
    return np.flipud(out)


import matplotlib; matplotlib.use('Agg')
from matplotlib import cm
CMAP = cm.get_cmap('inferno')


def alma_rgb(tb, tmin=0.3, tmax=300.):
    x = np.clip(np.log10(np.clip(np.nan_to_num(tb, nan=0), tmin, None) / tmin) / np.log10(tmax / tmin), 0, 1)
    return CMAP(x)[:, :, :3] * 255


tb51 = alma_tb('/Users/adam/work/w51/alma/almaimf/W51-E_B3_uid___A001_X1296_X10b_continuum_merged_12M_robust0_selfcal6_finaliter.image.tt0.fits', wt51)
save(alma_rgb(tb51), 'w51e_alma3mm.png', fill=False)

# ----------------------------------------------------------------------------- Sgr B2 M
cM = SkyCoord('17h47m19.87s', '-28d22m18.4s', frame='icrs')     # Sgr B2 N hot core
wtB = target(cM, 8200.)
g = grid_world(wtB)
big = JS + 'SgrB2_RGB_2550-1280-770.png'
wbig = pyavm.AVM.from_image(big).to_wcs()
# (2026-11-30) the AVM of the 11463 x 5195 PNG is off by a constant: its content sits 0.25" E and 1.55" S of the
# jw05365-o002_t002_miri_f770w_i2d.fits WCS (cross-correlation in five 30" boxes across the mosaic: N, M, S, NE, W; all
# the same to 0.01"), and that FITS WCS matches the published Budaiev+ 2026 MIRI panel (registered on the 3 mm) to 0.03".
# The earlier orientation check (r = 0.81 vs the f770w i2d) did not test the shift.  Correct it: true = AVM + (0.25" W, 1.55" N).
AVM_FIX = (0.25, 1.55)                                 # arcsec west, north
wbig.wcs.crval = [wbig.wcs.crval[0] - AVM_FIX[0] / 3600 / np.cos(np.radians(wbig.wcs.crval[1])), wbig.wcs.crval[1] + AVM_FIX[1] / 3600]
HB = 5195
X, Y = wbig.world_to_pixel(g)
XB, YB = X, HB - 1 - Y                                # 11463-grid PNG coords
miriB = remap(np.asarray(Image.open(big).convert('RGB')), XB, YB)
save(miriB, 'sgrb2n_miri.png', chanfill=True)

# 5650-grid PNGs: a(x,y) -> big(X,Y) via M2 (SIFT) refined by ECC on /4 images
M2 = np.array([[-2.0147, -0.017, 11439.5573], [0.017, -2.0147, 5077.7089]])
ecc = np.load(os.path.join(os.path.dirname(__file__), 'ecc_warp.npy')).astype(float)   # maps /4 big coords -> /4 warped-a coords (INVERSE_MAP)
A = np.vstack([M2, [0, 0, 1]])
S4 = np.diag([0.25, 0.25, 1]); E = np.vstack([ecc, [0, 0, 1]])
# warped-a(/4) = S4 A a ; ECC: big(/4) q  ->  warped-a(/4) E q  ; so a = A^-1 S4^-1 E S4 big
T = np.linalg.inv(A) @ np.linalg.inv(S4) @ E @ S4
pts = np.stack([XB.ravel(), YB.ravel(), np.ones(XB.size)])
ax, ay = (T @ pts)[:2]
ax, ay = ax.reshape(XB.shape), ay.reshape(XB.shape)
shortB = remap(np.asarray(Image.open(JS + 'SgrB2_RGB_187-182-150.png').convert('RGB')), ax, ay)
shortB = np.stack([luts[c][shortB[:, :, c]] for c in range(3)], -1)
# at Sgr B2 N the M-fitted 5650 -> 11463 mapping is off by (+1.0, -1.6) display px (0.05", -0.09"; F480M cross-correlation of
# the check layer, the same in all four quadrants): shift the 5650-grid layers onto the 11463 (AVM) grid
SHN = (1.0, -1.6, 0)
shortB = ndi.shift(shortB.astype(float), SHN, order=1, mode='nearest')
save(shortB, 'sgrb2n_nircam_short.png')
lngB = remap(np.asarray(Image.open(JS + 'SgrB2_RGB_410-405-360.png').convert('RGB')), ax, ay)
lngB = np.clip(ndi.shift(lngB.astype(float), SHN, order=1, mode='nearest'), 0, 255).astype(np.uint8)
save(lngB, 'sgrb2n_nircam_long.png', chanfill=True)
# alignment check layer: F480M from the big grid vs from the 5650 grid
chk_big = remap(np.asarray(Image.open(JS + 'SgrB2_RGB_2550-770-480.png').convert('RGB'))[:, :, 2].copy(), XB, YB)
chk_sml = remap(np.asarray(Image.open(JS + 'SgrB2_RGB_480-410-360.png').convert('RGB'))[:, :, 0].copy(), ax, ay)
chk_sml = ndi.shift(chk_sml.astype(float), SHN[:2], order=1, mode='nearest')
save(np.stack([chk_sml, chk_big, chk_big], -1), 'check_sgrb2n_f480m_red5650_cyan11463.png', fill=False)

tbB = alma_tb('/Users/adam/work/sgrb2/alma/FITS/SgrB2_selfcal_TCTE7m_continuum_best.fits', wtB)
save(alma_rgb(tbB), 'sgrb2n_alma3mm.png', fill=False)
print('pc/px', PCPX, 'W51 arcsec/px', PCPX / 5400 * 206264.8, 'SgrB2 arcsec/px', PCPX / 8200 * 206264.8)
