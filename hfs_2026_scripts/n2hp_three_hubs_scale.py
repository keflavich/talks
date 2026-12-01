"""Slide 50.1 (50.1-n2hp-three-hubs-same-scale) of hfs_extreme_2026.html: pixel scales of the three ALMA-IMF N2H+ RGB
PNGs of colloquium_nov2025_vienna.html #/48 (G010.62, W51-IRS2, G012.80 = W33 Main), and the slide geometry that puts
them on one physical scale.

The PNGs (colloquium_assets/*_B3_spw0_12M_n2hp.image.rgb.png) come from ~/work/alma-imf/analysis/n2hp_pretty_pictures.py
(velocity-slab moment-0 RGB of the 12m n2hp line cubes, north up, no axes, no WCS).  Their angular pixel scale is fit
against the N2H+ moment-0 FITS of the same mosaic (~/work/alma-imf/n2hpm0/*_spw0.JvM.image.fits.n2hp.m0.fits):
  footprint  G010.62, G012.80: the mosaic outline (PNG non-blank vs FITS finite): bounding box, then IoU over scale/shift.
  emission   W51-IRS2 (the PNG was cropped inside its mosaic after rendering, so its outline gives nothing): for each
             trial scale a phase correlation gives the shift, and the Pearson r of the overlap ranks the scales.
             Check on G012.80: emission 0.0470 vs footprint 0.0464 arcsec/px (1.4%).
Results (2026-12-01): G010.62 0.04051, W51-IRS2 0.03945, G012.80 0.04637 arcsec per PNG pixel (~2%).
Distances: G010.62 4.95 kpc (Sanna+ 2014), W51 5.4 kpc (Sato+ 2010; n2hp_pretty_pictures.py used Xu+ 2009's 5.1 kpc),
W33 2.4 kpc (Immer+ 2013).

Slide assets (--assets): assets/hfs_builds/n2hp3_<field>_dk.jpg, 1476 px wide (3 x the 492 px panel).  G010.62 and G012.80
lose matplotlib's white figure margin and the 1 px grey edge of the axes; W51-IRS2's opaque grey (71,71,71) outside the
mosaic (from a later re-export) becomes black.  The originals in colloquium_assets/ are unchanged.

Slide 4 overlay (--alpha): assets/hfs_builds/n2hp_G012.80_alpha.png, W33 Main for slide 4 (4-ridge-hfs-overlays, Böhm's
talk build) on that slide's 6 x 6 pc panels: same crop, but the black outside the mosaic is transparent, 620 px wide; the
slide shows it at FRAME_PX_PER_PC x its field in pc (printed).

Usage:  python -I n2hp_three_hubs_scale.py [--refit] [--assets] [--alpha]   (without --refit it uses the fitted scales above)
"""
import sys, warnings
import numpy as np
warnings.filterwarnings('ignore')

PNG = '/Users/adam/Dropbox (Personal)/talks/talks/colloquium_assets/{}_B3_spw0_12M_n2hp.image.rgb.png'
M0 = '/Users/adam/work/alma-imf/n2hpm0/{}_B3_spw0_12M_spw0.JvM.image.fits.n2hp.m0.fits'
FIELDS = [  # name, distance [kpc], fitted arcsec per PNG px, method
    ('G010.62', 4.95, 0.04051, 'footprint'),
    ('W51-IRS2', 5.4, 0.03945, 'emission'),
    ('G012.80', 2.4, 0.04637, 'footprint'),
]
PANEL = 492.0          # slide px: panel width (1536 px slide: 12 + 3 x 492 + 2 x 18 + 12)
OUTW = 1476            # px width of the slide JPEGs
OUT = '/Users/adam/Dropbox (Personal)/talks/talks/assets/hfs_builds/n2hp3_{}_dk.jpg'
AU_PER_PC = 206264.806
FRAME_PX_PER_PC = 396.09 / 6 * 1.25   # slide 4: a 6 pc panel axis is 396.09 figstack px, and the figstack is scaled 1.25
ALPHA_OUT = '/Users/adam/Dropbox (Personal)/talks/talks/assets/hfs_builds/n2hp_{}_alpha.png'


def _load(png, fitsf, DS):
    from PIL import Image
    from astropy.io import fits
    from astropy import wcs
    Image.MAX_IMAGE_PIXELS = None
    im = Image.open(png).convert('RGBA'); W0, H0 = im.size
    a = np.asarray(im.resize((W0 // DS, H0 // DS), Image.BILINEAR)).astype(float)
    d = np.flipud(fits.getdata(fitsf).squeeze().astype(float))      # PNG row 0 = north
    pix = wcs.utils.proj_plane_pixel_scales(wcs.WCS(fits.getheader(fitsf)).celestial)[0] * 3600
    return a, d, pix, W0, H0


def fit_footprint(png, fitsf, DS=8):
    from scipy import ndimage
    a, d, pix, W0, H0 = _load(png, fitsf, DS)
    mp = (a[..., 3] > 128) & (a[..., :3].sum(-1) > 25)
    mp = ndimage.binary_fill_holes(ndimage.binary_opening(mp, iterations=2))
    lab, n = ndimage.label(mp); mp = lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1)
    mf = ndimage.binary_fill_holes(np.isfinite(d))
    def bbox(m):
        ys, xs = np.nonzero(m); return xs.min(), xs.max(), ys.min(), ys.max()
    px0, px1, py0, py1 = bbox(mp); fx0, fx1, fy0, fy1 = bbox(mf)
    sx, sy = (px1 - px0) / (fx1 - fx0), (py1 - py0) / (fy1 - fy0)
    best = (0,)
    for s in np.linspace(min(sx, sy) * 0.95, max(sx, sy) * 1.05, 41):
        z = ndimage.zoom(mf.astype(float), s, order=1) > 0.5
        zx0, zx1, zy0, zy1 = bbox(z); ys, xs = np.nonzero(z)
        for ddx in range(-4, 5):
            for ddy in range(-4, 5):
                X, Y = xs + px0 - zx0 + ddx, ys + py0 - zy0 + ddy
                ok = (X >= 0) & (X < mp.shape[1]) & (Y >= 0) & (Y < mp.shape[0])
                can = np.zeros_like(mp); can[Y[ok], X[ok]] = True
                iou = (can & mp).sum() / (can | mp).sum()
                if iou > best[0]: best = (iou, s)
    return pix / (best[1] * DS), best[0]


def fit_emission(png, fitsf, s0, s1, DS=8, n=41):
    from scipy import ndimage
    from skimage.registration import phase_cross_correlation
    a, d, pix, W0, H0 = _load(png, fitsf, DS)
    ok_p = a[..., 3] > 128
    L = np.log1p(a[..., :3].sum(-1)) * ok_p
    ok_f = np.isfinite(d); d = np.where(ok_f, d, 0)
    d = np.arcsinh(np.clip(d, 0, None) / np.percentile(d[ok_f & (d > 0)], 70))
    d2 = ndimage.zoom(d, 0.5, order=1); ok2 = ndimage.zoom(ok_f.astype(float), 0.5, order=1) > 0.5
    best = (-1,)
    for asp in np.linspace(s0, s1, n):
        z = 2 * pix / (asp * DS)
        Z = ndimage.zoom(d2, z, order=1); Zm = ndimage.zoom(ok2.astype(float), z, order=0) > 0.5
        H = max(L.shape[0], Z.shape[0]) + 40; W = max(L.shape[1], Z.shape[1]) + 40
        A = np.zeros((H, W)); B = np.zeros((H, W)); Am = np.zeros((H, W), bool); Bm = np.zeros((H, W), bool)
        A[:L.shape[0], :L.shape[1]] = L; Am[:L.shape[0], :L.shape[1]] = ok_p
        B[:Z.shape[0], :Z.shape[1]] = Z; Bm[:Z.shape[0], :Z.shape[1]] = Zm
        sh, _, _ = phase_cross_correlation(A, B, reference_mask=Am, moving_mask=Bm)
        Bs = ndimage.shift(B, sh, order=0); m = Am & (ndimage.shift(Bm.astype(float), sh, order=0) > 0.5)
        r = np.corrcoef(A[m], Bs[m])[0, 1] if m.sum() > 1000 else -1
        if r > best[0]: best = (r, asp)
    return best[1], best[0]


def crop_box(a):
    """(x0, y0, x1, y1) of the image area: inside the white figure margin, minus the 1 px antialiased axes edge."""
    wh = (a[..., :3].min(-1) > 245) & (a[..., 3] > 245)
    cols = np.nonzero(~wh.all(0))[0]; rows = np.nonzero(~wh.all(1))[0]
    x0, x1, y0, y1 = cols[0], cols[-1] + 1, rows[0], rows[-1] + 1
    if (x0, y0, x1, y1) != (0, 0, a.shape[1], a.shape[0]):
        x0, y0, x1, y1 = x0 + 1, y0 + 1, x1 - 1, y1 - 1
    return x0, y0, x1, y1


def make_asset(name):
    from PIL import Image
    from scipy import ndimage
    Image.MAX_IMAGE_PIXELS = None
    a = np.asarray(Image.open(PNG.format(name)).convert('RGBA')).copy()
    x0, y0, x1, y1 = crop_box(a)
    a = a[y0:y1, x0:x1]
    c = a[0, 0, :3].astype(int)
    if c.max() > 0:      # uniform grey outside the mosaic: edge-connected pixels of exactly that colour -> black
        same = (np.abs(a[..., :3].astype(int) - c).max(-1) == 0)
        lab, n = ndimage.label(same)
        edge = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]])); edge = edge[edge > 0]
        bg = np.isin(lab, edge); a[bg, :3] = 0
        print(f'  {name}: {bg.mean():.3f} of the pixels were background {tuple(c)} -> black')
    im = Image.fromarray(a[..., :3])
    H = round(im.size[1] * OUTW / im.size[0])
    im.resize((OUTW, H), Image.LANCZOS).save(OUT.format(name), quality=92, optimize=True)
    print(f'  {name}: crop x {x0}:{x1} y {y0}:{y1} ({x1-x0} x {y1-y0} px) -> {OUT.format(name).split("/")[-1]} {OUTW} x {H}')
    return x1 - x0, y1 - y0


def make_alpha(name, width=620):
    """Cropped RGB with the (pure black) outside of the mosaic transparent, for overlaying on a black-canvas figure."""
    from PIL import Image
    from scipy import ndimage
    Image.MAX_IMAGE_PIXELS = None
    a = np.asarray(Image.open(PNG.format(name)).convert('RGBA')).copy()
    x0, y0, x1, y1 = crop_box(a)
    a = a[y0:y1, x0:x1]
    blk = a[..., :3].max(-1) == 0
    lab, n = ndimage.label(blk)
    edge = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]])); edge = edge[edge > 0]
    out = np.isin(lab, edge)
    a[..., 3] = np.where(out, 0, 255)
    im = Image.fromarray(a, 'RGBA')
    im.resize((width, round(im.size[1] * width / im.size[0])), Image.LANCZOS).save(ALPHA_OUT.format(name), optimize=True)
    print(f'  {name}: {out.mean():.3f} of the crop transparent -> {ALPHA_OUT.format(name).split("/")[-1]}')


if __name__ == '__main__':
    from PIL import Image
    Image.MAX_IMAGE_PIXELS = None
    rows = []
    for name, dkpc, asp, how in FIELDS:
        if '--refit' in sys.argv:
            if how == 'footprint':
                asp, q = fit_footprint(PNG.format(name), M0.format(name)); qn = 'IoU'
            else:
                asp, q = fit_emission(PNG.format(name), M0.format(name), 0.030, 0.048); qn = 'r'
            print(f'{name}: refit {asp:.5f} arcsec/px ({qn} {q:.3f})')
        if '--assets' in sys.argv:
            W, H = make_asset(name)
        else:
            W, H = Image.open(PNG.format(name)).size
            a = np.asarray(Image.open(PNG.format(name)).convert('RGBA')); x0, y0, x1, y1 = crop_box(a); W, H = x1 - x0, y1 - y0
        pcpx = asp * dkpc * 1e3 / AU_PER_PC
        rows.append((name, dkpc, asp, W, H, pcpx, W * pcpx))
    ref = max(r[6] for r in rows)          # same-scale build: the widest physical field fills its panel
    for name, dkpc, asp, W, H, pcpx, wpc in rows:
        print(f'{name:9s} {dkpc:4.2f} kpc  {asp:.5f}"/px  cropped {W}x{H} px = {W*asp:.1f}" x {H*asp:.1f}" = {wpc:.3f} x {H*pcpx:.3f} pc;'
              f'  panel img {PANEL:.0f} x {PANEL*H/W:.2f} px;  1 pc = {PANEL/wpc:.2f} px (own scale), scale() {wpc/ref:.5f}'
              f' -> 1 pc = {PANEL/ref:.2f} px (common);  on slide 4: {wpc * FRAME_PX_PER_PC:.2f} x {H*pcpx * FRAME_PX_PER_PC:.2f} px')
    if '--alpha' in sys.argv:
        make_alpha('G012.80')
