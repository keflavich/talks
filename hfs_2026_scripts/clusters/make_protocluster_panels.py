"""JWST panels for the slide-2 build "W51 and Sgr B2 as proto-Westerlund 1 / 2 and proto-Arches / Quintuplet" (2026-12-02).

Adam (2026-12-02): "let's also add on the slide before the extragalactic context one the suggestion that w51, sgrb2 are
proto-wd1,2 / arches quintuplet using jwst images to show that".
Adam (2026-12-02, second pass): "superpose the W51 NIRCAM and the Sgr B2 NIRCAM on the higal images (they'll be tiny).  Then
make Wd1/2 and Arches/quintuplet bigger ... Probably we can zoom in to 2 pc boxes for each, which helps with wd2 looking weird
and cut off.  For wd2, we can probably put the JWST on an HST background or a Spitzer background to make it contiguous".

Cluster panels: square, all the same physical field (--pc, default 2 pc on a side) at each object's distance, north up, east left:
    Westerlund 2 NIRCam F162M / F150W / F115W HiPS (avm_images wd2_RGB_162-150-115; its black sky matches HST's best), 4.2 kpc
                 [check], over the HST outreach image (CDS/P/HST/EPO, the 2015 anniversary mosaic) where NIRCam has no coverage
                 (the cluster core sits on the NIRCam edge); the JWST edge is feathered
    Westerlund 1 assets/Wd1_lw_composite_onsky.png (EWOCS NIRCam LW composite), registered to Gaia DR3 by
                 register_wd1_png.py (wd1_onsky_wcs.hdr, 0.21" rms), 4.0 kpc [check]
    Arches       programs 2045 + 10678 HiPS, F480M / F323N / F212N, 8.2 kpc
    Quintuplet   programs 2045 + 10678 HiPS, F480M / F323N / F212N, 8.2 kpc
    (W51 GO 6151 and Sgr B2 GO 5365 are still available as cluster panels, 5.4 and 8.2 kpc)
Each is shown in its own published color rendering; only the geometry is matched.  No coverage = black.
Output: assets/hfs_builds/protocluster_<name>[_<pc>pc].jpg, N_OUT px square (no suffix = the first, 5 pc version).

Gallery overlays (mode 'gallery'): the W51 and Sgr B2 NIRCam HiPS on the exact 10 x 10 pc grid of their slide-2 gallery panels
(make_iaus412_gallery.py: hips2fits TAN, ICRS, 330 px, CRPIX 165, CDELT = fov / 330), upsampled x3, transparent where JWST has
no data and under the gallery's own name / distance label boxes -> assets/hfs_builds/iaus412_gallery_jwst_<name>.png.

HiPS tile layout: mapping 'F' (dy, dx) holds for both the avm_images HiPS (Galactic frame) and CDS's HST outreach HiPS
(equatorial frame); checked against Gaia DR3 star positions at Wd2 (mean local excess 119 vs <= 8.5 for the other seven).
Tiles are cached in ./tilecache (not tracked).

    python make_protocluster_panels.py [--pc 3.3] [names...]      # slide 2 uses --pc 3.3 (2026-12-02, Adam: "zoom out all the clusters to ~3-4 pc FOV";
                                                                  # 3.3 pc is the largest box with no black in the Arches field, whose NIRCam
                                                                  # coverage ends 1.68 pc S of the cluster)
    python make_protocluster_panels.py hips NAME HIPSNAME     # try another avm_images rendering for one panel
    python make_protocluster_panels.py gallery
"""
import os, sys, hashlib, io
import numpy as np
import requests
from PIL import Image
from concurrent.futures import ThreadPoolExecutor
from scipy import ndimage as ndi
import astropy_healpix as ah
import astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from astropy.io import fits
from reproject import reproject_interp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..', '..')
CACHE = os.path.join(HERE, 'tilecache'); os.makedirs(CACHE, exist_ok=True)
_sess = requests.Session()


def _tile(base, order, idx):
    """one HiPS tile as RGBA, cached under a deterministic name"""
    fn = os.path.join(CACHE, f'{hashlib.md5(base.encode()).hexdigest()[:10]}_{order}_{idx}.png')
    if os.path.exists(fn):
        try: return np.asarray(Image.open(fn).convert('RGBA'))
        except Exception: pass
    d = (idx // 10000) * 10000
    try:
        r = _sess.get(f'{base.rstrip("/")}/Norder{order}/Dir{d}/Npix{idx}.png', timeout=60,
                      headers={'User-Agent': 'Mozilla/5.0 (research script)'})
        if r.status_code != 200: return None
        open(fn, 'wb').write(r.content)
        return np.asarray(Image.open(io.BytesIO(r.content)).convert('RGBA'))
    except Exception:
        return None


def render_hips(base, w, n, order, hips_frame='galactic', tile_w=512, maxorder=None):
    """RGBA (rows top = north) of a PNG HiPS on the ICRS TAN grid w (n x n); nearest tile pixel.
    Pixels whose tile is missing (404 / failed) are filled from the next order up (if <= maxorder), then from lower orders."""
    jj, ii = np.mgrid[0:n, 0:n]
    ra, de = w.all_pix2world(ii + 1.0, n - jj, 1)          # image row -> FITS y
    if hips_frame == 'galactic':
        g = SkyCoord(ra, de, unit='deg').galactic; lon, lat = g.l.ravel(), g.b.ravel()
    else:
        lon, lat = ra.ravel() * u.deg, de.ravel() * u.deg
    out = np.zeros((n * n, 4), np.uint8); filled = np.zeros(n * n, bool)
    tries = [order] + ([order + 1] if maxorder and order < maxorder else []) + [order - 1, order - 2]
    got = need = 0; fb = []
    with ThreadPoolExecutor(12) as ex:
        for o in tries:
            P = np.flatnonzero(~filled)
            if not len(P): break
            idx, dx, dy = ah.HEALPix(nside=2 ** o, order='nested').lonlat_to_healpix(lon[P], lat[P], return_offsets=True)
            col = np.clip((dy * tile_w).astype(int), 0, tile_w - 1); row = np.clip((dx * tile_w).astype(int), 0, tile_w - 1)   # mapping 'F'
            U = np.unique(idx); k = 0
            for t, a in zip(U, ex.map(lambda t: _tile(base, o, int(t)), U)):
                if a is not None:
                    m = idx == t; out[P[m]] = a[row[m], col[m]]; filled[P[m]] = True; k += 1
            if o == order: got, need = k, len(U)
            elif k: fb.append(f'{k} tiles from order {o}')
    if fb: print(f'    {base.rstrip("/").split("/")[-1]}: {need - got} missing order-{order} tiles, filled with ' + ', '.join(fb))
    return out.reshape(n, n, 4), got, need


AVM = 'https://starformation.astro.ufl.edu/avm_images/'
HST_EPO = ('https://alasky.cds.unistra.fr/HST-outreach/CDS_P_HST_EPO', 'equatorial', 12)   # the HiPS says 14; the Wd2 image stops at 12 (0.10"/px)
def avm(name, maxorder=14): return (AVM + name.rstrip('/') + '/', 'galactic', maxorder)


N_OUT, OVERSAMPLE = 700, 2
PANELS = {   # name: (centre, distance pc, [layers, top first]); a layer is (base, hips frame, max order) or 'png'
    'w51':        (SkyCoord('19h23m42.0s +14d30m50s'), 5400., [avm('w51_RGB_480-405-187_hips')]),
    # (2026-12-02) Wd2 centre = Gaia DR3 (G < 19) density peak, 10" smoothing, which is also the core of the HST image;
    # the first centre (156.0089, -57.7637) came from the JWST HiPS, whose coverage ends just NE of the cluster, and sat 19" S
    'wd2':        (SkyCoord(156.00708, -57.75864, unit='deg'), 4200., [avm('wd2_RGB_162-150-115_hips', 13), HST_EPO]),
    'wd1':        (SkyCoord('16h47m04.0s -45d51m05s'), 4000., ['png']),
    'sgrb2':      (SkyCoord(266.8345, -28.3830, unit='deg'), 8200., [avm('SgrB2_NIRCam_pressrelease_hips')]),
    # (2026-12-02) Arches centre = peak of the point-source light (0.12 pc smoothing) and of the star counts, 9" N of SIMBAD
    # (266.46042, -28.82444); only the very brightest stars centre on the SIMBAD position
    'arches':     (SkyCoord(266.46070, -28.82200, unit='deg'), 8200., [avm('arches_2045_10678_RGB_480-323-212_hips')]),
    # (2026-12-02) Quintuplet centre = area-weighted mean of its five saturated (brightest) members in this image, 17h46m14.9s
    # -28d49m40s, 13" E and 8" N of the SIMBAD position (266.55778, -28.83003), which left the cluster off-centre (Adam).
    'quintuplet': (SkyCoord(266.56190, -28.82775, unit='deg'), 8200., [avm('quintuplet_2045_10678_RGB_480-323-212_hips')]),
}
GALLERY = {   # make_iaus412_gallery.py TALKS: centre, distance (kpc), the NIRCam HiPS laid over the panel, the panel's left edge
    'w51':   ('19h23m42s +14d30m50s', 5.4, avm('w51_RGB_480-405-187_hips'), 10 + 2 * 338),      # in the 2472 px wide gallery PNG
    'sgrb2': ('17h47m20.4s -28d23m07s', 8.2, avm('SgrB2_NIRCam_pressrelease_hips'), 10 + 4 * 338),   # (deck CSS: 426.25, 846.29 px x 1.609375)
}
GALLERY_PNG = os.path.join(ROOT, 'assets', 'hfs_builds', 'iaus412_gallery_4_w49res_wide21i_dk.png')   # what slide 2 shows under them


def gallery_beam_patch(x0, NP, K):
    """(2026-12-02) Adam: "with the clusters overlaid, change the 1-pc circle to a 1-pc bar (so the visual match is clearer)".
    The w49res panels draw the common 0.974 pc beam as a circle (make_iaus412_gallery.py: radius rb = 0.487 pc, centre
    (NP-14-rb, 14+rb), lw 1.6).  Returns RGB + alpha on the K-upsampled panel that cover it with the panel itself, inpainted across
    the circle by diffusion (the 1 pc-smoothed Herschel map is smooth there); the 1 pc bar is drawn by the deck (.hz-pjb)."""
    g = np.asarray(Image.open(GALLERY_PNG).convert('RGB')).astype(np.float32)[0:NP, x0:x0 + NP]
    rb = 18.1 / 206264.8 * 11.1e3 / 2 / (10.0 / NP)
    cx, cy = NP - 14 - rb, NP - 1 - (14 + rb)             # column, row from the top
    yy, xx = np.mgrid[0:NP, 0:NP]; r = np.hypot(xx - cx, yy - cy)
    hole = np.abs(r - rb) < 3.5                            # the drawn ring (+-1.1 px line) with margin
    f = g.copy(); f[hole] = ndi.uniform_filter(g, (9, 9, 1))[hole]
    for _ in range(400):                                   # diffuse the ring away from its surroundings
        f[hole] = ndi.uniform_filter(f, (3, 3, 1))[hole]
    up = np.stack([ndi.zoom(f[..., k], K, order=1) for k in range(3)], -1)
    Y, X = np.mgrid[0:NP * K, 0:NP * K]; R = np.hypot((X + 0.5) / K - 0.5 - cx, (Y + 0.5) / K - 0.5 - cy)
    a = np.clip((rb + 6 - R) / 2.0, 0, 1)                  # opaque out to rb + 4, fading to 0 at rb + 6 (the original panel there)
    return up, a


def gallery_label_mask(name, dkpc, NP, K, pad=2):
    """True under make_iaus412_gallery.py's 'regions' label boxes (name 20 pt bold at (9, NP-9), distance 18 pt at (9, NP-50),
    black 0.55 boxes, pad 2.5) on the K-upsampled panel, rows top = north; same fonts / dpi as that script"""
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(NP / 100, NP / 100), dpi=100); ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(-0.5, NP - 0.5); ax.set_ylim(-0.5, NP - 0.5)
    box = dict(fc='black', ec='none', alpha=0.55, pad=2.5)
    dtxt = f'{dkpc * 1e3:.0f} pc' if dkpc < 1 else f'{dkpc:g} kpc'
    ts = [ax.text(9, NP - 9, {'w51': 'W51', 'sgrb2': 'Sgr B2'}[name], color='white', fontsize=20, fontweight='bold', ha='left', va='top', bbox=box),
          ax.text(9, NP - 50, dtxt, color='white', fontsize=18, ha='left', va='top', bbox=box)]
    fig.canvas.draw()
    m = np.zeros((NP * K, NP * K), bool)
    for t in ts:
        e = t.get_bbox_patch().get_window_extent()     # display px = panel px (axes fills the 330 px figure), origin lower left
        x0, x1 = int(np.floor((e.x0 - pad) * K)), int(np.ceil((e.x1 + pad) * K))
        r0, r1 = int(np.floor((NP - e.y1 - pad) * K)), int(np.ceil((NP - e.y0 + pad) * K))
        m[max(r0, 0):r1, max(x0, 0):x1] = True
    plt.close(fig)
    return m


def tan(c, pix_deg, n, crpix=None):
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [c.ra.deg, c.dec.deg]
    w.wcs.cdelt = [-pix_deg, pix_deg]; w.wcs.crpix = [n / 2 + 0.5] * 2 if crpix is None else [crpix] * 2
    return w


def order_for(pix_deg, maxorder):
    return int(np.clip(np.ceil(np.log2(412.3 / (pix_deg * 3600))), 3, maxorder))


def layer(src, w, n):
    """RGBA float (0-255) of one source on grid w"""
    if src == 'png':
        Image.MAX_IMAGE_PIXELS = None
        a = np.asarray(Image.open(os.path.join(ROOT, 'assets', 'Wd1_lw_composite_onsky.png')).convert('RGBA')).astype(np.float32)
        wp = WCS(fits.Header.fromtextfile(os.path.join(HERE, 'wd1_onsky_wcs.hdr')))
        a = a[::-1]                                       # rows -> FITS y order
        ch = [reproject_interp((a[..., k], wp), w, shape_out=(n, n), order='bilinear')[0] for k in range(4)]
        return np.nan_to_num(np.stack(ch, -1))[::-1], 'Wd1 PNG + Gaia WCS'
    base, hf, maxo = src
    o = order_for(abs(w.wcs.cdelt[0]), maxo)
    img, got, need = render_hips(base, w, n, o, hf, maxorder=maxo)
    while got == 0 and o > 3:                             # this part of the HiPS stops at a lower order
        o -= 1; img, got, need = render_hips(base, w, n, o, hf, maxorder=maxo)
    return img.astype(np.float32), f'{base.rstrip("/").split("/")[-1]} order {o}, {got}/{need} tiles'


def composite(layers, n, feather):
    """top-first RGBA layers -> RGB (black where nothing); each upper layer's coverage edge is feathered over `feather` px"""
    rgb = np.zeros((n, n, 3), np.float32); notes = []
    for img, note in reversed(layers):
        a = (img[..., 3] > 127)
        if feather and len(layers) > 1:
            a = np.clip(ndi.distance_transform_edt(a) / feather, 0, 1)
        else:
            a = img[..., 3] / 255.
        rgb = img[..., :3] * a[..., None] + rgb * (1 - a[..., None]); notes.append(f'{note} ({100 * (img[..., 3] > 127).mean():.0f}%)')
    return rgb, ' under '.join(reversed(notes))


def main(argv):
    pc = 5.0 if '--pc' not in argv else float(argv[argv.index('--pc') + 1])
    if '--pc' in argv: i = argv.index('--pc'); argv = argv[:i] + argv[i + 2:]
    sfx = '' if pc == 5.0 else f'_{pc:g}pc'
    if argv[:1] == ['gallery']:
        NP, K = 330, 3                                   # gallery panel grid, upsampled x K
        for name, (pos, dkpc, src, x0) in GALLERY.items():
            c = SkyCoord(pos, frame='icrs'); fov = np.degrees(10.0 / (dkpc * 1e3))
            n = NP * K; w = tan(c, fov / NP / K, n, crpix=(NP / 2 - 0.5) * K + 0.5)   # pixel 165 of 330 <-> its K x K block centre
            img, note = layer(src, w, n)
            a = (img[..., 3] > 127)
            a = ndi.binary_opening(a, iterations=2)       # drop single-pixel tile-edge slivers
            a &= ~gallery_label_mask(name, dkpc, NP, K)    # keep the gallery's own labels readable
            out = np.concatenate([img[..., :3], (a * 255.)[..., None]], -1)
            pr, pa = gallery_beam_patch(x0, NP, K)       # hide the beam circle where JWST does not cover it
            pa = pa * (1 - a)
            out[..., :3] = np.where(pa[..., None] > 0, pr, out[..., :3]); out[..., 3] = np.maximum(out[..., 3], pa * 255)
            fn = os.path.join(ROOT, 'assets', 'hfs_builds', f'iaus412_gallery_jwst_{name}.png')
            Image.fromarray(np.clip(out, 0, 255).astype(np.uint8), 'RGBA').save(fn, optimize=True)
            ys, xs = np.nonzero(a)
            print(f'{name}: {note}; covers {100 * a.mean():.0f}% of the 10 pc panel, '
                  f'x {xs.min() / K:.0f}-{xs.max() / K:.0f}, y {ys.min() / K:.0f}-{ys.max() / K:.0f} of 330 -> {os.path.relpath(fn, ROOT)}')
        return
    if argv[:1] == ['hips']:                              # e.g. hips wd2 wd2_RGB_212-200-187_hips : try another top layer
        name, alt = argv[1], argv[2]
        c, d, L = PANELS[name]; PANELS[name] = (c, d, [avm(alt, 13 if name == 'wd2' else 14)] + L[1:])
        names = [name]; sfx += '_' + alt.replace('_hips', '')
    else:
        names = argv or list(PANELS)
    for name in names:
        c, dpc, srcs = PANELS[name]
        n = N_OUT * OVERSAMPLE
        pix = pc / dpc * 180 / np.pi / n
        w = tan(c, pix, n)
        rgb, note = composite([layer(s, w, n) for s in srcs], n, feather=0.06 * n)
        out = Image.fromarray(np.clip(rgb, 0, 255).astype(np.uint8)).resize((N_OUT, N_OUT), Image.LANCZOS)
        fn = os.path.join(ROOT, 'assets', 'hfs_builds', f'protocluster_{name}{sfx}.jpg')
        out.save(fn, quality=92)
        print(f'{name}: {pix * 3600:.3f}"/px at {n} px ({pc:g} pc = {pc / dpc * 206265:.1f}"), {note} -> {os.path.relpath(fn, ROOT)}')


if __name__ == '__main__':
    main(sys.argv[1:])
