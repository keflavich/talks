"""JWST panels for the slide-2 build "W51 and Sgr B2 as proto-Westerlund 1 / 2 and proto-Arches / Quintuplet" (2026-12-02).

Adam (2026-12-02): "let's also add on the slide before the extragalactic context one the suggestion that w51, sgrb2 are
proto-wd1,2 / arches quintuplet using jwst images to show that".

Six square panels, all the same physical field (FIELD_PC on a side) at each object's distance, north up, east left:
    W51          GO 6151 NIRCam HiPS (avm_images w51_RGB_*), 5.4 kpc
    Westerlund 2 NIRCam HiPS (avm_images wd2_RGB_*), 4.2 kpc [check]
    Westerlund 1 assets/Wd1_lw_composite_onsky.png (EWOCS NIRCam LW composite), registered to Gaia DR3 by
                 register_wd1_png.py (wd1_onsky_wcs.hdr, 0.21" rms), 4.0 kpc [check]
    Sgr B2       GO 5365 NIRCam press-release HiPS (avm_images SgrB2_NIRCam_pressrelease_hips), 8.2 kpc
    Arches       programs 2045 + 10678 HiPS, F480M / F323N / F212N, 8.2 kpc
    Quintuplet   programs 2045 + 10678 HiPS, F480M / F323N / F212N, 8.2 kpc
Each is shown in its own published color rendering; only the geometry is matched.  No coverage = black.
HiPS tiles are cached in ./tilecache (not tracked).  Output: assets/hfs_builds/protocluster_<name>.jpg, N_OUT px square.

    python make_protocluster_panels.py [names...]
"""
import os, sys, hashlib, io
import numpy as np
from PIL import Image
from astropy.coordinates import SkyCoord
from astropy.wcs import WCS
from astropy.io import fits
from reproject import reproject_interp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..', '..')
sys.path.insert(0, os.path.join(ROOT, 'colloquium_assets'))
import hipsrender

CACHE = os.path.join(HERE, 'tilecache'); os.makedirs(CACHE, exist_ok=True)
_orig_tile = hipsrender._tile


def _tile(base, order, idx):
    """hipsrender._tile with a deterministic cache name (its hash() name changes every run under python -I)"""
    fn = os.path.join(CACHE, f'{hashlib.md5(base.encode()).hexdigest()[:10]}_{order}_{idx}.png')
    if os.path.exists(fn):
        try: return np.asarray(Image.open(fn).convert('RGBA'))
        except Exception: pass
    d = (idx // 10000) * 10000
    try:
        r = hipsrender._sess.get(f'{base.rstrip("/")}/Norder{order}/Dir{d}/Npix{idx}.png', timeout=60,
                                 headers={'User-Agent': 'Mozilla/5.0 (research script)'})
        if r.status_code != 200: return None
        open(fn, 'wb').write(r.content)
        return np.asarray(Image.open(io.BytesIO(r.content)).convert('RGBA'))
    except Exception:
        return None


hipsrender._tile = _tile

AVM = 'https://starformation.astro.ufl.edu/avm_images/'
FIELD_PC, N_OUT, OVERSAMPLE = 5.0, 480, 2
PANELS = {   # name: (centre, distance pc, source)
    'w51':        (SkyCoord('19h23m42.0s +14d30m50s'), 5400., AVM + 'w51_RGB_480-405-187_hips/'),
    'wd2':        (SkyCoord(156.0089, -57.7637, unit='deg'), 4200., AVM + 'wd2_RGB_466-410-405_hips/'),   # the star concentration in this HiPS (0.9 pc S of the SIMBAD-style 10h24m01.2s -57d45m05s)
    'wd1':        (SkyCoord('16h47m04.0s -45d51m05s'), 4000., 'png'),
    'sgrb2':      (SkyCoord(266.8345, -28.3830, unit='deg'), 8200., AVM + 'SgrB2_NIRCam_pressrelease_hips/'),
    'arches':     (SkyCoord(266.46041667, -28.82444444, unit='deg'), 8200., AVM + 'arches_2045_10678_RGB_480-323-212_hips/'),
    'quintuplet': (SkyCoord(266.55778270, -28.83003348, unit='deg'), 8200., AVM + 'quintuplet_2045_10678_RGB_480-323-212_hips/'),
}
if len(sys.argv) > 2 and sys.argv[1] == 'hips':        # e.g. hips w51 w51_RGB_335-210-187_hips : try another rendering
    PANELS[sys.argv[2]] = PANELS[sys.argv[2]][:2] + (AVM + sys.argv[3].rstrip('/') + '/',)
    names = [sys.argv[2]]; tag = '_' + sys.argv[3].replace('_hips', '')
else:
    names = sys.argv[1:] or list(PANELS); tag = ''


def grid(c, dpc, n):
    pix = FIELD_PC / dpc * 180 / np.pi / n
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [c.ra.deg, c.dec.deg]
    w.wcs.cdelt = [-pix, pix]; w.wcs.crpix = [n / 2 + 0.5, n / 2 + 0.5]
    return w, pix * 3600


for name in names:
    c, dpc, src = PANELS[name]
    n = N_OUT * OVERSAMPLE
    w, pas = grid(c, dpc, n)
    if src == 'png':
        Image.MAX_IMAGE_PIXELS = None
        a = np.asarray(Image.open(os.path.join(ROOT, 'assets', 'Wd1_lw_composite_onsky.png')).convert('RGBA')).astype(np.float32)
        wp = WCS(fits.Header.fromtextfile(os.path.join(HERE, 'wd1_onsky_wcs.hdr')))
        a = a[::-1]                                       # rows -> FITS y order
        ch = [reproject_interp((a[..., k], wp), w, shape_out=(n, n), order='bilinear')[0] for k in range(4)]
        img = np.nan_to_num(np.stack(ch, -1))[::-1]       # back to rows top = north
        note = 'Wd1 PNG + Gaia WCS'
    else:
        order = int(np.clip(np.ceil(np.log2(412.3 / pas)), 3, 14))
        img, got, need = hipsrender.render(src, w, (n, n), order, mapping='F', frame='icrs')
        img = img.astype(np.float32); note = f'order {order}, {got}/{need} tiles'
    rgb, alpha = img[..., :3], img[..., 3:4] / 255.
    rgb = rgb * alpha                                      # transparent / uncovered -> black
    cov = (alpha[..., 0] > 0.5).mean()
    out = Image.fromarray(np.clip(rgb, 0, 255).astype(np.uint8)).resize((N_OUT, N_OUT), Image.LANCZOS)
    fn = os.path.join(ROOT, 'assets', 'hfs_builds', f'protocluster_{name}{tag}.jpg')
    out.save(fn, quality=92)
    print(f'{name}: {pas:.3f}"/px at {n} px ({FIELD_PC} pc = {FIELD_PC / dpc * 206265:.1f}"), {note}, {100 * cov:.0f}% covered -> {os.path.relpath(fn, ROOT)}')
