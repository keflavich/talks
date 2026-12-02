"""Orientation check for make_protocluster_panels.py (2026-12-02): correlate a HiPS panel with our own data on the same grid,
as rendered (r) and rotated 180 deg (r180).  W51: red channel vs GO 6151 F480M i2d.  Sgr B2: red-minus-blue (H II glow)
vs our ALMA 3 mm continuum (free-free).  A correct orientation gives r >> r180."""
import os, sys
import numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from reproject import reproject_interp
from scipy.ndimage import gaussian_filter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0], 'none-such']                    # import the panel geometry without rendering
src = open(os.path.join(HERE, 'make_protocluster_panels.py')).read()
G = {'__file__': os.path.join(HERE, 'make_protocluster_panels.py'), '__name__': 'pc'}
exec(compile(src[:src.index('for name in names:')], 'make_protocluster_panels.py', 'exec'), G)
ROOT = G['ROOT']; N = G['N_OUT']
def r(a, b):
    m = np.isfinite(a) & np.isfinite(b)
    a, b = a[m] - a[m].mean(), b[m] - b[m].mean()
    return (a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum())
for name, f, ext, kind in [('w51', '/Users/adam/work/w51/jwst/jw06151-o001_t003_nircam_clear-f480m_i2d.fits', 'SCI', 'red'),
                           ('sgrb2', '/Users/adam/work/sgrb2/alma/FITS/SgrB2_selfcal_TCTE7m_continuum_best.fits', 0, 'rmb'),
                           ('sgrb2', '/Users/adam/work/sgrb2/jwst/F405_minus_F410cont.fits', 0, 'rmb'),     # Br alpha, continuum-subtracted (GO 5365)
                           ('sgrb2', '/Users/adam/work/sgrb2/jwst/jw05365-o002_t002_miri_f770w_i2d.fits', 'SCI', 'red')]:
    c, dpc, _ = G['PANELS'][name]
    w, pas = G['grid'](c, dpc, N)
    img = np.asarray(Image.open(os.path.join(ROOT, 'assets', 'hfs_builds', f'protocluster_{name}.jpg')).convert('RGB')).astype(float)[::-1]
    h = fits.open(f)[ext]
    d = np.squeeze(h.data).astype(float)
    d[d == 0] = np.nan
    ref, _ = reproject_interp((d, WCS(h.header).celestial), w, shape_out=(N, N))
    x = img[..., 0] if kind == 'red' else img[..., 0] - img[..., 2]
    ref = np.arcsinh(np.nan_to_num(ref, nan=np.nanmedian(ref)) / np.nanpercentile(ref, 99))
    sm = lambda a: gaussian_filter(a, 3)
    print(f'{name} vs {os.path.basename(f)[:30]}: r = {r(sm(x), sm(ref)):.3f}   r180 = {r(sm(x[::-1, ::-1]), sm(ref)):.3f}   flipEW = {r(sm(x[:, ::-1]), sm(ref)):.3f}   flipNS = {r(sm(x[::-1]), sm(ref)):.3f}')
