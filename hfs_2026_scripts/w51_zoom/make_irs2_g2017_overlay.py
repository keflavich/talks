"""Slide 9 (9-w51irs2-end-state) of hfs_extreme_2026.html, last build (2026-12-03): the Ginsburg+ 2017 W51-IRS2 RGB, registered on the slide's frame.

Adam (2026-12-03): "add http://localhost:8000/Dropbox/talks/talks/colloquium_HMSF.html#/72 as a last build after 9-w51irs2-end-state/4 - i.e.,
bring in the image overlaid (matched) on the image and pull in all the text so I can make the quantitative argument clear."

That slide shows assets/rgb_irs2_aplpy_withlabels.png, made by /Users/adam/work/w51/alma/plot_code/irs2_overlay.py: NACO K band (white),
VLA Ku 2 cm (blue, Ginsburg+ 2016) and ALMA 1.3 mm (orange, Ginsburg+ 2017) on the NACO pixel grid, saved as rgb_irs2_brightness.png with
its WCS embedded (AVM), then drawn with aplpy plus labels.  Here the unlabeled rgb_irs2_brightness.png is reprojected from its own AVM WCS
onto slide 9's frame (the same frame as make_irs2_end.py: north-up TAN, 1.2 pc at 5.4 kpc, NPIX^2 shown at 768 CSS px); transparent outside
the NACO field, with a faint outline on its edge.

Output: assets/hfs_builds/w51irs2_end_g2017rgb.png
"""
import os
import numpy as np
from PIL import Image
import pyavm
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
from scipy import ndimage

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds', 'w51irs2_end_g2017rgb.png')
SRC = '/Users/adam/work/w51/alma/figures/rgb_irs2_brightness.png'

# slide 9's frame, copied from make_irs2_end.py (which runs on import)
NPIX, CSS = 1536, 768.
D_PC = 5400.
AS_PER_PC = 206264.806 / D_PC
FOV_PC = 1.2
CEN = SkyCoord('19h23m39.95s +14d31m06.5s').spherical_offsets_by(-6 * u.arcsec, 0 * u.arcsec)


def tgt(c, fov):
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [c.ra.deg, c.dec.deg]
    w.wcs.crpix = [(NPIX + 1) / 2] * 2; s = fov / NPIX / 3600; w.wcs.cdelt = [-s, s]; return w


if __name__ == '__main__':
    wt = tgt(CEN, FOV_PC * AS_PER_PC)
    ws = pyavm.AVM.from_image(SRC).to_wcs()
    im = np.asarray(Image.open(SRC).convert('RGB')).astype(float)[::-1]      # PNG rows top-down -> WCS bottom-up
    ws = WCS(ws.to_header()); ws.pixel_shape = im.shape[1::-1]
    chans = []
    for k in range(3):
        a, fp = reproject_interp((im[..., k], ws), wt, shape_out=(NPIX, NPIX), order='bilinear')
        chans.append(np.nan_to_num(a))
    inside = fp > 0.99
    rgb = np.clip(np.stack(chans, -1), 0, 255)
    edge = inside & ~ndimage.binary_erosion(inside, iterations=3)
    rgb[edge] = 0.45 * rgb[edge] + 0.55 * 255
    alpha = np.where(inside, 255, 0)
    out = np.dstack([rgb, alpha]).round().astype(np.uint8)[::-1]            # back to top-down
    Image.fromarray(out, 'RGBA').save(OUT, optimize=True)
    ys, xs = np.nonzero(out[..., 3])
    k = CSS / NPIX
    print(OUT, os.path.getsize(OUT) // 1024, 'kB')
    print(f'NACO field on the frame: CSS x {xs.min() * k:.1f}-{(xs.max() + 1) * k:.1f}, y {ys.min() * k:.1f}-{(ys.max() + 1) * k:.1f}')
