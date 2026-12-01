"""PPMAP column-density cut-outs for the N(H2) copy of slide 2-iaus412-gallery (hfs_extreme_2026.html), 2026-12-01.
Adam: "Make a copy of 2-iaus412-gallery that uses column density instead of 250um emission.  We have all the PPMAP maps
on /orange/adamginsburg/galactic_plane_surveys/PPMAP_Results/".

Runs on HiPerGator (where the 164 PPMAP tiles are; Marsh+ 2017, MNRAS 471, 2730: PPMAP applied to the Hi-GAL tiles).
- Each tile is lNNN_results/lNNN_cdens.fits: integrated line-of-sight N(H2) in 10^20 cm^-2.  The tiles are GLON/GLAT-TAN,
  1440 x 1440 px of 6", about 2.4 deg square; the PPMAP resolution is 12".  lNNN_temp.fits is the mean line-of-sight
  dust temperature.
- For each panel header in HDRDIR (the FITS headers of the 330 x 330 ICRS hips2fits cut-outs that make_iaus412_gallery.py
  uses, written as text by header.tostring()), every tile within 1.6 deg in longitude is reprojected bilinearly onto
  that grid.
- Pixels <= 0 count as no data.
- Every tile with data is written separately, OUTDIR/<panel>_ppmap_{cdens,temp}_<tile>.fits, so make_iaus412_gallery_ppmap.py
  can choose between them.  Neighbouring tiles overlap by only ~0.15 deg, and they can disagree badly near saturated cores:
  at W51 Main/IRS2, l050 gives 5-8x less N(H2) than l048.
- The overlap statistics (median ratio of secondary / most-central tile) are printed as a seam check.

cdens is N(H2) in cm^-2 (x 1e20 applied).  Also writes coverage.txt (fraction of the panel with data, per tile).

usage: python ppmap_gallery_cutouts.py PPMAP_DIR HDRDIR OUTDIR
"""
import glob, os, sys
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp

ppdir, hdrdir, outdir = sys.argv[1:4]
os.makedirs(outdir, exist_ok=True)

tiles = []
for d in sorted(glob.glob(os.path.join(ppdir, 'l???_results'))):
    t = os.path.basename(d)[:4]
    fn = os.path.join(d, t + '_cdens.fits')
    if not os.path.exists(fn):
        continue
    h = fits.getheader(fn)
    w = WCS(h)
    lc, bc = w.wcs_pix2world([[h['NAXIS1'] / 2 + 0.5, h['NAXIS2'] / 2 + 0.5]], 1)[0]
    tiles.append((t, d, lc % 360, bc))
print(len(tiles), 'tiles')

cov = []
for hf in sorted(glob.glob(os.path.join(hdrdir, '*.hdr'))):
    name = os.path.basename(hf)[:-4]
    hout = fits.Header.fromstring(open(hf).read())
    wout = WCS(hout)
    shape = (hout['NAXIS2'], hout['NAXIS1'])
    c = SkyCoord(hout['CRVAL1'] * u.deg, hout['CRVAL2'] * u.deg, frame='icrs').galactic
    near = [t for t in tiles if abs((t[2] - c.l.deg + 180) % 360 - 180) < 1.6]
    res = []
    for t, d, lc, bc in near:
        ims = {}
        for kind in ('cdens', 'temp'):
            hdu = fits.open(os.path.join(d, f'{t}_{kind}.fits'))[0]
            data = hdu.data.astype(float)
            data[~(data > 0)] = np.nan
            ims[kind], _ = reproject_interp((data, WCS(hdu.header)), wout, shape_out=shape, order='bilinear')
        res.append((np.isfinite(ims['cdens']).sum(), t, ims))
    res.sort(key=lambda r: -r[0])
    for n, t, ims in res:
        for k in ('cdens', 'temp'):
            if n:
                h = wout.to_header(); h['BUNIT'] = 'cm-2' if k == 'cdens' else 'K'
                h['HISTORY'] = f'PPMAP (Marsh+ 2017) {k}, tile {t}, reprojected (bilinear)'
                fits.writeto(os.path.join(outdir, f'{name}_ppmap_{k}_{t}.fits'),
                             (ims[k] * (1e20 if k == 'cdens' else 1)).astype(np.float32), h, overwrite=True)
    if not res or res[0][0] == 0:
        print(f'{name:28s} l={c.l.deg:7.2f} b={c.b.deg:6.2f}  no PPMAP coverage')
        cov.append(f'{name}\t0.000\t-')
        continue
    n0, t0, best = res[0]
    out = {k: v.copy() for k, v in best.items()}
    notes = []
    for n, t, ims in res[1:]:
        if n == 0:
            continue
        both = np.isfinite(out['cdens']) & np.isfinite(ims['cdens'])
        if both.sum() > 100:
            notes.append(f'{t}/{t0} overlap {both.sum()} px, median ratio {np.median(ims["cdens"][both] / out["cdens"][both]):.3f}')
        for k in out:
            m = ~np.isfinite(out[k]) & np.isfinite(ims[k])
            out[k][m] = ims[k][m]
    f = np.isfinite(out['cdens']).mean()
    print(f'{name:28s} l={c.l.deg:7.2f} b={c.b.deg:6.2f}  tiles {[r[1] for r in res if r[0]]}  coverage {f:.3f}  '
          f'N(H2) max {np.nanmax(out["cdens"]) * 1e20:.3g}  ' + '; '.join(notes))
    cov.append(f'{name}\t' + ' '.join(f'{t}:{n / out["cdens"].size:.3f}' for n, t, _ in res if n))
open(os.path.join(outdir, 'coverage.txt'), 'w').write('\n'.join(cov) + '\n')
