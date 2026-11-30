"""Do W51-E, W51-IRS2 and Sgr B2 N meet the Kumar et al. (2020, A&A 642, A87; arXiv:2008.00295) HFS criteria?

Kumar+ 2020 ran DisPerSE on 10' x 10' Hi-GAL SPIRE 250 um cut-outs (18.2" beam, 6" pixels) around Hi-GAL clumps
(Elia+ 2017) and called a clump a hub where >= 3 skeletons of length >= 55" (aspect ratio 3 at the beam) each have
>= 18" inside the clump FWHM (every skeleton pixel >= 3 sigma, first half of the DisPerSE skeletons only;
persistence 5 sigma, sigma = std of the cut-out pixels below the midpoint).  Saturated sources (145) were instead
Gaussian-modelled in their cores and needed only a filament of nonzero length within the FWHM; 144 of the 145 came out
as hubs.  The published table (VizieR J/A+A/642/A87, 3559 rows = 3704 HFS - 145) does not include the saturated
sources (its n_skel column is one digit, max 7, while the paper gives 6-12 filaments for them).

What this script shows, per field (no skeleton extraction: DisPerSE could not be built in this session, and a
watershed stand-in did not reproduce its saddle-minimum arcs well enough to count filaments):
  - the Hi-GAL 250 um cut-out that Kumar+ would have used, with the blanked (saturated, NaN) pixels in red;
  - the Hi-GAL clumps (Elia+ 2021, IRSA table higal360clump; the 360-deg successor of Kumar's input list) as circles
    of radius = their 250 um FWHM, labelled with L_bol where a distance is known;
  - the Kumar+ 2020 HFS candidates in or near the field;
  - the 18.2" beam and the 55" minimum filament length, in pc at the source distance.

Data (all public):
  Hi-GAL 250 um (Herschel High Level Images at IRSA, proposal KPOT_smolinar_1, SPG 14.0):
    W51:    https://irsa.ipac.caltech.edu/data/Herschel/HHLI/images/19p/SpireParallel/1923p1536_1342231851_SpireParallel_L25_PMP250_SPG14.0.fits
    Sgr B2: https://irsa.ipac.caltech.edu/data/Herschel/HHLI/images/17m/SpireParallel/1744m2855_1342204102_SpireParallel_L25_PMP250_SPG14.0.fits
  Kumar+ 2020 HFS table: https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/642/A87&-out.max=unlimited&-out.all
    (the CfA VizieR mirror; vizier.cds.unistra.fr was down on 2026-11-28)
  Elia+ 2021 clumps: IRSA TAP, table higal360clump (queried by this script).

Usage: python kumar_hfs_criteria_test.py W51_250.fits SGRB2_250.fits KUMAR_TABLE.tsv OUT.png
"""
import sys
import csv
import io
import urllib.parse
import urllib.request
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.nddata import Cutout2D
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

BEAM, LMIN, PIX = 18.2, 55.0, 6.0     # arcsec
FIELDS = [
    dict(title='W51 (W51-E + W51-IRS2)', file=0, center='19h23m41.9s +14d30m50s', dist=5.4,
         targets={'W51-E': '19h23m43.95s +14d30m34.6s', 'W51-IRS2': '19h23m40.05s +14d31m05.5s'}),
    dict(title='Sgr B2', file=1, center='17h47m20.0s -28d22m40s', dist=8.2,
         targets={'Sgr B2 N': '17h47m19.87s -28d22m18.4s', 'Sgr B2 M': '17h47m20.17s -28d23m04.6s'}),
]


def elia_clumps(sc, radius_deg):
    q = ("SELECT designation,ra,dec,dfwhm250,dist,l_bol,mass,evol_flag FROM higal360clump WHERE "
         f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{sc.ra.deg},{sc.dec.deg},{radius_deg}))=1")
    url = 'https://irsa.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode(dict(query=q, format='csv'))
    with urllib.request.urlopen(url, timeout=120) as r:
        return list(csv.DictReader(io.StringIO(r.read().decode())))


def kumar_table(path):
    rows = [l.split('\t') for l in open(path).read().splitlines()]
    rows = [r for r in rows if len(r) > 11 and r[1].strip()[:2] == 'HF' and r[1].strip()[2:].isdigit()]
    return [dict(hfs=r[1].strip(), ra=float(r[10]), dec=float(r[11]), dist=r[4].strip(), nskel=r[5].strip()) for r in rows]


def main(f_w51, f_sgrb2, f_kumar, out):
    files = [f_w51, f_sgrb2]
    kum = kumar_table(f_kumar)
    fig, axes = plt.subplots(1, 2, figsize=(13, 6.6))
    for ax, F in zip(axes, FIELDS):
        h = fits.open(files[F['file']])
        sc = SkyCoord(F['center'])
        co = Cutout2D(h['image'].data, sc, (10 * u.arcmin, 10 * u.arcmin), wcs=WCS(h['image'].header))
        d, w = co.data.astype(float), co.wcs
        ax.imshow(np.arcsinh(d / np.nanmedian(d)), origin='lower', cmap='gray_r')
        ax.contour(~np.isfinite(d), levels=[0.5], colors='r', linewidths=1.2)
        pc = F['dist'] * 1e3 * np.radians(1 / 3600.)
        print(f"== {F['title']}: {np.sum(~np.isfinite(d))} NaN pixels in the 10' cut-out")
        for n, c in F['targets'].items():
            x, y = w.world_to_pixel(SkyCoord(c))
            ax.plot(x, y, '+', color='c', ms=14, mew=2)
            ax.text(x + 2, y + 2, n, color='c', fontsize=10, weight='bold')
            yy, xx = np.indices(d.shape)
            nan30 = np.sum(~np.isfinite(d) & (np.hypot(xx - x, yy - y) * PIX < 30))
            print(f"   {n}: NaN pixels within 30\": {nan30}")
        cl = elia_clumps(sc, 6 / 60.)
        for c in cl:
            x, y = w.world_to_pixel(SkyCoord(float(c['ra']) * u.deg, float(c['dec']) * u.deg))
            if not (0 <= x < d.shape[1] and 0 <= y < d.shape[0]):
                continue
            r = float(c['dfwhm250']) / PIX
            ax.add_patch(Circle((x, y), r, fill=False, color='orange', lw=1))
            if c['dist']:
                ax.text(x + r, y - r, f"{float(c['l_bol']):.1e}", color='orange', fontsize=7)
            sep = {n: SkyCoord(float(c['ra']) * u.deg, float(c['dec']) * u.deg).separation(SkyCoord(t)).arcsec
                   for n, t in F['targets'].items()}
            near = min(sep, key=sep.get)
            if sep[near] < 120:
                print(f"   clump {c['designation']}: {sep[near]:5.1f}\" from {near}, FWHM {c['dfwhm250']}\", "
                      f"d {c['dist'] or '-'} kpc, L {c['l_bol'] if c['dist'] else '-'}")
        ks = [(SkyCoord(k['ra'] * u.deg, k['dec'] * u.deg).separation(sc).arcmin, k) for k in kum]
        ks = sorted([x for x in ks if x[0] < 15], key=lambda x: x[0])
        for sep, k in ks:
            x, y = w.world_to_pixel(SkyCoord(k['ra'] * u.deg, k['dec'] * u.deg))
            if 0 <= x < d.shape[1] and 0 <= y < d.shape[0]:
                ax.plot(x, y, 's', mfc='none', mec='lime', ms=12, mew=2)
        print(f"   Kumar+ 2020 HFS within 15': " + (', '.join(f"{k['hfs']} at {s:.1f}' (n_skel {k['nskel']})" for s, k in ks) or 'none'))
        # beam and 55" bar
        ax.add_patch(Circle((8, 8), BEAM / 2 / PIX, color='b', alpha=0.6))
        ax.plot([16, 16 + LMIN / PIX], [6, 6], 'b-', lw=3)
        ax.text(16, 8.5, f'55" = {LMIN * pc:.1f} pc (min. filament length)', color='b', fontsize=9)
        ax.text(3, 1.5, f'beam 18.2" = {BEAM * pc:.2f} pc', color='b', fontsize=9)
        ax.set_title(f"{F['title']}: Hi-GAL 250 um, 10' x 10' ({F['dist']} kpc)\n"
                     "red: blanked (saturated); orange: Hi-GAL clumps (r = FWHM); green: Kumar+20 HFS", fontsize=10)
        ax.set_xticks([]); ax.set_yticks([])
    plt.tight_layout()
    plt.savefig(out, dpi=110)


if __name__ == '__main__':
    main(*sys.argv[1:5])
