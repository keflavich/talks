"""IRS2E (= Tang+ 2022 CA1) luminosity bounds for slide 13-irs2e-sed (hfs_extreme_2026.html), 2026-12-01.
Adam: "for 13-irs2e-sed, include what the limits are on the luminosity.  10^4 lsun seems really low given how dominant
this source is in the 4 micron range."

Uses the SED points in make_irs2e_sed.py.  The integral is int nu S_nu dln(lambda), with power-law segments between points,
and L = 4 pi d^2 x that, at d = 5.4 kpc (isotropic).

1. Observed, 1.4-24.6 um.  Two point sets bracket the mid-IR calibration disagreement:
   low:  NIRCam (SW fits + LW PSF-wing fits) to 4.8 um, then T-ReCS 7.7-24.6 um and Kraemer+ 2001 20.6 um
   high: NIRCam + MIRI PSF-wing fits (F560W, F770W, F1000W limit taken as a value, F1280W), then T-ReCS 24.6 um
   The silicate point (T-ReCS 9.7 um) is in both.
2. Screen-corrected 1.4-8 um (+ observed 8-24.6 um): A_V = 60-80 (the NIR color, slide 13), with a dense-cloud law
   whose 3-8 um extinction is flat (Chiar & Tielens 2006 local, CT06_MWLoc) and a diffuse-ISM law (Gordon+ 2021,
   G21_MWAvg).  Longward of 8 um the emission comes from cooler dust further out, behind less of the column, so
   screen-correcting it with the full A_V would overcorrect; it is left as observed.
3. Upper bound: Lim+ 2019 (ApJ 873, 51; arXiv:1901.07561, Table 5) fit a single protostar model to SOFIA 20/37 um
   (806 / 4220 Jy in 3.84 / 4.61" apertures) + IRAC lower limits + PACS upper limits: L_obs 5.98e5, L_tot 8.41e5 Lsun.
   Their aperture includes W51 North (~1.8" W), so this bounds everything in the aperture, not IRS2E alone.

usage: python irs2e_luminosity.py
"""
import importlib.util, os, warnings
import numpy as np
import astropy.units as u
warnings.filterwarnings('ignore')
from dust_extinction.averages import CT06_MWLoc, G21_MWAvg

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sed', os.path.join(HERE, 'make_irs2e_sed.py'))
sed = importlib.util.module_from_spec(spec); spec.loader.exec_module(sed)

D_CM = 5.4e3 * 3.0857e18
LSUN = 3.828e33
FOURPID2 = 4 * np.pi * D_CM ** 2
P = {lab + f'@{lam:g}': (lam, s) for lab, lam, s, k in sed.HIRES + sed.JWST + sed.MIDRES}

NIR = ['F140M@1.404', 'F162M@1.626', 'F182M@1.845', 'F210M@2.093', 'F335M@3.365', 'F360M@3.623', 'F410M@4.082', 'F480M@4.834']
SETS = {'low': NIR + ['T-ReCS@7.73', 'T-ReCS@9.69', 'T-ReCS@12.33', 'Kraemer@20.6', 'T-ReCS@24.56'],
        'high': NIR + ['F560W@5.6', 'F770W@7.7', 'T-ReCS@9.69', 'F1000W@10', 'F1280W@12.8', 'T-ReCS@24.56']}


def integral(lam, y):
    """int y dln(lambda) through power-law segments between the points."""
    o = np.argsort(lam); lam, y = lam[o], y[o]
    tot = 0.
    for l1, l2, y1, y2 in zip(lam[:-1], lam[1:], y[:-1], y[1:]):
        p = np.log(y2 / y1) / np.log(l2 / l1)
        tot += (y2 - y1) / p if abs(p) > 1e-6 else y1 * np.log(l2 / l1)
    return tot


def lum(names, av=0., law=None, lam_max_corr=8.0):
    lam = np.array([P[n][0] for n in names]); s = np.array([P[n][1] for n in names])
    y = sed.nuf(lam, s)
    if av:
        corr = lam <= lam_max_corr
        y[corr] *= 10 ** (0.4 * av * law(lam[corr] * u.micron))
    return integral(lam, y) * FOURPID2 / LSUN


def band(names, lo, hi):
    """observed L between lo and hi um (for the 3-8 um share)."""
    lam = np.array([P[n][0] for n in names]); y = sed.nuf(lam, np.array([P[n][1] for n in names]))
    m = (lam >= lo) & (lam <= hi)
    return integral(lam[m], y[m]) * FOURPID2 / LSUN


if __name__ == '__main__':
    print('d = 5.4 kpc, isotropic; Lsun units')
    for k, names in SETS.items():
        print(f'{k:4s}: observed 1.4-24.6 um {lum(names):.2e}   (of which 3.4-8 um {band(names, 3.3, 8.0):.2e})')
    nu4 = sed.nuf(4.082, 14.2) * FOURPID2 / LSUN
    print(f'nu L_nu at 4.1 um (F410M) {nu4:.2e}')
    print('screen-corrected below 8 um, observed above:')
    for lawname, law in (('CT06_MWLoc', CT06_MWLoc()), ('G21_MWAvg', G21_MWAvg())):
        for k, names in SETS.items():
            print(f'  {lawname:10s} {k:4s} ' + '  '.join(f'A_V {av}: {lum(names, av, law):.2e}' for av in (60, 70, 80)))
    print('for reference, screen-correcting all of 1.4-24.6 um (overcorrects the cool dust):')
    for lawname, law in (('CT06_MWLoc', CT06_MWLoc()), ('G21_MWAvg', G21_MWAvg())):
        print(f'  {lawname:10s} ' + '  '.join(f'{k} A_V 70: {lum(n, 70, law, 30):.2e}' for k, n in SETS.items()))
    print('Lim+ 2019 aperture model (incl. W51 North): L_obs 5.98e5, L_tot 8.41e5')
