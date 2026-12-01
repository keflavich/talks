"""IRS2E deep-dive (hfs_extreme_2026.html, planned slides): the W51 IRS2E (= Tang+ 2022 CA1) SED, 1 um - 2 cm, 2026-11-30.
GO 6151 is public (Adam, 2026-11-30), so the figure goes in the public deck (slide 13, 11.2 until the 2026-11-30 renumbering).
Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Points (flux density S_nu; plotted as nu S_nu):
  NACO J/H/Ks         Figueredo+ 2008 (AJ 136, 221): J > 21, H 16.70, Ks 10.80 (Vega; zero points 1594 / 1024 / 666.7 Jy, 2MASS)
  JWST (GO 6151)      HiPerGator stpsf fits (w51 session, 2026-11-30; /orange/adamginsburg/w51/irs2e_psf_20261130/results/
                      irs2e_psf_results.ecsv): NIRCam SW fit 0-0.6" (F182M / F187N / F210M partly saturated, innermost pixel
                      used 0.02-0.11"); NIRCam LW fit to the PSF wings at 1.5-8", MIRI at 1.5-14" (cores saturated):
                      'psf' points, not checked against an independent standard.  F1000W < 4 Jy; F1280W tentative.
                      (Earlier aperture values here, F140M 6 uJy / F162M 0.30 mJy, agree with the fits to 10% / 25%.)
  Kraemer+ 2001       (ApJ 561, 282) source KJD 3 = IRS2E (HPG identification): 23.6 / 35.0 Jy at 12.5 / 20.6 um, 1.17" aperture
  T-ReCS              Barbosa+ 2016 (ApJ 825, 54): 10.3 / 0.33 / 12.3 / 97.5 Jy at 7.73 / 9.69 / 12.33 / 24.56 um
  SOFIA FORCAST       Lim+ 2019: 806 / 4220 Jy at 20 / 37 um in 3.8-4.6" apertures that include W51 North: upper limits
  ALMA long-baseline  hfs_2026_scripts/irs2e_radio_fluxes.py point-source fits: 1.94 mJy at 93 GHz (0.06" beam),
                      4.79 mJy at 226 GHz (0.03" beam); integrated: Tang+ 2022 7.0 mJy (1.3 mm), Yoo+ 2026 13.1 / 2.89 mJy
                      (1.3 / 3 mm) [check which apertures]
  VLA 2 cm            Ginsburg+ 2016 Ku image, 0.34" beam, CA1-CA3 blended: < 5 mJy
Encoding: color = angular resolution class (validated 3-slot palette, dataviz skill), filled = measurement,
open = integrated over a larger area, down-triangle = upper limit.
Writes assets/hfs_builds/irs2e_sed_light.png and irs2e_sed_dark.png (until 2026-11-30: dropbox_only/hfs_extreme_assets/).
"""
import warnings; warnings.filterwarnings('ignore')
import os
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds', 'irs2e_sed_{}.png')
C_UM = 2.998e14                                                     # um / s

mag = lambda m, zp: zp * 10 ** (-0.4 * m)
# (label, lambda um, S_nu Jy, kind) ; kind: 'det' measurement, 'int' integrated over a larger area, 'ul' upper limit
HIRES = [('NACO J', 1.25, mag(21.0, 1594.), 'ul'), ('NACO H', 1.65, mag(16.70, 1024.), 'det'), ('NACO Ks', 2.16, mag(10.80, 666.7), 'det'),
         ('ALMA 3 mm', 3220., 1.94e-3, 'det'), ('ALMA 1.3 mm', 1325., 4.79e-3, 'det'),
         ('Tang 1.3 mm', 1325., 7.0e-3, 'int'), ('Yoo 1.3 mm', 1325., 13.1e-3, 'int'), ('Yoo 3 mm', 3220., 2.89e-3, 'int')]
JWST = [('F140M', 1.404, 5.55e-6, 'det'), ('F162M', 1.626, 0.398e-3, 'det'), ('F182M', 1.845, 7.3e-3, 'det'),
        ('F187N', 1.874, 8.3e-3, 'det'), ('F210M', 2.093, 55.6e-3, 'det'),
        ('F335M', 3.365, 2.0, 'psf'), ('F360M', 3.623, 6.6, 'psf'), ('F405N', 4.052, 14.0, 'psf'), ('F410M', 4.082, 14.2, 'psf'),
        ('F480M', 4.834, 28.5, 'psf'), ('F560W', 5.6, 38., 'psf'), ('F770W', 7.7, 36.5, 'psf'), ('F1000W', 10.0, 4., 'ul'),
        ('F1280W', 12.8, 34., 'tent')]
MIDRES = [('T-ReCS', 7.73, 10.3, 'det'), ('T-ReCS', 9.69, 0.33, 'det'), ('T-ReCS', 12.33, 12.3, 'det'), ('T-ReCS', 24.56, 97.5, 'det'),
          ('Kraemer', 12.5, 23.6, 'det'), ('Kraemer', 20.6, 35.0, 'det')]
LORES = [('SOFIA', 20.0, 806., 'ul'), ('SOFIA', 37.0, 4220., 'ul'), ('VLA 2 cm', 22400., 5e-3, 'ul')]
GROUPS = [('≤0.2″: NACO, JWST, ALMA', HIRES + JWST), ('0.3–1.2″: T-ReCS, Kraemer+ 01', MIDRES), ('blended: SOFIA, VLA', LORES)]
PAL = {'light': ('#fcfcfb', '#0b0b0b', '#52514e', ['#2a78d6', '#eb6834', '#1baf7a']),
       'dark': ('#1a1a19', '#f0efec', '#c3c2b7', ['#3987e5', '#d95926', '#199e70'])}
MK = {'det': 'o', 'int': 'o', 'ul': 'v', 'psf': 'D', 'tent': 'D'}


def nuf(lam, s):                                                     # erg s^-1 cm^-2
    return C_UM / lam * s * 1e-23


def main():
    for mode, (bg, ink, ink2, cols) in PAL.items():
        fig, ax = plt.subplots(figsize=(8, 5.4), facecolor=bg)
        ax.set_facecolor(bg)
        for (name, pts), c in zip(GROUPS, cols):
            first = True
            for lab, lam, s, k in pts:
                y = nuf(lam, s)
                face = bg if k in ('int', 'tent') else c
                ax.plot(lam, y, MK[k], ms=9 if MK[k] == 'D' else 10, mfc=face, mec=c, mew=2, ls='none', zorder=3)
                if first:
                    ax.plot([], [], 'o', ms=10, mfc=c, mec=c, ls='none', label=name)
                if k == 'ul':
                    ax.annotate('', xy=(lam, y / 3), xytext=(lam, y), arrowprops=dict(arrowstyle='-|>', color=c, lw=1.6), zorder=2)
                first = False
        lab = dict(color=ink2, fontsize=11)
        ax.text(1.97, nuf(1.65, mag(16.7, 1024.)), 'H, F162M', ha='left', va='center', **lab)
        ax.text(1.52, nuf(1.40, 5.55e-6) / 1.6, 'F140M, J', ha='left', va='top', **lab)
        ax.text(2.65, nuf(2.16, mag(10.8, 666.7)), 'Ks, F210M', ha='left', va='center', **lab)
        ax.text(12.5, nuf(9.69, 0.33), '9.7 µm silicate', ha='left', va='center', **lab)
        ax.text(2.0, nuf(4.8, 28.5) * 2.6, 'JWST: fits to\nthe PSF wings', ha='left', va='bottom', **lab)
        ax.text(44, nuf(37., 4220.), 'SOFIA (incl.\nW51 North)', ha='left', va='center', **lab)
        ax.text(2400, nuf(1325., 13.1e-3) * 40, 'ALMA CA1\nfilled: beam fit\nopen: integrated', ha='center', va='bottom', **lab)
        ax.text(22400, nuf(22400., 5e-3) * 2, '2 cm', ha='center', va='bottom', **lab)
        ax.set_xscale('log'); ax.set_yscale('log')
        ax.set_xlim(0.9, 6e4); ax.set_ylim(1e-16, 3e-6)
        ax.set_xlabel('wavelength (µm)', color=ink, fontsize=13); ax.set_ylabel(r'$\nu S_\nu$ (erg s$^{-1}$ cm$^{-2}$)', color=ink, fontsize=13)
        ax.tick_params(colors=ink2, which='both', labelsize=11)
        for sp in ax.spines.values():
            sp.set_color(ink2)
        ax.grid(True, which='major', color=ink2, alpha=0.15, lw=0.6)
        ax.plot([], [], 'v', ms=10, mfc=ink2, mec=ink2, ls='none', label='upper limit')
        ax.plot([], [], 'o', ms=10, mfc=bg, mec=ink2, mew=2, ls='none', label='integrated (larger area)')
        ax.plot([], [], 'D', ms=9, mfc=ink2, mec=ink2, mew=2, ls='none', label='PSF-wing fit (open: tentative)')
        leg = ax.legend(loc='lower left', bbox_to_anchor=(0.16, 0.0), frameon=False, fontsize=10.5)
        for t in leg.get_texts():
            t.set_color(ink)
        fig.tight_layout()
        p = OUT.format(mode); fig.savefig(p, dpi=150, facecolor=bg); plt.close(fig)
        print(f'wrote {os.path.relpath(p, ROOT)} ({os.path.getsize(p) / 1e3:.0f} kB)')
    for name, pts in GROUPS:
        for lab, lam, s, k in pts:
            print(f'  {lab:12s} {lam:9.2f} um  S_nu {s:.3g} Jy  nuSnu {nuf(lam, s):.2e}  {k}')


if __name__ == '__main__':      # (irs2e_luminosity.py imports the points)
    main()
