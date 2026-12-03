"""Slide 5 (5-inflow-rates-sgrb2n-vs-meeting) of hfs_extreme_2026.html: inflow rates along / into hubs, Sgr B2 N vs. other IAUS 412 measurements.

Usage:  python make_inflow_comparison.py OUT.png

Every value is copied from a public source (checked 2026-11-28):
  Sgr B2 N   Schwörer+ 2019, A&A 628, A6 (arXiv:1906.10979), Table 2 + Sect. 4.4: ALMA 0.4" COM lines, 7 main
             filaments F01, F03-F08 of length 0.10-0.30 pc; Mdot = grad(v) M_fil / tan(45 deg); each range is the
             50-100 K dust-temperature range of M_fil.  Sum = 0.08-0.16 Msun/yr (their quoted total).
  W51-e2     van der Tak+ 2019, A&A 625, A103 (arXiv:1903.11305), Table 4 (added 2026-12-01 at Adam's request):
             14.2e-3 Msun/yr for WISH 'W51N-e1' (pointing 19:23:43.8 +14:30:26, HIFI ~20" beam containing e1, e2, e8),
             from the H2-18O 1_11-0_00 redshift vs C18O 9-8 (V_inf 1.6 km/s), Mdot = 4 pi R^2 m n V_inf at the 120 K
             radius; order of magnitude.  Scale < 0.1 pc (Adam, 2026-12-01).  Not plotted (Adam, 2026-12-01: "just use
             van der Tak"): Shi+ 2010 (ApJ 710, 843), > 1.3e-3 Msun/yr for e2-E from SMA HCN 4-3 absorption, the
             stand-in lower limit; Wyrowski+ 2012 (A&A 542, L15) and 2016 (A&A 585, A149) have no W51 source.
  G318.049   Gupta+ 2026, ApJ 999, 180 (arXiv:2602.01238), Table 3 (IAUS 412 talk T3): ALMA ATOMS/QUARKS H13CO+,
             filaments F1, F3, F4 of 0.07-0.13 pc; same estimator, 45 deg.  'Total' = sum of the three.
  G328.307   IAUS 412 talk T10 (Maity) abstract: SEDIGISM 13CO/C18O hub-filament system, ~7e-3 Msun/yr into the hub.
             Scale (added 2026-12-01, Adam: "put scales on G328 and Serpens South too"): not published.  The abstract's
             only size is the ~0.1 pc ALMA ring in the hub; no paper on ADS or arXiv as of 2026-12-01.  The label gives the
             SEDIGISM beam instead (28-30" = 0.36-0.39 pc at the gallery's 2.65 kpc, ATOMS / Liu+ 2020), a lower limit on
             the scale of the measurement [check: the filament lengths in the talk].
  SDC335     Peretto+ 2013, A&A 555, A112 (abstract): total infall 2.5(+-1.0)e-3 Msun/yr onto the central ~1 pc,
             from the infall velocity (Mopra + ALMA).  Peretto gives the opening review (talk T1).
  W33 Main   IAUS 412 talk T25 (Böhm; L. M. Böhm, K. Immer, A. T. Barnes): 7e-4 Msun/yr, the number quoted in the
             talk (not in the abstract); added 2026-12-01 at Adam's request.  Plotted as a hub total [check: total
             into the hub, or along one filament? and the tracer].  Scale ~1 pc (Adam, 2026-12-01).
  Cep A      Sandhyarani+ 2026, Sci. Adv. 12 (arXiv:2501.10280; IAUS 412 talks T29, T49): JCMT HARP C18O;
             envelope infall M/t_ff = 2.1(+-0.4)e-4 Msun/yr for a 120 Msun structure in the ~0.6 pc clump.
  G305 GMFs  IAUS 412 poster P10 (Shehu) abstract: 13CO, mean ~121 Msun/Myr along the giant filaments, 45 deg.
  Serpens S  IAUS 412 talk T6 (Moharana) abstract: JCMT C18O, median longitudinal rate ~20 Msun/Myr per filament.
             Scale (added 2026-12-01): ~0.3 pc, from the published TRAO-FUNS IV analysis of the same region by the same
             group (Moharana+ 2026, ApJ 997, 117, arXiv:2511.16978, Table A.1): gradients fit along L_fil = 0.11-1.13 pc of
             filament next to each core, median 0.33 pc (W40 + Serpens South), Mdot = grad(v) M(L_fil) / tan(45 deg).  The
             JCMT (14") analysis is assumed to use similar lengths [check].
2026-12-03, Adam: "change the symbol to a square.  Remove all the extraneous/incomprehensible text: "13CO", "JCMT median",
"talk", "central", "SEDIGISM", "ALMA"": totals are squares (were diamonds); row labels keep source, abstract number, scale.
Abstract numbers refer to the IAUS 412 Talk Abstracts / Posters booklets (https://aries.res.in/iaus412-hfs2026/).
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

out = sys.argv[1]

# Sgr B2 N main filaments (Schwörer+ 2019 Table 2): Mdot range [Msun/yr], T_dust = 100 K .. 50 K
SGRB2N = {'F01': (0.019, 0.039), 'F03': (0.006, 0.013), 'F04': (0.004, 0.008), 'F05': (0.005, 0.010),
          'F06': (0.009, 0.019), 'F07': (0.027, 0.057), 'F08': (0.007, 0.015)}
SGRB2N_TOT = (0.08, 0.16)
# G318.049+0.086 (Gupta+ 2026 Table 3): Mdot +- err [Msun/Myr]
G318 = {'F1': (1762, 598), 'F3': (5017, 1735), 'F4': (1297, 445)}
g318 = {k: (v[0] * 1e-6, v[1] * 1e-6) for k, v in G318.items()}
g318_tot = sum(v[0] for v in g318.values())
g318_tot_err = np.sqrt(sum(v[1] ** 2 for v in g318.values()))

# rows, top to bottom: (name, second line, per-filament values [(val, lo, hi)], total (val, lo, hi) or None, highlight)
ROWS = [
    ('Sgr B2 N', 'Schwörer+ 2019 · 0.1–0.3 pc',
     [(np.sqrt(a * b), a, b) for a, b in SGRB2N.values()], (np.sqrt(SGRB2N_TOT[0] * SGRB2N_TOT[1]),) + SGRB2N_TOT, True),
    ('W51-e2', 'van der Tak+ 2019 · <0.1 pc', [], (1.42e-2, 1.42e-2, 1.42e-2), False),
    ('G318.049', 'Gupta (T3) · 0.07–0.13 pc',
     [(v, v - e, v + e) for v, e in g318.values()], (g318_tot, g318_tot - g318_tot_err, g318_tot + g318_tot_err), False),
    ('G328.307', 'Maity (T10) · 0.4 pc beam', [], (7e-3, 7e-3, 7e-3), False),
    ('SDC335', 'Peretto+ 2013 (T1) · ~1 pc', [], (2.5e-3, 1.5e-3, 3.5e-3), False),
    ('W33 Main', 'Böhm (T25) · ~1 pc', [], (7e-4, 7e-4, 7e-4), False),
    ('Cep A', 'Sandhyarani+ 2026 (T29, T49) · 0.6 pc', [], (2.1e-4, 1.7e-4, 2.5e-4), False),
    ('G305 giant filaments', 'Shehu (P10) · ~10 pc', [(1.21e-4, 1.21e-4, 1.21e-4)], None, False),
    ('Serpens South', 'Moharana (T6) · ~0.3 pc', [(2e-5, 2e-5, 2e-5)], None, False),
]

HI, LO = '#c0392b', '#3d4b5c'          # Sgr B2 N vs. everyone else
INK, INK2, GRID = '#222222', '#6b6b6b', '#e4e4e4'

fig = plt.figure(figsize=(6.4, 6.9), dpi=200, facecolor='white')
ax = fig.add_axes([0.475, 0.095, 0.505, 0.895])
n = len(ROWS)
for i, (name, sub, fil, tot, hl) in enumerate(ROWS):
    y = n - 1 - i
    col = HI if hl else LO
    if hl:
        ax.axhspan(y - 0.5, y + 0.5, color='#f8e9e7', zorder=0, lw=0)
    if fil:
        lo = min(f[1] for f in fil); hi = max(f[2] for f in fil)
        if hi > lo:
            ax.plot([lo, hi], [y + 0.12] * 2, color=col, lw=1.6, alpha=0.45, solid_capstyle='round', zorder=2)
        for v, a, b in fil:
            ax.plot([v], [y + 0.12], 'o', ms=8.5, mfc='white', mec=col, mew=2.0, zorder=3)
    if tot:
        v, a, b = tot
        if b > a:
            ax.plot([a, b], [y - 0.14] * 2, color=col, lw=3.0, solid_capstyle='butt', zorder=2)
        ax.plot([v], [y - 0.14], 's', ms=9, mfc=col, mec=col, mew=0, zorder=3)   # square (was a diamond)
    ax.text(-0.04, y + 0.12, name, transform=ax.get_yaxis_transform(), ha='right', va='center',
            fontsize=15, color=HI if hl else INK, fontweight='bold' if hl else 'normal')
    ax.text(-0.04, y - 0.24, sub, transform=ax.get_yaxis_transform(), ha='right', va='center', fontsize=10, color=INK2)

ax.set_xscale('log'); ax.set_xlim(1e-5, 0.4); ax.set_ylim(-0.6, n - 0.4)
ax.set_yticks([])
ax.set_xticks([1e-5, 1e-4, 1e-3, 1e-2, 1e-1])
ax.set_xticklabels(['10$^{-5}$', '10$^{-4}$', '10$^{-3}$', '0.01', '0.1'])
ax.tick_params(axis='x', labelsize=14, colors=INK2, labelcolor=INK)
ax.grid(axis='x', color=GRID, lw=0.8, zorder=0); ax.set_axisbelow(True)
for s in ('left', 'right', 'top'):
    ax.spines[s].set_visible(False)
ax.spines['bottom'].set_color('0.6')
ax.set_xlabel(r'inflow rate  [M$_\odot$ yr$^{-1}$]', fontsize=15, color=INK)
leg = [Line2D([], [], ls='none', marker='o', ms=7.5, mfc='white', mec=LO, mew=1.8, label='along one filament'),
       Line2D([], [], ls='none', marker='s', ms=7.5, mfc=LO, mec=LO, mew=0, label='total into hub / clump')]
ax.legend(handles=leg, loc='lower right', bbox_to_anchor=(1.0, 0.01), fontsize=11.5, frameon=True, framealpha=0.95,
          edgecolor='none', handletextpad=0.3, borderpad=0.4, labelcolor=INK)
fig.savefig(out, dpi=200, facecolor='white')

# numbers quoted on the slide
mid = np.median([np.sqrt(a * b) for a, b in SGRB2N.values()])
print('saved', out)
print(f'Sgr B2 N per filament: median {mid:.4f}, range {min(a for a, b in SGRB2N.values())}-{max(b for a, b in SGRB2N.values())}')
print(f'G318 per filament: median {np.median([v[0] for v in g318.values()]):.4f}; total {g318_tot:.4f} +- {g318_tot_err:.4f}')
print(f'per-filament median ratio Sgr B2 N / G318: {mid / np.median([v[0] for v in g318.values()]):.1f}')
for lab, v in [('W51-e2', 1.42e-2), ('G318 total', g318_tot), ('G328', 7e-3), ('SDC335', 2.5e-3), ('W33 Main', 7e-4), ('Cep A', 2.1e-4)]:
    print(f'total ratio vs {lab}: {SGRB2N_TOT[0] / v:.0f}-{SGRB2N_TOT[1] / v:.0f}')
