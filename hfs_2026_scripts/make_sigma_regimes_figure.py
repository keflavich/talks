"""Backup-slide figure for hfs_extreme_2026.html (slide 20; also slide 16): where the reservoir / ridge / hub
columns of W51 and Sgr B2 fall on the surface-density axis of the radiation-pressure simulations.

Numbers (2026-11-27):
  columns: the slide 10 table (reservoir ~1e22, ridge 1e23-1e24, hub ~1e25 cm^-2), mu = 2.8 per H2
  Menon+ 2022 (MNRAS 517, 1313) IR-only clouds: Sigma = 3.2e3..3.2e6, time-averaged f_trap 0.21, 2.5, 18, 60 (their Fig. 19)
  Menon+ 2023 (MNRAS 521, 5160) UV+IR clouds: Sigma = 3.2e2..3.2e5; SFE regulated only for Sigma <~ 1e3
  Grudic+ 2018 (MNRAS 475, 3511): Sigma_crit = 2800 +- 100 Msun/pc2, eps_max = 0.77
  Crocker+ 2018 (MNRAS 481, 4895): analytic Sigma_crit ~ 1.3e5 (Z/Zsun)^-1 Msun/pc2
Writes assets/radpress/sigma_regimes_w51_sgrb2.png (new file; overwrites only itself).
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

mH, Msun, pc = 1.6735e-24, 1.989e33, 3.0857e18
N2S = 2.8 * mH / (Msun / pc**2)          # N(H2) [cm^-2] -> Sigma [Msun/pc2]; 1e23 -> 2243

ink, ink2, grid = '#222222', '#666666', '#cccccc'
blues = ['#9ecae1', '#4292c6', '#08519c']   # one hue, light -> dark = low -> high column
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 15, 'axes.edgecolor': ink2,
                     'xtick.color': ink2, 'ytick.color': ink2, 'axes.labelcolor': ink})

fig, ax = plt.subplots(figsize=(9.6, 4.9), dpi=150)
xmin, xmax = 40, 1e7
ax.set_xscale('log'); ax.set_xlim(xmin, xmax); ax.set_ylim(-0.75, 3.75)

# regimes (Menon+ 2023): radiation pressure limits the SFE only below ~1e3
ax.axvspan(xmin, 1e3, color='#efe9df', zorder=0)
ax.text(np.sqrt(xmin * 1e3), -0.62, 'radiation\npressure limits\nthe SFE', ha='center', va='bottom', fontsize=12, color=ink2)
ax.text(1.4e3, 3.6, 'SFE ≈ 80%, with or without radiation (Menon+ 2022, 2023)', ha='left', va='top', fontsize=13, color=ink2,
        bbox=dict(fc='white', ec='none', pad=1.5), zorder=5)

# critical surface densities
ax.axvline(2800, color=ink2, ls='--', lw=1.5, zorder=1)
ax.text(2800 * 1.12, -0.62, 'Σ$_{crit}$ = 2800\n(Grudić+ 2018)', fontsize=12, color=ink2, va='bottom')
ax.axvline(1.3e5, color=ink2, ls=':', lw=1.5, zorder=1)
ax.text(1.3e5 * 1.12, -0.62, 'Crocker+ 2018\n(analytic, IR)', fontsize=12, color=ink2, va='bottom')

# W51 / Sgr B2 scales (columns from slide 10)
rows = [('reservoir (10–50 pc)', 0.5e22, 2e22, 2.75),
        ('ridge (1–5 pc)', 1e23, 1e24, 1.95),
        ('hub (< 0.1 pc)', 0.5e25, 2e25, 1.15)]
for (lab, n1, n2, y), c in zip(rows, blues):
    s1, s2 = n1 * N2S, n2 * N2S
    ax.barh(y, s2 - s1, left=s1, height=0.42, color=c, edgecolor='white', lw=2, zorder=3)
    ax.text(s1 / 1.15, y, lab, ha='right', va='center', fontsize=14, color=ink)

# simulated clouds
sims = [(3.2e2, None), (3.2e3, 0.2), (3.2e4, 2.5), (3.2e5, 18), (3.2e6, 60)]
for s, ft in sims:
    ax.plot(s, 0.3, 'o', ms=10, color='#444444', mec='white', mew=2, zorder=4)
    if ft is not None:
        ax.text(s, 0.52, 'f$_{trap}$≈%g' % ft, ha='center', va='bottom', fontsize=12, color=ink)
ax.text(3.2e2 / 1.3, 0.3, 'Menon+ clouds', ha='right', va='center', fontsize=14, color=ink)

ax.set_yticks([])
for sp in ('left', 'right', 'top'):
    ax.spines[sp].set_visible(False)
ax.set_xlabel('Σ  [M$_\\odot$ pc$^{-2}$]')
top = ax.secondary_xaxis('top', functions=(lambda s: s / N2S, lambda n: n * N2S))
top.set_xlabel('N(H$_2$)  [cm$^{-2}$]', color=ink)
top.spines['top'].set_color(ink2)
ax.grid(axis='x', color=grid, lw=0.6, zorder=0)
fig.tight_layout()
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets', 'radpress', 'sigma_regimes_w51_sgrb2.png')
fig.savefig(out, dpi=150, facecolor='white')
print('wrote', out, 'N2S =', N2S)
