"""Backup-slide figure for hfs_extreme_2026.html (slide 0.9.5): the reservoir / ridge / hub columns of
W51 and Sgr B2 on the same Sigma axis as 0.9.4, but against the filaments, hubs and ridges an
IAUS 412 (hub-filament systems) audience knows, instead of the radiation-pressure thresholds.

Numbers (2026-11-27; quotes checked in ADS abstracts or the arXiv sources):
  W51 / Sgr B2 columns: the 0.4 slide table (reservoir ~1e22, ridge 1e23-1e24, hub ~1e25 cm^-2); mu = 2.8 per H2
  Gould Belt filaments, Arzoumanian+ 2019 (A&A 621, A42; arXiv:1810.00721 Sect. 4): central N0 "from a few 1e20 cm^-2
      for the faintest filaments up to a few 1e22 cm^-2 for the densest"; inner width 0.1 pc
  Prestellar cores, Konyves+ 2015 (A&A 584, A91): ~90% lie above A_V ~ 7; 75% in filaments with M_line >~ 16 Msun/pc.
      Arzoumanian+ 2019 use N > 7e21 cm^-2 as "dense gas"
  Nearby HFS hubs, Myers 2009 (ApJ 700, 1609): hubs of column density exceeding 1e22 cm^-2
  Hi-GAL HFS, Kumar+ 2020 (A&A 642, A87): hub columns enhanced ~2x (prestellar) to ~10x (protostellar) over the filaments
  Mon R2, Trevino-Morales+ 2019 (A&A 629, A81): main filaments 30-100 Msun/pc (secondary 12-60); ~1700 Msun inside
      R_hub = 1 pc (13CO/C18O).  DERIVED here: filaments at an assumed W = 0.1 pc -> Sigma = M_line / W; hub mean = M / (pi R^2)
  IRDCs: Peretto & Fuller 2009 (A&A 505, 405) extract structures above N ~ 1e22; Kainulainen & Tan 2013 (A&A 549, A53)
      map IRDCs over A_V ~ 1-100 (upper end ~1e23)
  DR21 ridge, Hennemann+ 2012 (A&A 543, L3): N > 1e23 over 2.3 pc^2, 15 000 Msun -> mean 6500 Msun/pc^2 = 2.9e23 (derived)
  NGC 6334 filament, Andre+ 2016 (A&A 592, A54): M_line ~500-2000 Msun/pc over ~10 pc, W ~ 0.15 pc
      -> Sigma = M_line / W = 3300-13000 (derived)
  Massive hubs and ridges "N_H ~ 1e23": summary statement in Trevino-Morales+ 2019 Sect. 1
Caveat (also on the slide): each column is at its own resolution (Herschel 0.03-0.3 pc; the W51/Sgr B2 hub is <0.1 pc).
Writes assets/radpress/sigma_hfs_references_w51_sgrb2.png (new file; overwrites only itself).
"""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

mH, Msun, pc = 1.6735e-24, 1.989e33, 3.0857e18
N2S = 2.8 * mH / (Msun / pc**2)          # N(H2) [cm^-2] -> Sigma [Msun/pc2]; 1e23 -> 2243

ink, ink2, grid = '#222222', '#666666', '#cccccc'
blues = ['#9ecae1', '#4292c6', '#08519c']   # same as 0.9.4: one hue, light -> dark = low -> high column
ref = '#a3a3a3'                             # reference structures: neutral gray, labeled directly
plt.rcParams.update({'font.family': 'sans-serif', 'font.size': 15, 'axes.edgecolor': ink2,
                     'xtick.color': ink2, 'ytick.color': ink2, 'axes.labelcolor': ink})

fig, ax = plt.subplots(figsize=(9.6, 5.8), dpi=150)
xmin, xmax = 2, 6e5
ax.set_xscale('log'); ax.set_xlim(xmin, xmax); ax.set_ylim(-0.35, 9.85)

# reference column densities (vertical lines)
s_av7 = 7e21 * N2S
ax.axvline(s_av7, color=ink2, ls='--', lw=1.5, zorder=1)
ax.text(s_av7 / 1.1, -0.25, 'prestellar cores form\nabove A$_V$ ≈ 7 (Könyves+ 2015)', fontsize=11.5, color=ink2, va='bottom', ha='right')
s_23 = 1e23 * N2S
ax.axvline(s_23, color=ink2, ls=':', lw=1.5, zorder=1)
ax.text(s_23 * 1.1, -0.25, 'massive hubs & ridges\n~10$^{23}$ (Treviño-Morales+ 2019)', fontsize=11.5, color=ink2, va='bottom')


def bar(y, s1, s2, color, h=0.42):
    ax.barh(y, s2 - s1, left=s1, height=h, color=color, edgecolor='white', lw=2, zorder=3)


# W51 / Sgr B2 scales (columns from the 0.4 slide), as in 0.9.4
ax.text(xmin * 1.15, 9.5, 'W51 / Sgr B2', fontsize=13, color=blues[2], fontweight='bold', va='center')
rows = [('reservoir (10–50 pc)', 0.5e22, 2e22, 8.85),
        ('ridge (1–5 pc)', 1e23, 1e24, 8.15),
        ('hub (< 0.1 pc)', 0.5e25, 2e25, 7.45)]
for (lab, n1, n2, y), c in zip(rows, blues):
    bar(y, n1 * N2S, n2 * N2S, c)
    ax.text(n1 * N2S / 1.15, y, lab, ha='right', va='center', fontsize=14, color=ink)

# filaments, hubs and ridges elsewhere (gray)
ax.text(xmin * 1.15, 6.6, 'filaments, hubs & ridges elsewhere', fontsize=13, color=ink2, fontweight='bold', va='center')
y = 5.95
bar(y, 3e20 * N2S, 3e22 * N2S, ref)
ax.text(3e22 * N2S * 1.15, y, 'Gould Belt filament crests (Arzoumanian+ 2019)', va='center', fontsize=13, color=ink)

y = 5.1                                               # Myers 2009: hubs > 1e22; Kumar+ 2020: x2-10 over filaments
ax.annotate('', xy=(4e22 * N2S, y), xytext=(1e22 * N2S, y),
            arrowprops=dict(arrowstyle='-|>', color=ref, lw=5, mutation_scale=22), zorder=3)
ax.plot(1e22 * N2S, y, '|', ms=16, mew=3, color=ref, zorder=3)
ax.text(4.6e22 * N2S, y, 'nearby HFS hubs > 10$^{22}$ (Myers 2009);\nhubs 2–10× their filaments (Kumar+ 2020)',
        va='center', fontsize=12, color=ink, linespacing=1.15)

y = 4.25
bar(y, 30 / 0.1, 100 / 0.1, ref)                     # Mon R2 main filaments at assumed W = 0.1 pc
ax.plot(1700 / np.pi, y, 'D', ms=9, color='#555555', mec='white', mew=1.5, zorder=4)
ax.text(1000 * 1.15, y, 'Mon R2 filaments; ◆ hub mean (Treviño-Morales+ 2019)', va='center', fontsize=12, color=ink)

y = 3.55
bar(y, 1e22 * N2S, 1e23 * N2S, ref)
ax.text(1e23 * N2S * 1.15, y, 'IRDCs (Peretto & Fuller 2009)', va='center', fontsize=13, color=ink)

y = 2.85
bar(y, 1e23 * N2S, 15000 / 2.3, ref)
ax.text(1e23 * N2S / 1.15, y, 'DR21 ridge (Hennemann+ 2012)', ha='right', va='center', fontsize=13, color=ink)

y = 2.15
bar(y, 500 / 0.15, 2000 / 0.15, ref)
ax.text(500 / 0.15 / 1.15, y, 'NGC 6334 filament (André+ 2016)', ha='right', va='center', fontsize=13, color=ink)

ax.set_yticks([])
for sp in ('left', 'right', 'top'):
    ax.spines[sp].set_visible(False)
ax.set_xlabel('Σ  [M$_\\odot$ pc$^{-2}$]')
top = ax.secondary_xaxis('top', functions=(lambda s: s / N2S, lambda n: n * N2S))
top.set_xlabel('N(H$_2$)  [cm$^{-2}$]', color=ink)
top.spines['top'].set_color(ink2)
ax.grid(axis='x', color=grid, lw=0.6, zorder=0)
fig.tight_layout()
out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'assets', 'radpress', 'sigma_hfs_references_w51_sgrb2.png')
fig.savefig(out, dpi=150, facecolor='white')
print('wrote', out, 'N2S =', N2S)
for name, s in [('AV7', s_av7), ('1e23', s_23), ('MonR2 hub', 1700 / np.pi), ('DR21 mean', 15000 / 2.3),
                ('NGC6334', (500 / 0.15, 2000 / 0.15))]:
    print(name, s, 'N =', np.array(s) / N2S)
