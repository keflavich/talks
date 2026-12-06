import sys, json; sys.path.insert(0, '.')
import numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from analyze import M
INK = '#333333'; C_HI = '#c0632a'; C_CO = '#1f5fa8'; GREY = '#9a9a9a'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
FG = json.load(open('fg_cirrus_test.json')); IR = json.load(open('iris_results_B4.json')); GD = json.load(open('gaia_dr4_results.json'))
fig, axes = plt.subplots(2, 4, figsize=(24, 11), dpi=140)
for r, cl in enumerate(['C1', 'C2']):
    L0, B0 = M[f'{cl}_l'], M[f'{cl}_b']
    def cont(ax, lw=1.0):
        ax.contour(np.mod(L0, 360), B0, gaussian_filter(M[f'{cl}_nhi'], 3)/1e20, [0.5, 1.0], colors=C_HI, linewidths=lw)
        ax.contour(np.mod(L0, 360), B0, gaussian_filter(M[f'{cl}_nh2'], 2)/1e20, [2, 6], colors=C_CO, linewidths=lw*1.2)
    # IRIS 100 um
    Z = np.load(f'iris_{cl}_B4.npz'); L, B, I = Z['L'], Z['B'], Z['I']
    ax = axes[r, 0]; v = np.nanpercentile(I, [2, 98])
    im = ax.imshow(I, origin='lower', extent=[L[0, 0], L[0, -1], B[0, 0], B[-1, 0]], cmap='magma', vmin=v[0], vmax=v[1])
    cont(ax); plt.colorbar(im, ax=ax, shrink=0.8, label='I(100 μm) [MJy/sr]')
    x = IR[cl]; ax.set_title(f'{cl}: IRIS 100 μm (4.3′ beam)\nCO coefficient = {x["ratio_co"]:.1f} ± {x["ratio_co_err"]:.1f} × field-dust emissivity', fontsize=10)
    ax.set_xlabel('l (deg)'); ax.set_ylabel('b (deg)')
    # where is the CO-correlated dust? A_V of stars vs distance slice
    ax = axes[r, 1]
    for fw, col, mk in [('258', '#b04a2a', 'o'), ('70', C_CO, 's')]:
        ks = [k for k in FG[cl] if k.startswith(fw + '_')]
        dm = [np.mean([float(t) for t in k.split('_')[1].split('-')]) for k in ks]
        ax.errorbar(np.array(dm) + (0.08 if fw == '70' else -0.08), [FG[cl][k]['co'] for k in ks], [FG[cl][k]['co_err'] for k in ks], fmt=mk + '-', color=col, capsize=3,
                    label=f'CO template smoothed to {fw}″')
    ax.axhline(0, color=GREY, lw=0.8); ax.axhline(1, color=INK, ls='--', lw=0.8); ax.axvline({'C1': 8.7, 'C2': 9.7}[cl], color=GREY, ls=':', lw=1.2)
    ax.text({'C1': 8.7, 'C2': 9.7}[cl], ax.get_ylim()[1]*0.92, ' wind-model\n distance', fontsize=8, color=GREY, va='top')
    ax.set_xlabel('star distance slice (kpc)'); ax.set_ylabel('CO-correlated A_V of stars (× Galactic A_V/N_H)')
    ax.set_title(f'{cl}: DECaPS2 raw A_V (no foreground removal) regressed on CO,\nby distance of the stars (common shifted-map nulls)', fontsize=10); ax.legend(fontsize=8, frameon=False)
    # bar rotation: pm_l vs dereddened G for RC giants
    ax = axes[r, 2]; p = GD[cl]['pml_vs_G0']
    ax.plot(p['G0'], p['pml'], 'o-', color=INK); ax.set_xlabel('G₀ of red-clump giants (Gaia DR4 XP)'); ax.set_ylabel('median μ_l (mas/yr)')
    DM = 5*np.log10({'C1': 8.7, 'C2': 9.7}[cl]*1000) - 5 + 0.45; ax.axvline(DM, color=GREY, ls=':'); ax.text(DM, np.nanmax(p['pml']), ' cloud', fontsize=8, color=GREY, va='top')
    xr = GD[cl]['xp_reddening']
    ax.set_title(f'{cl}: bar rotation in Gaia DR4 proper motions (dμ_l/dG₀ = {GD[cl]["dpml_dG0"]:.2f} mas/yr/mag)\n'
                 f'far-PM − near-PM giants, on−off CO: ΔA_V = {xr["far_minus_near"]["dAV"]:+.2f} ± {xr["far_minus_near"]["err"]:.2f} mag', fontsize=10)
    # RVS candidates on the CO
    ax = axes[r, 3]
    s = pd.read_csv(f'gaia_dr4_slim_{cl}.csv'); rv = s.radial_velocity.notna()
    ax.scatter(s.l[rv], s.b[rv], s=4, c='#cccccc', lw=0, label='Gaia DR4 RVS stars')
    c = pd.read_csv(f'gaia_dr4_rvs_on_CO_{cl}.csv')
    g = c[c.bulge_like]; ax.scatter(g.l, g.b, s=28, c=np.where(g.farPM, '#c0392b', '#e69f00'), edgecolor='k', lw=0.4, zorder=3)
    ax.scatter([], [], s=28, c='#c0392b', edgecolor='k', lw=0.4, label=f'on CO, bulge giant, far-side PM ({int(g.farPM.sum())})')
    ax.scatter([], [], s=28, c='#e69f00', edgecolor='k', lw=0.4, label=f'on CO, bulge giant, near-side PM ({int((~g.farPM).sum())})')
    cont(ax); ax.set_xlim(np.mod(L0, 360).max(), np.mod(L0, 360).min()); ax.set_ylim(B0.min(), B0.max())
    ax.legend(fontsize=8, loc='lower left', frameon=True); ax.set_xlabel('l (deg)'); ax.set_ylabel('b (deg)')
    ax.set_title(f'{cl}: Gaia DR4 stars with RVS spectra on the CO (N_H2 > 2×10²⁰)\n= spectroscopic follow-up targets (K I 7699, DIB 8621 at cloud velocity)', fontsize=10)
fig.text(0.01, 0.004, 'Contours: N_HI = 0.5, 1×10$^{20}$ (orange); N_H2 = 2, 6×10$^{20}$ cm$^{-2}$ (blue). Field-dust emissivity = (I100 − CIB)/A_V of the foreground screen measured from DECaPS. '
         'AKARI FIS (1′) is unusable here: a survey gap runs through both clouds.', fontsize=9, color=INK)
fig.tight_layout(rect=[0, 0.015, 1, 1]); fig.savefig('free_followups.png')
