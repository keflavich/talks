import sys; sys.path.insert(0, '.')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from analyze import M
INK = '#333333'; C_HI = '#c0632a'; C_CO = '#1f5fa8'
BANDS = ['0.75–1.1 μm', '1.1–1.6 μm', '1.6–2.5 μm', '2.5–5.0 μm']
fig, axes = plt.subplots(2, 4, figsize=(21, 10), dpi=140)
for row, cl in enumerate(['C1', 'C2']):
    Z = np.load(f'spherex_maps_{cl}.npz'); l, b = Z['l'], Z['b']; ext = [l[0], l[-1], b[0], b[-1]]
    for j in range(4):
        img = Z[f'band{j}']; g = np.isfinite(img)
        sm = gaussian_filter(np.where(g, img, 0), 2.5)/np.maximum(gaussian_filter(g.astype(float), 2.5), 1e-3); sm[~g] = np.nan
        v = np.nanpercentile(np.abs(sm), 98)
        ax = axes[row, j]
        im = ax.imshow(100*sm, origin='lower', extent=ext, cmap='RdBu', vmin=-100*v, vmax=100*v)   # blue = brighter, red = dimmer
        L, B = M[f'{cl}_l'], M[f'{cl}_b']
        ax.contour(np.mod(L, 360), B, gaussian_filter(M[f'{cl}_nhi'], 3)/1e20, [0.5, 1.0], colors=C_HI, linewidths=1)
        ax.contour(np.mod(L, 360), B, gaussian_filter(M[f'{cl}_nh2'], 2)/1e20, [2, 6], colors=C_CO, linewidths=1.3)
        G = np.genfromtxt(f'gaia_{cl}.csv', delimiter=',', names=True)
        for gl, gb, gm in zip(G['l'], G['b'], G['phot_g_mean_mag']):
            if gm < 9: ax.add_patch(plt.Circle((gl, gb), (2.5 if gm < 7 else 1.5)/60, fill=False, ec='k', lw=1, ls='--'))
        ax.set_xlim(l[0], l[-1]); ax.set_ylim(b[0], b[-1])
        n = int(np.nanmedian(Z[f'n{j}'][Z[f'n{j}'] > 0]))
        ax.set_title(f'{cl}: SPHEREx ΔI/I, {BANDS[j]} (~{n} exposures)\nstars & >6′ structure removed, ~75″ smoothing', fontsize=9.5, color=INK)
        plt.colorbar(im, ax=ax, shrink=0.8, label='ΔI/I (%)   red = dimmer')
        ax.set_xlabel('l (deg)'); ax.set_ylabel('b (deg)')
fig.text(0.01, 0.005, 'Contours: N_HI = 0.5, 1×10$^{20}$ (orange), N_H2 = 2, 6×10$^{20}$ cm$^{-2}$ (blue). Dashed circles: Gaia stars with G<9 (the blob on C1\'s northern CO clump is the halo of a G=6.4 foreground star). For Galactic dust, a CO clump with N_H ≈ 2×10$^{21}$ and half the bulge light behind it would dim the 0.75–1.1 μm band by ≈ 3–4%.', fontsize=9, color=INK)
fig.tight_layout(rect=[0, 0.02, 1, 1]); fig.savefig('spherex_dimming_maps.png')
