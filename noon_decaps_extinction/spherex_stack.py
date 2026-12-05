import sys, json; sys.path.insert(0, '.')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from analyze import AV_PER_NH
INK = '#333333'; C_HI = '#c0632a'; C_CO = '#2a6fb0'; GREY = '#9a9a9a'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': GREY, 'axes.labelcolor': INK, 'xtick.color': INK,
                     'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False})
R = json.load(open('spherex_results.json'))
LT = np.array([0.55, 0.78, 0.92, 1.25, 1.65, 2.15, 3.6, 4.5, 5.0]); AT = np.array([1, 0.51, 0.39, 0.282, 0.175, 0.112, 0.063, 0.048, 0.045])
def tau_gal(lam): return np.exp(np.interp(np.log(lam), np.log(LT), np.log(AT))) * AV_PER_NH*1e20 / 1.086
FB = {'C1': (0.50, 'cloud at 8.7 kpc, f_behind=0.5'), 'C2': (0.24, 'cloud at 9.7 kpc, f_behind=0.24')}
edges = np.exp(np.linspace(np.log(0.74), np.log(5.02), 25))
EM_100 = 0.62   # MJy/sr at 100 um per 1e20 H (diffuse ISM, chi=1) -- reference only
def stack(d, key, lamk, norm=False):
    lam = np.array([x[lamk] for x in d]); k = np.array([x['k_'+key] for x in d]); nl = np.array([x['null_'+key] for x in d])
    lev = np.array([x['level_clean'] for x in d])
    if norm: k = -k/lev; nl = -nl/lev[:, None]
    out = []
    for i in range(len(edges)-1):
        s = (lam >= edges[i]) & (lam < edges[i+1])
        if s.sum() < 2: continue
        real = np.mean(k[s]); nulls = np.nanmean(nl[s], axis=0)
        out.append((np.exp(np.mean(np.log(lam[s]))), real - np.nanmedian(nulls), np.nanstd(nulls), real, nulls))
    return out
def band_fit(rows, model_fn, lo, hi):
    """fit amplitude of model to stacked spectrum, real and each null realization"""
    s = [r for r in rows if lo <= r[0] < hi]
    if not s: return np.nan, np.nan
    lam = np.array([r[0] for r in s]); mdl = model_fn(lam); e = np.array([r[2] for r in s])
    w = 1/e**2
    a = lambda y: np.sum(w*mdl*y)/np.sum(w*mdl**2)
    real = a(np.array([r[3] for r in s])); nulls = np.array([a(np.array([r[4][j] for r in s])) for j in range(len(s[0][4]))])
    g = np.isfinite(nulls); return real - np.median(nulls[g]), np.std(nulls[g])
fig, axes = plt.subplots(2, 2, figsize=(14, 9), dpi=150)
summary = {}
for row, cl in enumerate(['C1', 'C2']):
    d = R[cl]; summary[cl] = {}; fb, fl = FB[cl]
    for key, lamk, col, lab in [('h2', 'lam_h2', C_CO, '2N_H2 (CO)'), ('hi', 'lam_hi', C_HI, 'N_HI')]:
        off = 1.0 if key == 'h2' else 1.015
        for j, norm in enumerate([False, True]):
            rows = stack(d, key, lamk, norm)
            lam = np.array([r[0] for r in rows]); v = np.array([r[1] for r in rows]); e = np.array([r[2] for r in rows])
            axes[row, j].errorbar(lam*off, v, e, fmt='o', ms=4, color=col, lw=1.1, capsize=0, label=lab)
            summary[cl][f'{key}_{"tau" if norm else "I"}'] = dict(lam=lam.tolist(), v=v.tolist(), e=e.tolist())
            if norm:
                for lo, hi in [(0.7, 1.3), (1.3, 2.6), (2.6, 5.1), (0.7, 5.1)]:
                    a, ea = band_fit(rows, lambda x: fb*tau_gal(x), lo, hi)
                    print(f'{cl} {key:2s} decrement {lo}-{hi} um: dust/gas = {a:+.2f} ± {ea:.2f} x Galactic')
                    summary[cl][f'{key}_dg_{lo}-{hi}'] = (a, ea)
            else:
                # PAH 3.3 um: feature bins minus adjacent continuum, with common-shift nulls
                pa = [r for r in rows if 3.15 <= r[0] < 3.45]; co = [r for r in rows if (2.75 <= r[0] < 3.15) or (3.45 <= r[0] < 3.9)]
                if pa and co:
                    real = np.mean([r[3] for r in pa]) - np.mean([r[3] for r in co])
                    nul = np.nanmean([r[4] for r in pa], 0) - np.nanmean([r[4] for r in co], 0)
                    print(f'{cl} {key:2s} PAH 3.3 bump: {real - np.nanmedian(nul):+.4f} ± {np.nanstd(nul):.4f} MJy/sr per 1e20')
                    summary[cl][f'{key}_pah'] = (real - np.nanmedian(nul), np.nanstd(nul))
    ll = np.exp(np.linspace(np.log(0.75), np.log(5), 200))
    axes[row, 1].plot(ll, fb*tau_gal(ll), '-', color=INK, lw=1.5, alpha=0.6, label=f'Galactic dust ({fl})')
    axes[row, 1].plot(ll, 0.2*fb*tau_gal(ll), ':', color=INK, lw=1.5, label='0.2 × Galactic')
    for ax in axes[row]:
        ax.axhline(0, color=GREY, lw=0.8); ax.set_xscale('log'); ax.set_xticks([0.8, 1, 1.5, 2, 3, 4, 5]); ax.set_xticklabels(['0.8', '1', '1.5', '2', '3', '4', '5'])
        ax.axvline(3.29, color=GREY, lw=0.8, ls='--'); ax.set_xlabel('wavelength (μm)')
    axes[row, 0].set_ylabel('gas-correlated brightness\n[MJy/sr per 10$^{20}$ cm$^{-2}$]'); axes[row, 0].set_title(f'{cl}: SPHEREx brightness correlated with gas (dashed: PAH 3.3 μm)', fontsize=10, color=INK)
    axes[row, 1].set_ylabel('fractional decrement per 10$^{20}$ cm$^{-2}$'); axes[row, 1].set_title(f'{cl}: decrement of diffuse bulge light', fontsize=10, color=INK)
    axes[row, 0].legend(fontsize=8, frameon=False); axes[row, 1].legend(fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('spherex_clouds.png')
json.dump(summary, open('spherex_stack.json', 'w'))
