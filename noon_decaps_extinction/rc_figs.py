import sys, json; sys.path.insert(0, '.')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from rc_fit import *
from step import boot_mean
INK = '#333333'; C_CO = '#2a6fb0'; C_HI = '#c0632a'; GREY = '#9a9a9a'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': GREY, 'axes.labelcolor': INK, 'xtick.color': INK,
                     'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False})
res = json.load(open('rc_results.json'))
fig, axes = plt.subplots(2, 3, figsize=(16, 9.5), dpi=150)
for row, cl in enumerate(['C1', 'C2']):
    S = setup(cl, verbose=False); S['cl'] = cl; dpk = S['dpk']
    # (a) CMD with population selections
    ax = axes[row, 0]
    ax.hist2d(S['c'][S['off']], S['W'][S['off']], bins=250, range=[[0.4, 2.4], [11, 20]], cmap='Greys',
              norm=matplotlib.colors.LogNorm())
    for p, col in [('RC', C_CO), ('TO', C_HI), ('UGB', '#5a9e5a')]:
        s = S['pops'][p] & S['off']; k = np.random.default_rng(0).choice(np.where(s)[0], min(s.sum(), 2500), replace=False)
        ax.plot(S['c'][k], S['W'][k], ',', color=col, alpha=0.6)
        ax.text(2.3, np.median(S['W'][s]), {'RC': 'red clump', 'TO': 'turnoff/subgiants', 'UGB': 'upper RGB'}[p],
                color=INK, ha='right', va='center', fontsize=9)
    ax.set_ylim(20, 11); ax.set_xlabel('r − z'); ax.set_ylabel('W = z − 1.27 (r − z)')
    ax.set_title(f'{cl}: DECaPS2 off-cloud CMD (extinction-free W)', fontsize=10, color=INK)
    # (b) red clump colour excess vs RC distance, on CO clumps vs HI-only
    ax = axes[row, 1]
    rcs = S['pops']['RC'] & S['inmap'] & ~S['ref'] & np.isfinite(S['y'])
    d = 10**((S['mu'] + 5)/5)/1000
    edges = np.array([6.5, 7.5, 8.1, 8.6, 9.1, 9.7, 10.5, 12])
    dc = 0.5*(edges[1:]+edges[:-1])
    for g, col, lab in [(S['NH'] > 5e20, C_CO, 'N_H > 5e20 (CO clumps)'), ((S['NHI'] > 0.5e20) & (S['NH'] < 2e20), C_HI, 'HI only, N_HI > 0.5e20')]:
        offs = rcs & (S['NH'] == 0) & S['off']
        mm, ee, nn, nh = [], [], [], []
        for i in range(len(dc)):
            b = (d >= edges[i]) & (d < edges[i+1])
            m1, e1 = boot_mean(S['y'][rcs & g & b]); m0, e0 = boot_mean(S['y'][offs & b])
            mm.append(m1 - m0); ee.append(np.hypot(e1, e0)); nn.append((rcs & g & b).sum()); nh.append(np.mean(S['NH'][rcs & g & b]))
        mm, ee, nh = map(np.array, (mm, ee, nh))
        ax.errorbar(dc, mm*AV_PER_ERZ, ee*AV_PER_ERZ, fmt='o', ms=5, color=col, lw=1.2, capsize=0, label=lab)
        for i in range(len(dc)): ax.text(dc[i], (mm[i]+ee[i])*AV_PER_ERZ+0.02, str(nn[i]), fontsize=7, color=GREY, ha='center')
        # expectation for a Galactic dust-to-gas ratio, cloud at the wind-model distance
        for D, ls in ([(DCL[cl], '-'), (dpk, '--')] if abs(DCL[cl]-dpk) > 0.1 else [(DCL[cl], '-')]):
            muD = 5*np.log10(D*1000) - 5
            P = (1-S['fRGB'])*norm.sf((muD - (5*np.log10(dc*1000)-5))/SIG_RC) + S['fRGB']*pbehind(S, D)[1]
            if col == C_CO:
                ax.plot(dc, AV_PER_NH*nh*P, ls, color=col, lw=1.8, alpha=0.5, label=f'Galactic dust, cloud at {D:.1f} kpc')
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_xlabel('red-clump distance from W (kpc)'); ax.set_ylabel('on − off reddening, as A_V (mag)')
    ax.set_title(f'{cl}: red-clump reddening excess vs distance', fontsize=10, color=INK); ax.legend(fontsize=7.5, frameon=False, loc='upper left')
    # (c) dust-to-gas ratio vs assumed cloud distance
    ax = axes[row, 2]
    Ds = np.array(sorted(float(k) for k in res[cl]['scan']))
    for key, col, lab in [('all_NH', C_CO, 'N_HI + 2N_H2, all populations'), ('RC_NH', '#7aa6d6', 'N_HI + 2N_H2, red clump only'),
                          ('all_NHI', C_HI, 'N_HI only, all populations')]:
        v = np.array([res[cl]['scan'][f'{D:.2f}'][key][0] for D in Ds]); e = np.array([res[cl]['scan'][f'{D:.2f}'][key][1] for D in Ds])
        ax.plot(Ds, v, '-o', color=col, ms=4, lw=1.5, label=lab); ax.fill_between(Ds, v-e, v+e, color=col, alpha=0.15, lw=0)
    ax.axhline(1, color=INK, lw=1, ls=':'); ax.text(Ds[0], 1.03, 'Galactic (Bohlin+78)', fontsize=8, color=INK)
    ax.axhline(0, color=GREY, lw=0.8)
    ax.axvline(dpk, color=GREY, ls='--', lw=0.8); ax.text(dpk, ax.get_ylim()[1] if False else 2.9, ' bulge RC peak', fontsize=8, color=INK, va='top')
    ax.axvline(DCL[cl], color=GREY, ls='-', lw=0.8); ax.text(DCL[cl], 2.6, ' wind model', fontsize=8, color=INK, va='top')
    ax.set_ylim(-0.6, 3); ax.set_xlabel('assumed cloud distance (kpc)'); ax.set_ylabel('A_V / N_H  (× Galactic)')
    ax.set_title(f'{cl}: inferred dust-to-gas ratio vs cloud distance', fontsize=10, color=INK)
    ax.legend(fontsize=7.5, frameon=False, loc='lower right', bbox_to_anchor=(1, 0.55))
fig.tight_layout(); fig.savefig(sys.argv[1])
