import sys, json; sys.path.insert(0, '.')
import numpy as np, rc
from rc_fit import *
rng = np.random.default_rng(5)
POPS = {'RC': ('RC',), 'all': ('RC', 'TO', 'UGB')}

def null_off(S, D, pops, key='NH', n=80):
    out = []
    for _ in range(n):
        r = rng.uniform(8, 18)/60; th = rng.uniform(0, 2*np.pi)
        out.append(fit_k(S, D, pops, key, sel_extra=S['off'], l=S['l']-r*np.cos(th), b=S['b']-r*np.sin(th))[0])
    return np.array(out)

def inject(S, D, k_ratio):
    """add E(r-z) = k_ratio * Galactic * N_H to stars truly behind D; recompute foreground"""
    T = dict(S); T['pops'] = S['pops']
    muD = 5*np.log10(D*1000) - 5
    s_true = np.sqrt(max(S['sW']**2 - SIG_RC**2, 0.05**2))
    mu_true = rc.MU_GC + rng.normal(0, s_true, len(S['c']))          # bulge star
    isRC = S['pops']['RC'] & (rng.uniform(size=len(S['c'])) > S['fRGB'])
    mu_true[isRC] = (S['mu'] + rng.normal(0, SIG_RC, len(S['c'])))[isRC]
    E = k_ratio*AV_PER_NH/AV_PER_ERZ * S['NH'] * (mu_true > muD)
    T['dc'] = S['dc'] + E
    F, ref, _ = foreground(T); T['y'] = T['dc'] - F; T['ref'] = ref
    return T

res = {}
for cl in ['C1', 'C2']:
    S = setup(cl); S['cl'] = cl; dpk = S['dpk']
    res[cl] = {'dpk': dpk, 'scan': {}}
    print(f'== {cl}: bar-model RC-peak distance {dpk:.2f} kpc; wind-model cloud distance {DCL[cl]} kpc')
    # injection-recovery at two distances
    for D in [dpk, DCL[cl]]:
        for kin in [1.0, 0.3]:
            T = inject(S, D, kin)
            out = [ratio(fit_k(T, D, POPS[p])[0]) - ratio(fit_k(S, D, POPS[p])[0]) for p in POPS]
            print(f'   inject {kin:.1f}x at D={D:.2f}: recovered excess RC {out[0]:.2f}, all {out[1]:.2f}')
    for D in [7.5, 8.0, 8.2, 8.5, dpk, 9.0, 9.3, 9.7, 10.2, 11.0]:
        fb = pbehind(S, D)[1]; row = {'f_behind': fb}
        for p in POPS:
            for key in ['NH', 'NHI']:
                k = ratio(fit_k(S, D, POPS[p], key)[0]); nl = ratio(null_off(S, D, POPS[p], key, n=50))
                row[f'{p}_{key}'] = (k - nl.mean(), nl.std(), k)
        res[cl]['scan'][f'{D:.2f}'] = row
        print(f'   D={D:5.2f} f_beh={fb:.2f} | N_H: RC {row["RC_NH"][0]:+.2f}±{row["RC_NH"][1]:.2f}  all {row["all_NH"][0]:+.2f}±{row["all_NH"][1]:.2f}'
              f' | N_HI: RC {row["RC_NHI"][0]:+.2f}±{row["RC_NHI"][1]:.2f}  all {row["all_NHI"][0]:+.2f}±{row["all_NHI"][1]:.2f}  (x Galactic, null-corrected)')
json.dump(res, open('rc_results.json', 'w'), indent=1)
