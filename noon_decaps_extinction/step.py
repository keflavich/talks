import sys; sys.path.insert(0,'.')
from analyze import *
edges = np.array([0.5,1.5,2.5,3.5,4.5,5.5,6.5,7.5,8.5,9.5,10.5,12,15])
def boot_mean(y, n=300, rng=np.random.default_rng(2)):
    if len(y) < 10: return np.nan, np.nan
    return y.mean(), np.std([y[rng.integers(0,len(y),len(y))].mean() for _ in range(n)])
def run(cl, verbose=True):
    P = prep(cl); F, _ = foreground(P); dav = P['av'] - F
    NH = P['nhi'] + 2*P['nh2']
    off = ~P['near_cloud']                         # well away from the HI cloud
    groups = {'HI>1e20': P['inmap'] & (P['nhi'] > 1e20),
              'HI 0.3-1e20': P['inmap'] & (P['nhi'] > 0.3e20) & (P['nhi'] <= 1e20),
              'CO (N_H2>2e20)': P['inmap'] & (P['nh2'] > 2e20)}
    rows = []
    for i in range(len(edges)-1):
        bd = (P['d'] >= edges[i]) & (P['d'] < edges[i+1])
        mo, eo = boot_mean(dav[bd & off])
        r = [0.5*(edges[i]+edges[i+1]), (bd&off).sum(), mo]
        for g in groups.values():
            mg, eg = boot_mean(dav[bd & g]); r += [(bd&g).sum(), mg - mo, np.hypot(eg, eo),
                                                   np.nanmean(P['nhi'][bd&g]), np.nanmean(NH[bd&g])]
        rows.append(r)
    if verbose:
        print(f'== {cl} (D={P["D"]} kpc)   columns: d  N_off <dAV_off> | per group: N, on-off, err, <NHI>, <NH>')
        print('   groups:', list(groups))
        for r in rows:
            print(f'{r[0]:5.1f} {r[1]:6d} {r[2]:+.3f} | ' + ' | '.join(
                f'{int(r[3+5*j]):5d} {r[4+5*j]:+.3f}±{r[5+5*j]:.3f} {r[6+5*j]/1e20:4.2f} {r[7+5*j]/1e20:5.2f}' for j in range(3)))
    return P, dav, rows, list(groups)
if __name__ == '__main__':
    for cl in ['C1','C2']: run(cl)
