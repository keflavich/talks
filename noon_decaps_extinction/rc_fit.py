import sys; sys.path.insert(0, '.')
import numpy as np, rc
from rc import *
BAR_ANGLE = 27.0   # deg (Wegg & Gerhard 2013)
LC = {'C1': -1.851, 'C2': -2.451}
def peak_dist(cl, R0=8.2):
    """distance where the line of sight crosses the bar major axis (far side at l<0)"""
    t = np.tan(np.deg2rad(abs(LC[cl])))
    return R0 + R0*t/np.tan(np.deg2rad(BAR_ANGLE))

def setup(cl, verbose=True):
    S = load(cl, verbose)
    dpk = peak_dist(cl); S['mu'] = 5*np.log10(dpk*1000) - 5 + (S['W'] - S['Wpk']); S['dpk'] = dpk
    rc.MU_GC = 5*np.log10(dpk*1000) - 5
    F, ref, _ = foreground(S); S['y'] = S['dc'] - F; S['ref'] = ref
    S['NHI'] = np.nan_to_num(sample_map(cl, 'nhi', S['l'], S['b']))
    S['NH'] = S['NHI'] + 2*np.nan_to_num(sample_map(cl, 'nh2', S['l'], S['b']))
    return S

def fit_k(S, D, pops=('RC', 'TO', 'UGB'), key='NH', sel_extra=None, l=None, b=None):
    """joint fit y = a_pop + k * N_H * P_behind ; returns k [E(r-z) per cm^-2]"""
    p, fb = pbehind(S, D)
    X, Y, cols = [], [], []
    nmap = S[key] if l is None else np.nan_to_num(sample_map(S['cl'], 'nhi', l, b) + (0 if key == 'NHI' else 2*np.nan_to_num(sample_map(S['cl'], 'nh2', l, b))))
    inmap = S['inmap'] if l is None else np.isfinite(sample_map(S['cl'], 'nhi', l, b))
    rows = []
    for j, pp in enumerate(pops):
        s = S['pops'][pp] & inmap & ~S['ref'] & np.isfinite(S['y'])
        if sel_extra is not None: s &= sel_extra
        rows.append((s, j))
    n = sum(r[0].sum() for r in rows)
    A = np.zeros((n, 1 + len(pops))); yv = np.zeros(n); i0 = 0
    for s, j in rows:
        m = s.sum(); A[i0:i0+m, 0] = (nmap*p)[s]; A[i0:i0+m, 1+j] = 1; yv[i0:i0+m] = S['y'][s]; i0 += m
    # robust: clip 4-sigma outliers once
    c = np.linalg.lstsq(A, yv, rcond=None)[0]; res = yv - A@c; sd = 1.4826*np.median(np.abs(res))
    g = np.abs(res) < 4*sd
    c = np.linalg.lstsq(A[g], yv[g], rcond=None)[0]
    chi2 = np.sum(((yv - A@c)[g]/sd)**2)
    return c[0], chi2, n

def shift_null(S, D, key='NH', n=150, rng=np.random.default_rng(11), **kw):
    out = []
    for _ in range(n):
        r = rng.uniform(8, 18)/60; th = rng.uniform(0, 2*np.pi)
        out.append(fit_k(S, D, key=key, l=S['l'] - r*np.cos(th), b=S['b'] - r*np.sin(th), **kw)[0])
    return np.array(out)

def ratio(k): return k*AV_PER_ERZ/AV_PER_NH

if __name__ == '__main__':
    for cl in ['C1', 'C2']:
        S = setup(cl); S['cl'] = cl
        print(f'  bar-model RC peak distance {S["dpk"]:.2f} kpc')
        for D in [DCL[cl], S['dpk'], 8.2]:
            fb = pbehind(S, D)[1]
            for key in ['NH', 'NHI']:
                for pops in [('RC',), ('TO',), ('RC', 'TO', 'UGB')]:
                    k, _, n = fit_k(S, D, pops, key)
                    nl = shift_null(S, D, key, n=60, pops=pops)
                    print(f'  D={D:.2f} (f_behind={fb:.2f}) {key:3s} {"+".join(pops):9s} N={n:6d}: '
                          f'A_V/N_H = {ratio(k):+.2f} ± {ratio(np.std(nl)):.2f} x Galactic (null mean {ratio(np.mean(nl)):+.2f})')
