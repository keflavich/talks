import sys; sys.path.insert(0,'.')
from analyze import *
from step import edges
def offcorr(P, dav, off):
    """subtract the off-cloud mean dAV in each distance bin (removes A_V-distance bias)"""
    out = dav.copy(); ib = np.digitize(P['d'], edges)
    for k in np.unique(ib):
        s = ib == k; o = s & off
        out[s] -= np.median(dav[o]) if o.sum() > 20 else 0
    return out
def slope(P, y, x, sel):
    X = (x * P['pb'])[sel]; Y = y[sel]
    A = np.c_[X, np.ones_like(X)]; return np.linalg.lstsq(A, Y, rcond=None)[0][0]
def run(cl, dmin=5.0, nshift=200, D=None):
    P = prep(cl, D=D); F, _ = foreground(P); dav = P['av'] - F
    off = ~P['near_cloud']; y = offcorr(P, dav, off)
    sel0 = P['d'] > dmin
    res = {}
    L, B = M[f'{cl}_l'], M[f'{cl}_b']
    rng = np.random.default_rng(3)
    for lab, fn in [('N_HI only', lambda l, b: sample_map(cl,'nhi',l,b)),
                    ('N_HI+2N_H2', lambda l, b: sample_map(cl,'nhi',l,b)+2*sample_map(cl,'nh2',l,b))]:
        x = np.nan_to_num(fn(P['l'], P['b'])); sel = sel0 & P['inmap']
        k = slope(P, y, x, sel)
        # null: map shifted by random offsets of 8-25 arcmin; stars from the whole box
        null = []
        for _ in range(nshift):
            r = rng.uniform(8, 25) / 60; th = rng.uniform(0, 2*np.pi)
            xs = np.nan_to_num(fn(P['l'] - r*np.cos(th), P['b'] - r*np.sin(th)))
            ins = np.isfinite(fn(P['l'] - r*np.cos(th), P['b'] - r*np.sin(th)))
            if (xs > 0).sum() < 200: continue
            null.append(slope(P, y, xs, sel0 & ins))
        null = np.array(null)
        res[lab] = (k, np.std(null), np.mean(null))
        print(f'{cl} D={P["D"]} {lab:11s}: A_V/N_H = {k:+.2e}  (shift-null mean {np.mean(null):+.1e}, sd {np.std(null):.1e}, n={len(null)})'
              f'  -> {k/AV_PER_NH:+.2f} ± {np.std(null)/AV_PER_NH:.2f} x Bohlin')
    return res
if __name__ == '__main__':
    for cl in ['C1', 'C2']:
        run(cl); run(cl, D=8.2)
