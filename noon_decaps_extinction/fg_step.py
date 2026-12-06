"""Step in CO-correlated A_V between stars behind (d>8.5) and well in front (0.5-4 kpc), same shifted nulls (cancels common foreground)."""
import sys, json; sys.path.insert(0, '.')
import numpy as np
from fg_cirrus_test import tmpl, M, AV_PER_NH
rng = np.random.default_rng(4); SHIFTS = [(rng.uniform(8, 16)/60, rng.uniform(0, 2*np.pi)) for _ in range(300)]
res = {}
for cl, dbk in [('C1', 9.5), ('C2', 10.5)]:
    S = np.load(cl + '.npy'); S = S[(S['chi2'] < 10) & np.isfinite(S['extinction_3']) & np.isfinite(S['dist_3'])]
    l, b = S['glon'], S['glat']; lc, bc = M[f'{cl}_l'].mean(), M[f'{cl}_b'].mean()
    box = (np.abs(l - lc) < 0.35) & (np.abs(b - bc) < 0.35)
    fr = box & (S['dist_3'] > 0.5) & (S['dist_3'] < 4); bk = box & (S['dist_3'] > dbk)
    res[cl] = {}
    for fwhm in [258.0, 70.0]:
        def k(s, dl, db):
            co = 2*tmpl(cl, 'nh2', l[s] - dl, b[s] - db, fwhm)/1e20; hi = tmpl(cl, 'nhi', l[s] - dl, b[s] - db, fwhm)/1e20
            X = l[s] - lc; Y = b[s] - bc
            A = np.c_[np.ones(s.sum()), X, Y, X*X, Y*Y, X*Y, co, hi]
            return np.linalg.lstsq(A, S['extinction_3'][s], rcond=None)[0][6]
        d0 = k(bk, 0, 0) - k(fr, 0, 0)
        nl = np.array([k(bk, r*np.cos(t), r*np.sin(t)) - k(fr, r*np.cos(t), r*np.sin(t)) for r, t in SHIFTS])
        med = np.median(nl); sd = 1.4826*np.median(np.abs(nl - med)); g = AV_PER_NH*1e20
        res[cl][f'{fwhm:.0f}'] = dict(step=(d0 - med)/g, err=sd/g, n_front=int(fr.sum()), n_back=int(bk.sum()))
        print(cl, f'beam {fwhm:.0f}": step (d>{dbk} minus 0.5-4 kpc) in CO-correlated A_V = {(d0-med)/g:+.2f} ± {sd/g:.2f} x Galactic')
json.dump(res, open('fg_step.json', 'w'), indent=1)
