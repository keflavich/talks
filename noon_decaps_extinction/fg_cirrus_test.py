"""Where along the line of sight is the dust that correlates with C1's CO at IRIS (4.3') resolution?
Regress raw DECaPS A_V (no foreground subtraction) of stars in distance slices on the 4.3'-smoothed CO and HI templates."""
import sys, json; sys.path.insert(0, '.')
import numpy as np
from scipy.ndimage import gaussian_filter, map_coordinates
from analyze import M, AV_PER_NH
rng = np.random.default_rng(3); SHIFTS = [(rng.uniform(8, 16)/60, rng.uniform(0, 2*np.pi)) for _ in range(200)]
def tmpl(cl, key, l, b, fwhm):
    ml, mb = M[f'{cl}_l'], M[f'{cl}_b']; g = np.nan_to_num(M[f'{cl}_{key}']); pix = abs(ml[1]-ml[0])*3600
    gs = gaussian_filter(g, fwhm/2.355/pix, mode='constant')
    return map_coordinates(gs, [(b - mb[0])/(mb[1]-mb[0]), (l - ml[0])/(ml[1]-ml[0])], order=1, cval=0.0)
out = {}
for cl in ['C1', 'C2']:
    S = np.load(cl + '.npy'); S = S[(S['chi2'] < 10) & np.isfinite(S['extinction_3']) & np.isfinite(S['dist_3'])]
    l, b = S['glon'], S['glat']; lc, bc = M[f'{cl}_l'].mean(), M[f'{cl}_b'].mean()
    box = (np.abs(l - lc) < 0.35) & (np.abs(b - bc) < 0.35)
    out[cl] = {}
    for fwhm in [258.0, 70.0]:
        for d0, d1 in [(0.5, 2), (2, 4), (4, 6), (6, 7.5), (7.5, 9), (9, 12)]:
            s = box & (S['dist_3'] >= d0) & (S['dist_3'] < d1)
            av = S['extinction_3'][s]; X = l[s] - lc; Y = b[s] - bc
            def fit(dl, db):
                co = 2*tmpl(cl, 'nh2', l[s] - dl, b[s] - db, fwhm)/1e20; hi = tmpl(cl, 'nhi', l[s] - dl, b[s] - db, fwhm)/1e20
                A = np.c_[np.ones(s.sum()), X, Y, X*X, Y*Y, X*Y, co, hi]
                return np.linalg.lstsq(A, av, rcond=None)[0][6:8]
            k0 = fit(0, 0); nl = np.array([fit(r*np.cos(t), r*np.sin(t)) for r, t in SHIFTS])
            med = np.median(nl, 0); sd = 1.4826*np.median(np.abs(nl - med), 0)
            kk = (k0 - med)/(AV_PER_NH*1e20); ee = sd/(AV_PER_NH*1e20)
            out[cl][f'{fwhm:.0f}_{d0}-{d1}'] = dict(n=int(s.sum()), co=kk[0], co_err=ee[0], hi=kk[1], hi_err=ee[1])
            print(cl, f'beam {fwhm:.0f}"  d {d0:>4}-{d1:<4} kpc  N={s.sum():6d}   CO: {kk[0]:+.2f} ± {ee[0]:.2f}   HI: {kk[1]:+.2f} ± {ee[1]:.2f}  (x Galactic A_V/N_H)')
json.dump(out, open('fg_cirrus_test.json', 'w'), indent=1)
