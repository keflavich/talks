"""Where along the line of sight does the CO-correlated reddening switch on?
Per-distance-bin slope of (reddening - local all-distance median) vs gas column,
then a step-function fit for the cloud distance."""
import sys, json; sys.path.insert(0, '.')
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import norm
import analyze, rc
from rc_fit import setup, LC, peak_dist
from analyze import M, sample_map, AV_PER_NH
from rc import AV_PER_ERZ, SIG_RC
rng = np.random.default_rng(21)

def local_sub(l, b, v, sel, K=40):
    xy = np.c_[l*np.cos(np.deg2rad(b)), b]
    t = cKDTree(xy[sel]); _, idx = t.query(xy, k=K)
    return v - np.median(v[sel][idx], axis=1)

def gas(cl, l, b, which):
    hi = sample_map(cl, 'nhi', l, b); h2 = sample_map(cl, 'nh2', l, b)
    return {'CO': 2*h2, 'HI': hi, 'NH': hi + 2*h2}[which]

def profile(cl, l, b, y, d, sel, edges, which, nnull=100):
    """slope of y vs gas column in each distance bin, null errors from shifted maps"""
    def slopes(lx, bx):
        X = np.nan_to_num(gas(cl, lx, bx, which)); inm = np.isfinite(sample_map(cl, 'nhi', lx, bx))
        out = []
        for i in range(len(edges)-1):
            s = sel & inm & (d >= edges[i]) & (d < edges[i+1])
            if s.sum() < 30 or (X[s] > 0).sum() < 5: out.append(np.nan); continue
            A = np.c_[X[s], np.ones(s.sum())]; out.append(np.linalg.lstsq(A, y[s], rcond=None)[0][0])
        return np.array(out)
    s0 = slopes(l, b)
    nl = []
    for _ in range(nnull):
        r = rng.uniform(8, 18)/60; th = rng.uniform(0, 2*np.pi)
        nl.append(slopes(l - r*np.cos(th), b - r*np.sin(th)))
    nl = np.array(nl)
    return s0 - np.nanmean(nl, 0), np.nanstd(nl, 0)

def step_scan(dc, s, e, P_of_D, Ds):
    """fit s = c + A*P(D, bin) by weighted LSQ for each D; return chi2(D), A(D)"""
    chi, amp = [], []
    g = np.isfinite(s) & np.isfinite(e) & (e > 0)
    for D in Ds:
        P = P_of_D(D)[g]; w = 1/e[g]**2
        A = np.c_[P, np.ones(g.sum())]; W = np.sqrt(w)[:, None]
        c = np.linalg.lstsq(A*W, s[g]*W[:, 0], rcond=None)[0]
        chi.append(np.sum(w*(s[g] - A@c)**2)); amp.append(c[0])
    return np.array(chi), np.array(amp)

out = {}
Ds = np.arange(5.0, 12.01, 0.1)
for cl in ['C1', 'C2']:
    out[cl] = {}
    # ---- red clump (Part 2): y = colour residual minus local all-distance RC median, in A_V units
    S = setup(cl, verbose=False)
    rcs = S['pops']['RC'] & np.isfinite(S['dc'])
    y = local_sub(S['l'], S['b'], S['dc'], rcs) * AV_PER_ERZ
    d = 10**((S['mu'] + 5)/5)/1000
    e_rc = np.array([6.6, 7.4, 7.9, 8.3, 8.6, 8.9, 9.2, 9.6, 10.1, 10.8, 12])
    dc_rc = np.array([np.median(d[rcs & (d >= e_rc[i]) & (d < e_rc[i+1])]) for i in range(len(e_rc)-1)])
    fR, sW = S['fRGB'], S['sW']
    def P_rc(D):
        muD = 5*np.log10(D*1000) - 5
        s_true = np.sqrt(max(sW**2 - SIG_RC**2, 0.05**2)); fb = norm.sf((muD - rc.MU_GC)/s_true)
        return (1-fR)*norm.sf((muD - (5*np.log10(dc_rc*1000)-5))/SIG_RC) + fR*fb
    for which in ['CO', 'HI']:
        s, e = profile(cl, S['l'], S['b'], y, d, rcs, e_rc, which)
        chi, amp = step_scan(dc_rc, s, e, P_rc, Ds)
        out[cl][f'RC_{which}'] = dict(dc=dc_rc.tolist(), s=s.tolist(), e=e.tolist(), chi=chi.tolist(), amp=amp.tolist())
        print(f'{cl} RC  {which}: ' + ' '.join(f'{x:.1f}:{v*1e21:+.2f}±{u*1e21:.2f}' for x, v, u in zip(dc_rc, s, e)) + '   [A_V per 1e21 cm-2]')
    # ---- per-star fits (Part 1): y = A_V minus local all-distance median (d>0.5 kpc)
    P1 = analyze.prep(cl)
    sel = (P1['d'] > 0.5) & (P1['d'] < 14)
    y1 = local_sub(P1['l'], P1['b'], P1['av'], sel)
    e_si = np.array([0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.3, 9.0, 9.8, 11, 14])
    dc_si = np.array([np.median(P1['d'][sel & (P1['d'] >= e_si[i]) & (P1['d'] < e_si[i+1])]) for i in range(len(e_si)-1)])
    sig_si = np.array([np.median(P1['sig'][sel & (P1['d'] >= e_si[i]) & (P1['d'] < e_si[i+1])]) for i in range(len(e_si)-1)])
    def P_si(D): return norm.sf((np.log(D) - np.log(dc_si))/sig_si)
    for which in ['CO', 'HI']:
        s, e = profile(cl, P1['l'], P1['b'], y1, P1['d'], sel, e_si, which)
        chi, amp = step_scan(dc_si, s, e, P_si, Ds)
        out[cl][f'SI_{which}'] = dict(dc=dc_si.tolist(), s=s.tolist(), e=e.tolist(), chi=chi.tolist(), amp=amp.tolist())
        print(f'{cl} SI  {which}: ' + ' '.join(f'{x:.1f}:{v*1e21:+.2f}±{u*1e21:.2f}' for x, v, u in zip(dc_si, s, e)))
    for key in out[cl]:
        chi = np.array(out[cl][key]['chi']); amp = np.array(out[cl][key]['amp'])
        good = amp > 0
        if not good.any(): print(f'   {key}: no positive step'); continue
        ch = np.where(good, chi, np.inf); i = np.argmin(ch); dchi = chi - ch[i]
        ok = good & (dchi < 1); ok4 = good & (dchi < 4)
        flat = np.max(chi) - ch[i]   # crude: improvement vs worst
        print(f'   {key}: best step D = {Ds[i]:.1f} kpc (1σ {Ds[ok].min():.1f}-{Ds[ok].max():.1f}, 2σ {Ds[ok4].min():.1f}-{Ds[ok4].max():.1f}); '
              f'step amplitude {amp[i]*1e21:.2f} mag per 1e21 = {amp[i]/AV_PER_NH:.2f}x Galactic')
out['Ds'] = Ds.tolist()
json.dump(out, open('dist_profile.json', 'w'))
