import sys, json; sys.path.insert(0, '.')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from wise import *
rng = np.random.default_rng(4)
INK = '#333333'; C_HI = '#c0632a'; C_CO = '#2a6fb0'; GREY = '#9a9a9a'
MASK_STARS = len(sys.argv) > 1
SM = 4.0   # gaussian sigma in 6" pixels (~56" FWHM) applied to both WISE and gas
def starmask(cl):
    m = None
    for bd in [1, 3, 4]:
        img = np.load(f'wise_{cl}_w{bd}.npy'); r, _ = clean(img)
        mad = 1.4826*np.nanmedian(np.abs(r - np.nanmedian(r)))
        mm = np.nan_to_num(r) > 2.5*mad
        from scipy.ndimage import binary_dilation
        mm = binary_dilation(mm, iterations=4)
        m = mm if m is None else (m | mm)
    return m
SMASK = {}
def prep_band(cl, band):
    l, b = np.load(f'wise_{cl}_lb.npy'); img = np.load(f'wise_{cl}_w{band}.npy')
    r, s = clean(img)
    if MASK_STARS:
        if cl not in SMASK: SMASK[cl] = starmask(cl)
        r[SMASK[cl]] = np.nan
    good = np.isfinite(r); rf = np.where(good, r, 0)
    sm = gaussian_filter(rf, SM) / np.maximum(gaussian_filter(good.astype(float), SM), 1e-3); sm[~good] = np.nan
    return l, b, sm
def gas_sm(cl, l, b, dl=0, db=0):
    out = {}
    for k in ['nhi', 'nh2']:
        g = gas_on_grid(cl, k, l - dl, b - db); inm = np.isfinite(g); gf = np.where(inm, g, 0)
        s = gaussian_filter(gf, SM)/np.maximum(gaussian_filter(inm.astype(float), SM), 1e-3); s[~inm] = np.nan
        out[k] = s
    return out
def fit(img, G, mask=None):
    x1 = G['nhi']; x2 = 2*G['nh2']
    g = np.isfinite(img) & np.isfinite(x1) & np.isfinite(x2)
    if mask is not None: g &= mask
    A = np.c_[x1[g]/1e20, x2[g]/1e20, np.ones(g.sum())]
    return np.linalg.lstsq(A, img[g], rcond=None)[0][:2]
res = {}
fig, axes = plt.subplots(2, 4, figsize=(19, 9.5), dpi=130)
for row, cl in enumerate(['C1', 'C2']):
    res[cl] = {}
    for jb, band in enumerate([3, 4, 1]):
        l, b, sm = prep_band(cl, band)
        G = gas_sm(cl, l, b)
        k = fit(sm, G)
        nl = []
        for _ in range(400):
            r = rng.uniform(8, 16)/60; th = rng.uniform(0, 2*np.pi)
            Gs = gas_sm(cl, l, b, r*np.cos(th), r*np.sin(th))
            fin = np.isfinite(sm)
            if ((Gs['nh2'] > 0.5e20) & fin).sum() < 150 or ((Gs['nhi'] > 0.3e20) & fin).sum() < 800: continue
            nl.append(fit(sm, Gs))
        nl = np.array(nl)
        kk = k - np.median(nl, 0); ee = 1.4826*np.median(np.abs(nl - np.median(nl, 0)), 0)
        rms = np.nanstd(sm)
        res[cl][f'W{band}'] = dict(HI=(kk[0], ee[0]), H2=(kk[1], ee[1]), rms=rms)
        print(f'{cl} W{band}: dI/dN_HI = {kk[0]:+.4f} ± {ee[0]:.4f},  dI/d(2N_H2) = {kk[1]:+.4f} ± {ee[1]:.4f}  MJy/sr per 1e20 H   (map rms {rms:.3f} MJy/sr, {len(nl)} nulls)')
        if band in (3, 4):
            ax = axes[row, jb]
            lim = np.nanpercentile(sm, [2, 98])
            ax.imshow(sm, origin='lower', extent=[l[0], l[-1], b[0], b[-1]], cmap='Greys', vmin=lim[0], vmax=lim[1])
            Gr = gas_sm(cl, l, b)
            ax.contour(l, b, Gr['nhi']/1e20, [0.5, 1.0], colors=C_HI, linewidths=1)
            ax.contour(l, b, Gr['nh2']/1e20, [1, 3], colors=C_CO, linewidths=1.2)
            ax.set_title(f'{cl}: WISE W{band} ({"12" if band == 3 else "22"} μm), stars & >6′ removed\nHI (orange) 0.5,1e20; H2 (blue) 1,3e20', fontsize=9, color=INK)
            ax.set_xlabel('l (deg)'); ax.set_ylabel('b (deg)')
    # scatter panels: binned W3 / W4 vs gas
    for jb, band in enumerate([3, 4]):
        ax = axes[row, 2+jb]
        l, b, sm = prep_band(cl, band); G = gas_sm(cl, l, b)
        for key, col, lab, mult in [('nh2', C_CO, '2N_H2', 2), ('nhi', C_HI, 'N_HI', 1)]:
            x = (mult*G[key]/1e20).ravel(); y = sm.ravel(); g = np.isfinite(x) & np.isfinite(y)
            edges = np.array([0, 0.05, 0.3, 0.6, 1, 1.5, 2, 4, 8, 15, 30])
            xs, ys, es = [], [], []
            for i in range(len(edges)-1):
                s = g & (x >= edges[i]) & (x < edges[i+1])
                if s.sum() < 30: continue
                xs.append(x[s].mean()); ys.append(np.median(y[s])); es.append(1.25*np.std(y[s])/np.sqrt(s.sum()/(2.355*SM)**2))
            ax.errorbar(xs, ys, es, fmt='o-', ms=5, color=col, lw=1.2, label=lab)
        ax.axhline(0, color=GREY, lw=0.8)
        ax.set_xscale('symlog', linthresh=1); ax.set_xlabel('gas column [10$^{20}$ cm$^{-2}$]'); ax.set_ylabel(f'W{band} residual (MJy/sr)')
        ax.set_title(f'{cl}: W{band} vs gas column (beam-corrected errors)', fontsize=9, color=INK); ax.legend(fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig('wise_clouds_masked.png' if MASK_STARS else 'wise_clouds.png')
json.dump(res, open('wise_results_masked.json' if MASK_STARS else 'wise_results.json', 'w'), indent=1)
if MASK_STARS: print('masked fraction', {k: float(v.mean()) for k, v in SMASK.items()})
