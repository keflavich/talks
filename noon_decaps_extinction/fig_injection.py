"""What Galactic dust would look like: observed maps vs the same data with 0.3x and 1x Galactic A_V/N_H injected."""
import sys; sys.path.insert(0, '.')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter, map_coordinates
from analyze import M, sample_map, AV_PER_NH, prep, foreground
from rc_fit import setup
from rc import AV_PER_ERZ
INK = '#333333'; C_HI = '#c0632a'; C_CO = '#1f5fa8'
plt.rcParams.update({'font.size': 10})
BOX = {'C1': (358.40, 357.90, -4.09, -3.58), 'C2': (357.80, 357.30, 5.31, 5.82)}
FB = {'C1': 0.5, 'C2': 0.24}
FRACS = [0.0, 0.3, 1.0]
rng = np.random.default_rng(11)
LT = np.array([0.55, 0.78, 0.92, 1.25, 1.65, 2.15]); AT = np.array([1, 0.51, 0.39, 0.282, 0.175, 0.112])
def tau_gal(lam): return np.exp(np.interp(np.log(lam), np.log(LT), np.log(AT))) * AV_PER_NH / 1.086   # per cm^-2
def bright_mask(cl, l, b):
    g = np.genfromtxt(f'gaia_{cl}.csv', delimiter=',', names=True); bad = np.zeros(l.shape, bool)
    for gl, gb, gm in zip(g['l'], g['b'], g['phot_g_mean_mag']):
        r = (2.5 if gm < 7 else 1.5 if gm < 9 else 1.0)/60
        bad |= ((l - gl)*np.cos(np.deg2rad(gb)))**2 + (b - gb)**2 < r**2
    return ~bad
def smap(l, b, v, box, pix=15.0, sig=2.0):
    l0, l1, b0, b1 = box; nx = int((l0-l1)*3600/pix); ny = int((b1-b0)*3600/pix)
    x = (l0 - l)*3600/pix; y = (b - b0)*3600/pix
    num, _, _ = np.histogram2d(y, x, bins=[ny, nx], range=[[0, ny], [0, nx]], weights=v)
    den, _, _ = np.histogram2d(y, x, bins=[ny, nx], range=[[0, ny], [0, nx]])
    return gaussian_filter(num, sig)/np.maximum(gaussian_filter(den, sig), 1e-9), gaussian_filter(den, sig)
def contours(ax, cl):
    L, B = M[f'{cl}_l'], M[f'{cl}_b']
    ax.contour(np.mod(L, 360), B, gaussian_filter(M[f'{cl}_nhi'], 3)/1e20, [0.5, 1.0], colors=C_HI, linewidths=0.9)
    ax.contour(np.mod(L, 360), B, gaussian_filter(M[f'{cl}_nh2'], 2)/1e20, [2, 6], colors=C_CO, linewidths=1.1)
for cl in ['C1', 'C2']:
    box = BOX[cl]; ext = list(box)
    fig, axes = plt.subplots(3, 3, figsize=(17, 16), dpi=130)
    # --- DECaPS per-star: A_V minus kNN foreground of front stars, stars with P(behind)>0.5
    P = prep(cl); NH = P['nhi'] + 2*P['nh2']
    dtrue = P['d']*np.exp(rng.normal(0, P['sig'])); behind = dtrue > P['D']
    sel = (P['pb'] > 0.5) & (P['d'] > 5) & bright_mask(cl, P['l'], P['b'])
    av0 = P['av'].copy()
    # --- RC far side
    S = setup(cl, verbose=False)
    rcs = S['pops']['RC'] & ~S['ref'] & np.isfinite(S['y']) & (S['W'] > S['Wpk']) & bright_mask(cl, S['l'], S['b'])
    rc_behind = (S['mu'] + rng.normal(0, 0.25, len(S['mu']))) > 5*np.log10(P['D']*1000) - 5
    # --- SPHEREx 0.75-1.6 um: mean of band0, band1
    Z = np.load(f'spherex_maps_{cl}.npz'); zl, zb = Z['l'], Z['b']
    sp = np.nanmean([Z['band0'], Z['band1']], 0)
    LL, BB = np.meshgrid(zl, zb)
    nh_sp = np.nan_to_num(sample_map(cl, 'nhi', LL, BB)) + 2*np.nan_to_num(sample_map(cl, 'nh2', LL, BB))
    nh_sp = gaussian_filter(nh_sp, 25/12/2.355)                    # SPHEREx map resolution
    smask = bright_mask(cl, LL, BB)
    for j, f in enumerate(FRACS):
        # DECaPS per-star
        P['av'] = av0 + f*AV_PER_NH*NH*behind
        F, _ = foreground(P); dav = (P['av'] - F)[sel]
        m, w = smap(P['l'][sel], P['b'][sel], dav, box); m[w < 0.3] = np.nan; m -= np.nanmedian(m)
        ax = axes[0, j]; im = ax.imshow(m, origin='lower', extent=ext, cmap='RdBu_r', vmin=-0.3, vmax=0.3)
        if j == 2: plt.colorbar(im, ax=ax, shrink=0.8, label='ΔA_V (mag)')
        ax.set_title(('OBSERVED' if f == 0 else f'observed + {f:g}× Galactic dust injected') + f'\nDECaPS2 A_V of stars behind − local foreground', fontsize=10)
        # RC
        y = S['y'] + f*AV_PER_NH*S['NH']/AV_PER_ERZ*rc_behind
        m, w = smap(S['l'][rcs], S['b'][rcs], (y*AV_PER_ERZ)[rcs], box, sig=2.5); m[w < 0.05] = np.nan; m -= np.nanmedian(m)
        ax = axes[1, j]; im = ax.imshow(m, origin='lower', extent=ext, cmap='RdBu_r', vmin=-0.3, vmax=0.3)
        if j == 2: plt.colorbar(im, ax=ax, shrink=0.8, label='ΔA_V (mag)')
        ax.set_title('DECaPS2 far-side red clump colour excess (as A_V)', fontsize=10)
        # SPHEREx
        img = sp - f*FB[cl]*(1 - np.exp(-0.5*(tau_gal(0.85) + tau_gal(1.35))*nh_sp))
        img = np.where(smask, img, np.nan); g = np.isfinite(img)
        sm = gaussian_filter(np.where(g, img, 0), 2.5)/np.maximum(gaussian_filter(g.astype(float), 2.5), 1e-3); sm[~g] = np.nan
        ax = axes[2, j]; im = ax.imshow(100*sm, origin='lower', extent=[zl[0], zl[-1], zb[0], zb[-1]], cmap='RdBu', vmin=-4, vmax=4)
        if j == 2: plt.colorbar(im, ax=ax, shrink=0.8, label='ΔI/I (%)  red = dimmer')
        ax.set_title('SPHEREx diffuse light, 0.75–1.6 μm (bright Gaia stars masked)', fontsize=10)
        for i in range(3):
            a = axes[i, j]; contours(a, cl); a.set_xlim(box[0], box[1]); a.set_ylim(box[2], box[3])
            a.set_xlabel('l (deg)'); a.set_ylabel('b (deg)')
    fig.suptitle(f'{cl}: what Galactic dust-to-gas would look like.  Left: real data.  Middle/right: the same data with dust injected at 0.3× and 1× Galactic A_V/N_H '
                 f'\n(N_H = N_HI + 2N_H2, X_CO = 2e20; DECaPS: only stars drawn behind the cloud at {P["D"]:.1f} kpc; SPHEREx: {FB[cl]:.2f} of bulge light behind)', fontsize=11, y=0.995)
    fig.text(0.01, 0.003, 'Red = more extinction / dimmer. Contours: N_HI = 0.5, 1×10$^{20}$ (orange); N_H2 = 2, 6×10$^{20}$ cm$^{-2}$ (blue). '
             'Injection is at catalogue level (A_V, colour excess) or map level (SPHEREx), so it skips the photometric refit and large-scale background filtering; it is mildly optimistic.', fontsize=9.5, color=INK)
    fig.tight_layout(rect=[0, 0.01, 1, 0.985]); fig.savefig(f'injection_{cl}.png'); print('wrote', cl)
