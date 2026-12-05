"""Dimming vs gas column for DECaPS (two methods) and SPHEREx, against shifted-map null bands."""
import sys, json; sys.path.insert(0, '.')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter, map_coordinates
import analyze
from analyze import M, sample_map, AV_PER_NH, prep, foreground
from rc_fit import setup
from rc import AV_PER_ERZ
INK = '#333333'; C_HI = '#c0632a'; C_CO = '#2a6fb0'; GREY = '#9a9a9a'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': GREY, 'axes.labelcolor': INK, 'xtick.color': INK,
                     'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False})
rng = np.random.default_rng(8)
SHIFTS = [(rng.uniform(8, 16)/60, rng.uniform(0, 2*np.pi)) for _ in range(200)]
EDG = {'co': np.array([0.5, 2, 5, 10, 40])*1e20, 'hi': np.array([0.2, 0.5, 1.0, 1.5, 3])*1e20}
def gas(cl, l, b, kind, dl=0, db=0):
    hi = sample_map(cl, 'nhi', l - dl, b - db); h2 = sample_map(cl, 'nh2', l - dl, b - db)
    inm = np.isfinite(hi); hi = np.nan_to_num(hi); h2 = np.nan_to_num(h2)
    if kind == 'co': return 2*h2, inm, inm & (h2 == 0) & (hi < 0.2e20)
    return hi, inm & (h2 < 0.5e20), inm & (h2 == 0) & (hi < 0.2e20)
def profile(cl, l, b, y, kind):
    def prof(dl, db):
        x, inm, offm = gas(cl, l, b, kind, dl, db)
        ref = np.mean(y[offm]) if offm.sum() > 20 else np.nan
        out = []
        for i in range(len(EDG[kind]) - 1):
            s = inm & (x >= EDG[kind][i]) & (x < EDG[kind][i+1])
            out.append((np.mean(y[s]) - ref) if s.sum() >= 8 else np.nan)
        return np.array(out)
    real = prof(0, 0); nulls = np.array([prof(r*np.cos(t), r*np.sin(t)) for r, t in SHIFTS])
    x, inm, _ = gas(cl, l, b, kind)
    xc = [np.mean(x[inm & (x >= EDG[kind][i]) & (x < EDG[kind][i+1])]) for i in range(len(EDG[kind]) - 1)]
    return np.array(xc), real, nulls
def panel(ax, xc, real, nulls, col, lab, expect=None):
    med = np.nanmedian(nulls, 0); lo, hi = np.nanpercentile(nulls, [16, 84], 0); lo2, hi2 = np.nanpercentile(nulls, [2.5, 97.5], 0)
    ax.fill_between(xc/1e20, lo2 - med, hi2 - med, color=GREY, alpha=0.18, lw=0, label='shifted-map nulls, 95%')
    ax.fill_between(xc/1e20, lo - med, hi - med, color=GREY, alpha=0.35, lw=0, label='shifted-map nulls, 68%')
    ax.plot(xc/1e20, real - med, 'o-', color=col, ms=6, lw=1.6, label=lab)
    if expect is not None:
        ax.plot(xc/1e20, expect(xc), '--', color=INK, lw=1.2, label='Galactic dust-to-gas (expected)')
        ax.plot(xc/1e20, 0.2*expect(xc), ':', color=INK, lw=1.2, label='0.2 × Galactic')
    ax.axhline(0, color=GREY, lw=0.8); ax.set_xscale('log')
    z = (real - med)/np.maximum((hi - lo)/2, 1e-9)
    return z
FB = {'C1': 0.5, 'C2': 0.24}
def bright_mask(cl, l, b):
    g = np.genfromtxt(f'gaia_{cl}.csv', delimiter=',', names=True)
    bad = np.zeros(l.shape, bool)
    for gl, gb, gm in zip(g['l'], g['b'], g['phot_g_mean_mag']):
        r = (2.5 if gm < 7 else 1.5 if gm < 9 else 1.0)/60
        bad |= ((l - gl)*np.cos(np.deg2rad(gb)))**2 + (b - gb)**2 < r**2
    return ~bad
LT = np.array([0.55, 0.78, 0.92, 1.25, 1.65, 2.15, 3.6, 4.5, 5.0]); AT = np.array([1, 0.51, 0.39, 0.282, 0.175, 0.112, 0.063, 0.048, 0.045])
def tau_gal(lam): return np.exp(np.interp(np.log(lam), np.log(LT), np.log(AT))) * AV_PER_NH*1e20 / 1.086
fig, axes = plt.subplots(2, 4, figsize=(22, 9.5), dpi=140)
report = {}
for row, cl in enumerate(['C1', 'C2']):
    report[cl] = {}
    # (1) DECaPS per-star fits: A_V minus local foreground (front stars), stars likely behind
    P = prep(cl); F, _ = foreground(P); dav = P['av'] - F
    sel = (P['pb'] > 0.5) & (P['d'] > 5) & bright_mask(cl, P['l'], P['b'])
    for j, kind in enumerate(['co', 'hi']):
        xc, real, nulls = profile(cl, P['l'][sel], P['b'][sel], dav[sel], kind)
        pbm = np.mean(P['pb'][sel])
        z = panel(axes[row, 0], xc, real, nulls, C_CO if kind == 'co' else C_HI,
                  f'{"CO (2N_H2)" if kind == "co" else "HI-only"}: stars with P(behind)>0.5',
                  (lambda x, p=pbm: AV_PER_NH*x*p) if kind == 'co' else None)
        report[cl][f'decaps_fit_{kind}'] = dict(x=(xc/1e20).round(2).tolist(), dAV=(real - np.nanmedian(nulls, 0)).round(3).tolist(), z=np.round(z, 1).tolist())
    axes[row, 0].set_title(f'{cl}: DECaPS2 per-star A_V of background stars\n(minus local foreground from front stars)', fontsize=10, color=INK)
    axes[row, 0].set_ylabel('ΔA_V on − off (mag)'); axes[row, 0].set_xlabel('gas column (10$^{20}$ cm$^{-2}$)')
    # (2) DECaPS red clump far side
    S = setup(cl, verbose=False)
    rcf = S['pops']['RC'] & ~S['ref'] & np.isfinite(S['y']) & (S['W'] > S['Wpk']) & bright_mask(cl, S['l'], S['b'])
    for kind in ['co', 'hi']:
        xc, real, nulls = profile(cl, S['l'][rcf], S['b'][rcf], S['y'][rcf]*AV_PER_ERZ, kind)
        z = panel(axes[row, 1], xc, real, nulls, C_CO if kind == 'co' else C_HI,
                  f'{"CO (2N_H2)" if kind == "co" else "HI-only"}: far-side red clump',
                  (lambda x: AV_PER_NH*x*0.7) if kind == 'co' else None)
        report[cl][f'decaps_rc_{kind}'] = dict(x=(xc/1e20).round(2).tolist(), dAV=(real - np.nanmedian(nulls, 0)).round(3).tolist(), z=np.round(z, 1).tolist())
    axes[row, 1].set_title(f'{cl}: DECaPS2 far-side red clump colour excess (as A_V)', fontsize=10, color=INK)
    axes[row, 1].set_ylabel('ΔA_V on − off (mag)'); axes[row, 1].set_xlabel('gas column (10$^{20}$ cm$^{-2}$)')
    # (3,4) SPHEREx coadded fractional residual, short and long wavelengths
    Z = np.load(f'spherex_maps_{cl}.npz'); L2, B2 = np.meshgrid(Z['l'], Z['b'])
    from spherex import GSM
    def gas_sm(l, b, kind, dl=0, db=0):
        Lm, Bm = M[f'{cl}_l'], M[f'{cl}_b']
        ix = (np.mod(l - dl, 360) - Lm[0])/(Lm[1]-Lm[0]); iy = (b - db - Bm[0])/(Bm[1]-Bm[0])
        inm = (ix >= 0) & (iy >= 0) & (ix <= len(Lm)-1) & (iy <= len(Bm)-1)
        hi = map_coordinates(GSM[f'{cl}_nhi'], [iy, ix], order=1, cval=0.0); h2 = map_coordinates(GSM[f'{cl}_nh2'], [iy, ix], order=1, cval=0.0)
        if kind == 'co': return 2*h2, inm, inm & (h2 < 0.05e20) & (hi < 0.2e20)
        return hi, inm & (h2 < 0.5e20), inm & (h2 < 0.05e20) & (hi < 0.2e20)
    for j, (bands, lab, lamc) in enumerate([((0, 1), '0.75–1.6 μm', 1.1), ((2, 3), '1.6–5 μm', 2.6)]):
        img = np.nanmean([Z[f'band{k}'] for k in bands], 0).ravel(); l = L2.ravel(); b = B2.ravel(); g = np.isfinite(img) & bright_mask(cl, l, b)
        for kind in ['co', 'hi']:
            def prof(dl, db):
                x, inm, offm = gas_sm(l[g], b[g], kind, dl, db); y = -img[g]                    # decrement = -dI/I
                ref = np.mean(y[offm]) if offm.sum() > 20 else np.nan
                return np.array([(np.mean(y[inm & (x >= EDG[kind][i]) & (x < EDG[kind][i+1])]) - ref) if (inm & (x >= EDG[kind][i]) & (x < EDG[kind][i+1])).sum() >= 8 else np.nan for i in range(len(EDG[kind])-1)])
            real = prof(0, 0); nulls = np.array([prof(r*np.cos(t), r*np.sin(t)) for r, t in SHIFTS])
            x, inm, _ = gas_sm(l[g], b[g], kind); xc = np.array([np.mean(x[inm & (x >= EDG[kind][i]) & (x < EDG[kind][i+1])]) for i in range(len(EDG[kind])-1)])
            z = panel(axes[row, 2+j], xc, real, nulls, C_CO if kind == 'co' else C_HI, f'{"CO (2N_H2)" if kind == "co" else "HI-only"}',
                      (lambda x, lc=lamc: FB[cl]*tau_gal(lc)*x/1e20) if kind == 'co' else None)
            report[cl][f'spherex_{lab}_{kind}'] = dict(x=(xc/1e20).round(2).tolist(), dec=(real - np.nanmedian(nulls, 0)).round(4).tolist(), z=np.round(z, 1).tolist())
        axes[row, 2+j].set_title(f'{cl}: SPHEREx decrement of diffuse light, {lab}\n(coadd of all exposures in band)', fontsize=10, color=INK)
        axes[row, 2+j].set_ylabel('fractional decrement −ΔI/I (on − off)'); axes[row, 2+j].set_xlabel('gas column (10$^{20}$ cm$^{-2}$)')
    for ax in axes[row]:
        h, lab = ax.get_legend_handles_labels(); seen = {}
        for hh, ll in zip(h, lab): seen.setdefault(ll, hh)
        ax.legend(list(seen.values()), list(seen.keys()), fontsize=7, frameon=False, loc='upper left')
fig.text(0.01, 0.005, 'Bright Gaia stars masked (G<7: 2.5′, G<9: 1.5′, G<11: 1′), incl. a G=6.4 foreground star on the C1 northern CO clump. '
         'Bins: mean on-gas minus mean of gas-free pixels/stars; grey bands: same statistic for 200 shifted gas maps, centred on their median. Dashed: expected for Galactic A_V/N_H.', fontsize=9, color=INK)
fig.tight_layout(rect=[0, 0.02, 1, 1]); fig.savefig('dimming_profiles.png')
json.dump(report, open('dimming_profiles.json', 'w'), indent=1)
for cl in report:
    for k, v in report[cl].items(): print(cl, k, v)
