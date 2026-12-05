import sys, json; sys.path.insert(0, '.')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.stats import norm
import analyze, rc
from rc_fit import setup
from analyze import AV_PER_NH, DCL
INK = '#333333'; C_RC = '#2a6fb0'; C_SI = '#c0632a'; GREY = '#9a9a9a'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': GREY, 'axes.labelcolor': INK, 'xtick.color': INK,
                     'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False})
J = json.load(open('dist_profile.json')); Ds = np.round(np.arange(1.0, 12.01, 0.1), 2)
def amp_fit(s, e, P):
    g = np.isfinite(s) & np.isfinite(e) & (e > 0); w = 1/e[g]**2
    A = np.c_[P[g], np.ones(g.sum())]; M_ = A.T @ (A*w[:, None])
    if np.linalg.cond(M_) > 1e8: return np.nan, np.nan
    C = np.linalg.inv(M_)
    c = C @ (A.T @ (w*s[g])); return c[0], np.sqrt(C[0, 0])
fig, axes = plt.subplots(2, 2, figsize=(13, 9), dpi=150)
summary = {}
for row, cl in enumerate(['C1', 'C2']):
    S = setup(cl, verbose=False); P1 = analyze.prep(cl)
    fR, sW, MU = S['fRGB'], S['sW'], rc.MU_GC
    sel = (P1['d'] > 0.5) & (P1['d'] < 14)
    e_si = np.array([0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.3, 9.0, 9.8, 11, 14])
    sig_si = np.array([np.median(P1['sig'][sel & (P1['d'] >= e_si[i]) & (P1['d'] < e_si[i+1])]) for i in range(len(e_si)-1)])
    def P_rc(D, dc):
        muD = 5*np.log10(D*1000) - 5; s_true = np.sqrt(max(sW**2 - rc.SIG_RC**2, 0.05**2))
        return (1-fR)*norm.sf((muD - (5*np.log10(np.array(dc)*1000)-5))/rc.SIG_RC) + fR*norm.sf((muD - MU)/s_true)
    def P_si(D, dc): return norm.sf((np.log(D) - np.log(np.array(dc)))/sig_si)
    ax = axes[row, 0]
    for key, col, lab, off in [('SI_CO', C_SI, 'per-star fits (Part 1), 20% distances', -0.05), ('RC_CO', C_RC, 'red clump (Part 2), 8% distances', 0.05)]:
        dc = np.array(J[cl][key]['dc']); s = np.array(J[cl][key]['s'])*1e21; e = np.array(J[cl][key]['e'])*1e21
        ax.errorbar(dc+off, s, e, fmt='o', ms=5, color=col, lw=1.2, capsize=0, label=lab)
    # what a Galactic-dust cloud would look like (after removing the all-distance median), at the wind-model distance
    dcs = np.array(J[cl]['SI_CO']['dc']); P = P_si(DCL[cl], dcs)
    ax.plot(dcs, AV_PER_NH*1e21*(P - np.median(P)), '-', color=C_SI, lw=1.8, alpha=0.45, label=f'Galactic dust, cloud at {DCL[cl]} kpc (per-star sample)')
    P = P_si(2.0, dcs); ax.plot(dcs, AV_PER_NH*1e21*(P - np.median(P)), ':', color=C_SI, lw=1.8, alpha=0.8, label='Galactic dust, cloud at 2 kpc (per-star sample)')
    ax.axhline(0, color=GREY, lw=0.8); ax.axvline(DCL[cl], color=GREY, lw=0.8, ls='--')
    ax.set_ylim(-0.6, 0.6); ax.set_xlabel('stellar distance (kpc)'); ax.set_ylabel('d(ΔA_V)/d(2N_H2)  [mag per 10$^{21}$ cm$^{-2}$]')
    ax.set_title(f'{cl}: CO-correlated extinction vs stellar distance', fontsize=10, color=INK)
    ax.legend(fontsize=7.5, frameon=False, loc='lower right')
    # upper limit on a step at each D
    ax = axes[row, 1]; summary[cl] = {}
    for key, col, lab, Pf in [('SI_CO', C_SI, 'per-star fits', P_si), ('RC_CO', C_RC, 'red clump', P_rc)]:
        dc = J[cl][key]['dc']; s = np.array(J[cl][key]['s']); e = np.array(J[cl][key]['e'])
        a = np.array([amp_fit(s, e, Pf(D, dc)) for D in Ds]) / AV_PER_NH
        ax.plot(Ds, a[:, 0], '-', color=col, lw=1.5, label=f'{lab}: best-fit step')
        ax.fill_between(Ds, a[:, 0]-a[:, 1], a[:, 0]+a[:, 1], color=col, alpha=0.15, lw=0)
        ax.plot(Ds, a[:, 0]+2*a[:, 1], '--', color=col, lw=1, label=f'{lab}: 2σ upper limit')
        summary[cl][key] = {f'{D:.1f}': (round(a[i, 0], 2), round(a[i, 1], 2)) for i, D in enumerate(Ds) if abs(D*2 - round(D*2)) < 1e-6}
        # combined
    ax.axhline(1, color=INK, ls=':', lw=1); ax.text(Ds[0]+0.1, 1.04, 'Galactic (Bohlin+78)', fontsize=8, color=INK)
    ax.axhline(0, color=GREY, lw=0.8); ax.axvline(DCL[cl], color=GREY, lw=0.8, ls='--'); ax.text(DCL[cl], 1.9, ' wind model', fontsize=8, color=INK)
    ax.set_xlim(1, 12); ax.set_ylim(-1, 2); ax.set_xlabel('assumed distance of the CO-correlated step (kpc)'); ax.set_ylabel('step amplitude (× Galactic A_V/N_H)')
    ax.set_title(f'{cl}: allowed extinction step vs distance', fontsize=10, color=INK); ax.legend(fontsize=7.5, frameon=False, loc='upper right')
fig.tight_layout(); fig.savefig('dist_profile.png')
for cl in summary:
    for key in summary[cl]:
        print(cl, key, ' '.join(f'{D}:{v[0]:+.2f}±{v[1]:.2f}' for D, v in summary[cl][key].items()))
json.dump(summary, open('dist_limits.json', 'w'), indent=1)
