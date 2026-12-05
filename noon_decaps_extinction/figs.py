import sys; sys.path.insert(0,'.')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from analyze import *
from step import edges, boot_mean
from regress import offcorr
INK = '#333333'; C_CO = '#2a6fb0'; C_HI = '#c0632a'; GREY = '#9a9a9a'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': GREY, 'axes.labelcolor': INK,
                     'xtick.color': INK, 'ytick.color': INK, 'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(2, 3, figsize=(15, 9.2), dpi=150)
for row, cl in enumerate(['C1', 'C2']):
    P = prep(cl); F, _ = foreground(P); dav = P['av'] - F
    off = ~P['near_cloud']; y = offcorr(P, dav, off)
    NH = P['nhi'] + 2*P['nh2']
    L, B = M[f'{cl}_l'], M[f'{cl}_b']
    # (a) map of foreground-subtracted A_V of stars likely behind the cloud
    ax = axes[row, 0]
    far = (P['pb'] > 0.5) & (P['d'] > 5)
    pad = 0.08; l0, l1 = sorted([L[0], L[-1]]); b0, b1 = sorted([B[0], B[-1]])
    nb = 30
    H, xe, ye = np.histogram2d(P['l'][far], P['b'][far], bins=nb, range=[[l0-pad, l1+pad], [b0-pad, b1+pad]], weights=y[far])
    N, _, _ = np.histogram2d(P['l'][far], P['b'][far], bins=[xe, ye])
    im = ax.imshow((H/np.maximum(N, 1)).T, origin='lower', extent=[xe[0], xe[-1], ye[0], ye[-1]],
                   cmap='Greys', vmin=-0.15, vmax=0.35, aspect='auto')
    ax.contour(L, B, gaussian_filter(M[f'{cl}_nhi'], 2)/1e20, levels=[0.5, 1.0], colors=C_HI, linewidths=1)
    ax.contour(L, B, gaussian_filter(M[f'{cl}_nh2'], 1)/1e20, levels=[2, 6], colors=C_CO, linewidths=1.2)
    ax.set_xlim(xe[-1], xe[0]); ax.set_xlabel('Galactic longitude (deg)'); ax.set_ylabel('Galactic latitude (deg)')
    ax.set_title(f'{cl}: ΔA_V of stars with P(behind)>0.5\n(orange: N_HI 0.5,1e20; blue: N_H2 2,6e20)', fontsize=10, color=INK)
    plt.colorbar(im, ax=ax, label='ΔA_V (mag)', shrink=0.85)
    # (b) on - off vs distance, with expectations
    ax = axes[row, 1]
    dc = 0.5*(edges[1:] + edges[:-1])
    for g, col, lab in [(P['inmap'] & (P['nh2'] > 2e20), C_CO, 'CO clumps (N_H2>2e20)'),
                        (P['inmap'] & (P['nhi'] > 0.5e20) & (P['nh2'] == 0), C_HI, 'HI-only (N_HI>0.5e20)')]:
        mm, ee, ex = [], [], []
        for i in range(len(dc)):
            s = g & (P['d'] >= edges[i]) & (P['d'] < edges[i+1])
            m_, e_ = boot_mean(y[s]); mm.append(m_); ee.append(e_)
            ex.append(np.mean((NH * P['pb'])[s]) * AV_PER_NH if s.sum() > 10 else np.nan)
        mm, ee, ex = map(np.array, (mm, ee, ex))
        ok = dc > 4.5
        ax.errorbar(dc[ok], mm[ok], ee[ok], fmt='o', ms=5, color=col, lw=1.2, capsize=0, label=lab + ' (DECaPS2)')
        ax.plot(dc[ok], ex[ok], '-', color=col, lw=2, alpha=0.5, label='expected, Galactic A_V/N_H')
        ax.plot(dc[ok], 0.2*ex[ok], ':', color=col, lw=2, alpha=0.8, label='expected, 0.2 x Galactic')
    ax.axhline(0, color=GREY, lw=0.8); ax.axvline(P['D'], color=GREY, lw=0.8, ls='--')
    ax.text(P['D'], ax.get_ylim()[1]*0.95, f' cloud {P["D"]} kpc', color=INK, fontsize=9, va='top')
    ax.set_xlabel('stellar distance (kpc, posterior median)'); ax.set_ylabel('on-cloud − off-cloud ΔA_V (mag)')
    ax.set_title(f'{cl}: extinction excess vs distance', fontsize=10, color=INK)
    if row == 0: ax.legend(fontsize=7.5, frameon=False, loc='upper left')
    # (c) binned dAV vs N_H * P_behind
    ax = axes[row, 2]
    sel = P['inmap'] & (P['d'] > 5)
    x = (NH * P['pb'])[sel] / 1e20; yy = y[sel]
    xb = np.array([0, 0.05, 0.3, 0.6, 1, 2, 4, 8, 16, 30])
    for i in range(len(xb)-1):
        s = (x >= xb[i]) & (x < xb[i+1])
        if s.sum() < 15: continue
        m_, e_ = boot_mean(yy[s])
        ax.errorbar(np.mean(x[s]), m_, e_, fmt='o', ms=5, color=INK, lw=1.2, capsize=0)
        ax.text(np.mean(x[s]), m_ + e_ + 0.01, str(s.sum()), fontsize=7, color=GREY, ha='center')
    xx = np.linspace(0, 12, 50)
    ax.plot(xx, AV_PER_NH*xx*1e20, '-', color=C_CO, lw=2, alpha=0.5, label='Galactic (Bohlin+78)')
    ax.plot(xx, 0.2*AV_PER_NH*xx*1e20, ':', color=C_CO, lw=2, label='0.2 x Galactic')
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_xlabel('(N_HI + 2 N_H2) × P(behind)  [10$^{20}$ cm$^{-2}$]'); ax.set_ylabel('ΔA_V (mag), stars at d>5 kpc')
    ax.set_title(f'{cl}: extinction excess vs gas column', fontsize=10, color=INK)
    ax.set_xlim(-0.3, 12); ax.set_ylim(-0.2, 0.7)
    if row == 0: ax.legend(fontsize=8, frameon=False)
fig.tight_layout(); fig.savefig(sys.argv[1])
