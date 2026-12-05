"""Figure: DECaPS2 background stars (d>=8 kpc) vs foreground, with Noon+23 gas contours."""
import sys, json; sys.path.insert(0, '.')
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter
from analyze import M, sample_map, AV_PER_NH
from rc_fit import setup
from rc import AV_PER_ERZ
INK = '#333333'; C_HI = '#ff9f45'; C_CO = '#3fa9f5'; GREY = '#9a9a9a'
plt.rcParams.update({'font.size': 10, 'axes.labelcolor': INK, 'xtick.color': INK, 'ytick.color': INK})
RD = '/tmp/claude-0/s/147542632975/scratchpad/render/'
ZOOM = {'C1': ((358.27, 358.03), (-3.99, -3.70)), 'C2': ((357.70, 357.46), (5.40, 5.66))}
BOX = {'C1': (358.40, 357.90, -4.09, -3.58), 'C2': (357.80, 357.30, 5.31, 5.82)}
def contours(ax, cl, lw=1.0, chi=C_HI, cco=C_CO):
    L, B = M[f'{cl}_l'], M[f'{cl}_b']
    ax.contour(np.mod(L, 360), B, gaussian_filter(M[f'{cl}_nhi'], 3)/1e20, [0.5, 1.0], colors=chi, linewidths=lw)
    ax.contour(np.mod(L, 360), B, gaussian_filter(M[f'{cl}_nh2'], 2)/1e20, [2, 6], colors=cco, linewidths=lw*1.2)
def render(s, box, pix=3.0, psf=1.1):
    l0, l1, b0, b1 = box; nx = int((l0-l1)*3600/pix); ny = int((b1-b0)*3600/pix)
    x = (l0 - s['glon'])*3600/pix; y = (s['glat'] - b0)*3600/pix
    img = np.zeros((3, ny, nx))
    for c, mk in enumerate(['mag_3', 'mag_2', 'mag_1']):          # R=i, G=r, B=g
        m = s[mk]; ok = np.isfinite(m) & (m > 0) & (m < 30)
        f = 10**(-0.4*(np.clip(m[ok], 16.5, 30) - 20))            # cap bright stars
        h, _, _ = np.histogram2d(y[ok], x[ok], bins=[ny, nx], range=[[0, ny], [0, nx]], weights=f)
        img[c] = gaussian_filter(h, psf)
    return img
def colour_render(s, box, pix=6.0, sig=3.5):
    """each star contributes unit weight split by its normalised g,r,i flux -> smoothed mean star colour"""
    l0, l1, b0, b1 = box; nx = int((l0-l1)*3600/pix); ny = int((b1-b0)*3600/pix)
    x = (l0 - s['glon'])*3600/pix; y = (s['glat'] - b0)*3600/pix
    F = np.array([10**(-0.4*(s[m]-20)) for m in ['mag_3', 'mag_2', 'mag_1']]); F /= F.sum(0)
    out = np.zeros((3, ny, nx))
    den, _, _ = np.histogram2d(y, x, bins=[ny, nx], range=[[0, ny], [0, nx]]); den = gaussian_filter(den, sig)
    for c in range(3):
        h, _, _ = np.histogram2d(y, x, bins=[ny, nx], range=[[0, ny], [0, nx]], weights=F[c]); out[c] = gaussian_filter(h, sig)/np.maximum(den, 1e-9)
    return out, den
def colour_rgb(c, ref, sat=12.0):
    med = np.array([np.median(ref[k]) for k in range(3)])
    x = c/med[:, None, None]; x /= x.mean(0, keepdims=True)          # equal-luminance, colour only
    rgb = 0.55 + sat*(x - 1)*0.5
    return np.clip(np.moveaxis(rgb, 0, -1), 0, 1)
def to_rgb(img, ref=None, Q=8, sat=2.5):
    # white-balance on the reference (all-star) median colour, asinh stretch, saturation boost
    if ref is None: ref = img
    norm = np.array([np.percentile(ref[c][ref[c] > 0], 97) for c in range(3)])
    x = img / norm[:, None, None]
    I = x.mean(0); f = np.arcsinh(Q*I)/np.maximum(Q*I, 1e-9)
    rgb = x*f
    mean = rgb.mean(0, keepdims=True); rgb = mean + sat*(rgb - mean)
    return np.clip(np.moveaxis(rgb, 0, -1), 0, 1)
def gaia_circles(ax, cl):
    G = np.genfromtxt(f'gaia_{cl}.csv', delimiter=',', names=True)
    for gl, gb, gm in zip(G['l'], G['b'], G['phot_g_mean_mag']):
        if gm < 9: ax.add_patch(plt.Circle((gl, gb), (2.5 if gm < 7 else 1.5)/60, fill=False, ec='k', lw=1, ls='--'))
def smap(l, b, v, box, pix=15.0, sig=2.0, w=None):
    l0, l1, b0, b1 = box; nx = int((l0-l1)*3600/pix); ny = int((b1-b0)*3600/pix)
    x = (l0 - l)*3600/pix; y = (b - b0)*3600/pix; w = np.ones_like(v) if w is None else w
    num, _, _ = np.histogram2d(y, x, bins=[ny, nx], range=[[0, ny], [0, nx]], weights=w*v)
    den, _, _ = np.histogram2d(y, x, bins=[ny, nx], range=[[0, ny], [0, nx]], weights=w)
    return gaussian_filter(num, sig)/np.maximum(gaussian_filter(den, sig), 1e-9), gaussian_filter(den, sig)
fig, axes = plt.subplots(2, 5, figsize=(26, 10.8), dpi=140)
for row, cl in enumerate(['C1', 'C2']):
    box = BOX[cl]; ext = [box[0], box[1], box[2], box[3]]
    s = np.genfromtxt(RD + cl + '.csv', delimiter=',', names=True)
    s = s[(s['chi2'] < 10) & np.isfinite(s['dist_3']) & np.isfinite(s['extinction_3'])
          & np.isfinite(s['mag_1']) & np.isfinite(s['mag_2']) & np.isfinite(s['mag_3']) & (s['mag_1'] < 30) & (s['mag_3'] < 30)]
    far = s[s['dist_3'] >= 8.0]; near = s[(s['dist_3'] >= 4.5) & (s['dist_3'] < 7.5)]
    allimg = render(s, box)
    for j, (sub, lab) in enumerate([(far, f'd ≥ 8 kpc ({len(far)} stars)'), (near, f'4.5 ≤ d < 7.5 kpc ({len(near)} stars)')]):
        ax = axes[row, j]; ax.set_facecolor('black')
        F = np.array([10**(-0.4*(sub[m]-20)) for m in ['mag_3', 'mag_2', 'mag_1']])
        Fa = np.array([10**(-0.4*(s[m]-20)) for m in ['mag_3', 'mag_2', 'mag_1']])
        med = np.median(Fa/Fa.sum(0), axis=1)                       # white point = median star of the whole field
        x = (F/F.sum(0))/med[:, None]; x /= x.mean(0)
        rgb = np.clip(0.6 + 1.6*(x - 1), 0, 1).T
        bright = np.clip((22.5 - sub['mag_2'])/5, 0.15, 1)
        z = (sub['glon'] < ZOOM[cl][0][0]) & (sub['glon'] > ZOOM[cl][0][1]) & (sub['glat'] > ZOOM[cl][1][0]) & (sub['glat'] < ZOOM[cl][1][1])
        ax.scatter(sub['glon'][z], sub['glat'][z], s=3 + 10*bright[z], c=rgb[z]*bright[z][:, None]**0.3, lw=0)
        contours(ax, cl, 1.3, 'white', '#00e5ff'); zl, zb = ZOOM[cl]; ax.set_xlim(zl[0], zl[1]); ax.set_ylim(zb[0], zb[1])
        ax.set_title(f'{cl}: DECaPS2 stars coloured by g/r/i, {lab}', fontsize=9.5, color=INK)
        ax.set_xlabel('l (deg)'); ax.set_ylabel('b (deg)')
    # equal-weight mean colour of far stars
    ax = axes[row, 2]
    gi_f, wgf = smap(far['glon'], far['glat'], far['mag_1'] - far['mag_3'], box)
    gi_n, wgn = smap(near['glon'], near['glat'], near['mag_1'] - near['mag_3'], box)
    dgi = (gi_f - gi_n) * 3.1/(3.237 - 1.595); dgi[(wgf < 0.3) | (wgn < 0.3)] = np.nan; dgi -= np.nanmedian(dgi)
    im = ax.imshow(dgi, origin='lower', extent=ext, cmap='RdBu_r', vmin=-0.4, vmax=0.4)
    plt.colorbar(im, ax=ax, shrink=0.8, label='Δ(g−i) far−near, as A_V (mag)')
    contours(ax, cl); gaia_circles(ax, cl); ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
    ax.set_title(f'{cl}: raw colour: ⟨g−i⟩(d ≥ 8 kpc) − ⟨g−i⟩(4.5–7.5 kpc)\n(equal weight per star, 70″ smoothing; no model fit)', fontsize=9.5, color=INK)
    ax.set_xlabel('l (deg)')
    # far-minus-near A_V map
    ax = axes[row, 3]
    mf, wf = smap(far['glon'], far['glat'], far['extinction_3'], box)
    mn, wn = smap(near['glon'], near['glat'], near['extinction_3'], box)
    diff = mf - mn
    diff[(wf < 0.3) | (wn < 0.3)] = np.nan; diff -= np.nanmedian(diff)
    im = ax.imshow(diff, origin='lower', extent=ext, cmap='RdBu_r', vmin=-0.25, vmax=0.25)
    contours(ax, cl, 0.9); gaia_circles(ax, cl); ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
    ax.set_title(f'{cl}: A_V(d≥8 kpc) − A_V(4.5–7.5 kpc), 70″ smoothing', fontsize=9.5, color=INK)
    plt.colorbar(im, ax=ax, shrink=0.8, label='ΔA_V (mag)'); ax.set_xlabel('l (deg)')
    # red clump far-side minus foreground colour, as A_V
    ax = axes[row, 4]
    S = setup(cl, verbose=False)
    rcf = S['pops']['RC'] & ~S['ref'] & np.isfinite(S['y']) & (S['W'] > S['Wpk'])     # far half of the clump
    mr, wr = smap(S['l'][rcf], S['b'][rcf], S['y'][rcf]*AV_PER_ERZ, box, sig=2.5)
    mr[wr < 0.05] = np.nan; mr -= np.nanmedian(mr)
    im = ax.imshow(mr, origin='lower', extent=ext, cmap='RdBu_r', vmin=-0.25, vmax=0.25)
    contours(ax, cl, 0.9); gaia_circles(ax, cl); ax.set_xlim(box[0], box[1]); ax.set_ylim(box[2], box[3])
    ax.set_title(f'{cl}: far-side red clump colour excess (as A_V), 88″ smoothing\n(foreground removed with near-side clump stars)', fontsize=9.5, color=INK)
    plt.colorbar(im, ax=ax, shrink=0.8, label='ΔA_V (mag)'); ax.set_xlabel('l (deg)')
fig.text(0.01, 0.005, 'Contours: N_HI = 0.5, 1×10$^{20}$ (orange; white on star panels), N_H2 = 2, 6×10$^{20}$ cm$^{-2}$ (blue; cyan on star panels), Noon+23 MeerKAT/APEX. '
         'Dashed circles: Gaia stars G<9 (a G=6.4 foreground star sits on C1\'s northern CO clump). Left panels: each star drawn as a dot coloured by its g/r/i fluxes (white point = median star in the field, saturation ×1.6; dot size scales with brightness).',
         fontsize=9, color=INK)
fig.tight_layout(rect=[0, 0.02, 1, 1]); fig.savefig(sys.argv[1])
