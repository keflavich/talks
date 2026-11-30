"""IRS2E deep-dive (hfs_extreme_2026.html, planned X-ray slide): the Fe K line of W51 IRS2E (MOXC p1_367), 2026-11-30.

Public data: Chandra ACIS-I ObsIDs 2524 (53 ks) and 3711 (19 ks).  Spectra and responses from irs2e_chandra_extract.sh
(CIAO: dmextract, asphist, mkarf, mkacisrmf; 0.8" source circle, 3-6" background annulus minus the MOXC sources).
No sherpa/XSPEC was available, so the response folding and the fit statistic are done here:
  * W-stat (Poisson source + Poisson background, background profiled channel by channel, as XSPEC's wstat);
  * joint fit of both ObsIDs; the 3711 normalization is free relative to 2524 (the source varies);
  * L: 3-8 keV, power law (free index, absorbing the curvature of the absorption) + Gaussian line;
    G: 0.5-8 keV, absorbed power law + Gaussian.  The absorption is APPROXIMATE: sigma(E) = 2.4e-22 (E/keV)^-8/3 cm^2
       per H plus a neutral Fe K edge at 7.11 keV, tau = 1.2e-24 N_H (E/7.11)^-3 [check: rough, tens of percent];
    2L: 3-8 keV, power law + two unresolved lines fixed at 6.40 and 6.70 keV.
  * line energy free, then fixed at 6.40 keV (neutral Fe K-alpha), 6.70 keV (Fe XXV) and 6.97 keV (Fe XXVI), and no line;
    the profile of the statistic in E_line on a 0.01 keV grid.
Writes assets/hfs_builds/irs2e_chandra_fek_{light,dark}.png (counts/keV, both ObsIDs summed, with the folded model L).
usage: python -I irs2e_chandra_spectrum.py <dir with irs2e_<ob>_src.pi, irs2e_<ob>_bkg.pi, irs2e_<ob>.arf, irs2e_<ob>.rmf> [--fig-only]
  (the full run takes ~15 min, mostly the E_line profile; --fig-only does just the best fit L and the figure)

Result (2026-11-30): E_line 6.47 keV (68% 6.42-6.52, 90% 6.38-6.56), sigma ~190 eV, EW ~1.6 keV; 6.40 fixed dW +1.4,
6.70 fixed dW +11 (L) / +9 (G), no line dW +31 / +29; G gives N_H ~ 2.6e23 cm^-2 (approximate absorption).
"""
import sys, os
import numpy as np
from astropy.io import fits
from scipy.optimize import minimize
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

D = sys.argv[1]
FIGONLY = '--fig-only' in sys.argv[2:]
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds', 'irs2e_chandra_fek_{}.png')
OBS = (2524, 3711)
LINES = {'6.40': 6.40, '6.70': 6.70, '6.97': 6.97}


def load(ob):
    s = fits.open(os.path.join(D, f'irs2e_{ob}_src.pi'))[1]; b = fits.open(os.path.join(D, f'irs2e_{ob}_bkg.pi'))[1]
    a = fits.open(os.path.join(D, f'irs2e_{ob}.arf'))['SPECRESP'].data
    r = fits.open(os.path.join(D, f'irs2e_{ob}.rmf'))
    m = r['MATRIX'].data; eb = r['EBOUNDS'].data
    assert r['MATRIX'].header['TLMIN4'] == 1 and s.data['CHANNEL'][0] == 1
    R = np.zeros((len(m), len(eb)))
    for i, row in enumerate(m):
        k = 0
        for f0, n0 in zip(np.atleast_1d(row['F_CHAN']), np.atleast_1d(row['N_CHAN'])):
            R[i, f0 - 1:f0 - 1 + n0] = row['MATRIX'][k:k + n0]; k += n0
    elo, ehi = m['ENERG_LO'], m['ENERG_HI']
    assert np.allclose(a['ENERG_LO'], elo)
    rat = (b.header['BACKSCAL'] * b.header['EXPOSURE']) / (s.header['BACKSCAL'] * s.header['EXPOSURE'])
    return dict(S=s.data['COUNTS'].astype(float), B=b.data['COUNTS'].astype(float), t=s.header['EXPOSURE'], r=rat,
                A=a['SPECRESP'] * (ehi - elo), R=R, e=(elo + ehi) / 2, de=ehi - elo, cmin=eb['E_MIN'], cmax=eb['E_MAX'])


DAT = [load(ob) for ob in OBS]
for ob, d in zip(OBS, DAT):
    sel = (d['cmin'] >= 0.5) & (d['cmax'] <= 8)
    print(f'{ob}: {d["t"] / 1e3:.1f} ks, {d["S"][sel].sum():.0f} counts at 0.5-8 keV; background {d["B"][sel].sum():.0f} counts in '
          f'{d["r"]:.1f}x the area = {d["B"][sel].sum() / d["r"]:.1f} in the source circle; ARF(6.4 keV) '
          f'{np.interp(6.4, d["e"], d["A"] / d["de"]):.0f} cm2')


def wstat(mu, S, B, r):
    a = (1 + r) * mu - S - B
    f = (-a + np.sqrt(a * a + 4 * (1 + r) * B * mu)) / (2 * (1 + r))
    f = np.where(B == 0, np.maximum(0, S / (1 + r) - mu), f)
    ls, lb = mu + f, r * f
    return 2 * np.sum(ls + lb - np.where(S > 0, S * np.log(np.maximum(ls, 1e-300)), 0.)
                      - np.where(B > 0, B * np.log(np.maximum(lb, 1e-300)), 0.))


def sig_abs(e):
    return 2.4e-22 * e ** (-8 / 3) + np.where(e >= 7.11, 1.2e-24 * (e / 7.11) ** -3, 0.)


def gauss(e, El, sg, lK):
    sg = max(sg, 0.02)                                                    # below the ACIS resolution: unresolved
    return 10 ** lK * np.exp(-0.5 * ((e - El) / sg) ** 2) / (sg * np.sqrt(2 * np.pi))


# parameter vectors (photons cm^-2 s^-1 keV^-1, E in keV):
#   L : logN, Gamma, E, sigma, logK                G : logN, Gamma, logNH, E, sigma, logK
#   2L: logN, Gamma, logK640, logK670
def model(kind, p, e):
    if kind == 'L':
        return 10 ** p[0] * e ** -p[1], gauss(e, p[2], p[3], p[4])
    if kind == 'G':
        ab = np.exp(-10 ** p[2] * sig_abs(e)); return ab * 10 ** p[0] * e ** -p[1], ab * gauss(e, p[3], p[4], p[5])
    return 10 ** p[0] * e ** -p[1], gauss(e, 6.40, 0., p[2]) + gauss(e, 6.70, 0., p[3])


def folded(kind, p, d, sc=1.):
    c, l = model(kind, p, d['e'])
    return d['t'] * sc * ((c + l) * d['A']) @ d['R'], d['t'] * sc * (c * d['A']) @ d['R']


BAND = {'L': (3., 8.), 'G': (0.5, 8.), '2L': (3., 8.)}
IE = {'L': 2, 'G': 3}


def stat(kind, p, sc):
    lo, hi = BAND[kind]; tot = 0.
    for d, s in zip(DAT, (1., sc)):
        mu = folded(kind, p, d, s)[0]; sel = (d['cmin'] >= lo) & (d['cmax'] <= hi)
        tot += wstat(mu[sel], d['S'][sel], d['B'][sel], d['r'])
    return tot


def fit(kind, fixE=None, noline=False):
    x0 = {'L': [-3.5, 1., 6.4, .08, -5.2], 'G': [-3.5, 1., 23., 6.4, .08, -5.2], '2L': [-3.5, 1., -5.5, -5.5]}[kind] + [0.]

    def fix(q):
        p = list(q[:-1])
        if fixE is not None:
            p[IE[kind]] = fixE
        if noline:
            p[-1] = -20.
        return p

    def f(q):
        p = fix(q)
        if not -4 < p[1] < 6:
            return 1e30
        if kind in IE and not (0. <= p[IE[kind] + 1] <= 0.5 and 5.8 <= p[IE[kind]] <= 7.3):
            return 1e30
        if kind == 'G' and not 20 < p[2] < 25.5:
            return 1e30
        if kind == '2L' and max(p[2:]) > -3:
            return 1e30
        return stat(kind, p, np.exp(q[-1]))
    best = None
    for E0 in ([6.4, 6.7] if (fixE is None and kind in IE) else [None]):
        for g0 in (0., 1.5, 3.):
            q0 = np.array(x0, float); q0[1] = g0
            if E0 is not None:
                q0[IE[kind]] = E0
            r = minimize(f, q0, method='Nelder-Mead', options=dict(maxiter=40000, maxfev=40000, xatol=1e-5, fatol=1e-5))
            r = minimize(f, r.x, method='Nelder-Mead', options=dict(maxiter=40000, maxfev=40000, xatol=1e-6, fatol=1e-6))
            if best is None or r.fun < best.fun:
                best = r
    return best.fun, fix(best.x), np.exp(best.x[-1])


def ew(kind, p, El):
    e = np.linspace(El - 1.5, El + 1.5, 3001); c, l = model(kind, p, e)
    return np.trapezoid(l, e) / np.interp(El, e, c) * 1e3                # eV, against the observed continuum


res = {}
for kind, tag in (('L', 'L: 3-8 keV, power law + Gaussian'), ('G', 'G: 0.5-8 keV, approx. absorbed power law + Gaussian'))[:1 if FIGONLY else 2]:
    print('\n' + tag)
    i = IE[kind]
    C0, p0, sc0 = fit(kind); res[kind] = (C0, p0, sc0)
    names = ['logN', 'Gamma'] + (['logNH'] if kind == 'G' else []) + ['E', 'sigma', 'logK']
    lflux = 10 ** p0[-1] * (np.exp(-10 ** p0[2] * sig_abs(p0[i])) if kind == 'G' else 1.)
    print(f'  E free: W = {C0:.2f}; ' + ', '.join(f'{n} {v:.3f}' for n, v in zip(names, p0))
          + f'; 3711/2524 norm {sc0:.2f}; EW {ew(kind, p0, p0[i]):.0f} eV; observed line flux {lflux:.2e} ph/cm2/s')
    if FIGONLY:
        break
    for lab, E in LINES.items():
        C, p, sc = fit(kind, fixE=E)
        print(f'  E = {lab} keV fixed: W = {C:.2f} (dW {C - C0:+.2f}); sigma {p[i + 1] * 1e3:.0f} eV, EW {ew(kind, p, E):.0f} eV')
    C, p, sc = fit(kind, noline=True)
    print(f'  no line: W = {C:.2f} (dW {C - C0:+.2f})')
    grid = np.round(np.arange(6.20, 6.751, 0.01), 2); prof = np.array([fit(kind, fixE=E)[0] for E in grid]) - C0
    for lev, cl in ((1.0, '68%'), (2.71, '90%'), (4.0, '2 sigma')):
        ok = grid[prof <= lev]; print(f'  E_line {cl}: {ok.min():.2f}-{ok.max():.2f} keV')
    np.savetxt(os.path.join(D, f'irs2e_lineE_profile_{kind}.txt'), np.c_[grid, prof], header='E_line_keV dW', fmt='%.3f')

if not FIGONLY:
  print('\n2L: 3-8 keV, power law + unresolved lines at 6.40 and 6.70 keV')
  C2, p2, sc2 = fit('2L')
  print(f'  W = {C2:.2f} (dW vs L {C2 - res["L"][0]:+.2f}; one fewer free parameter); Gamma {p2[1]:.2f}; '
      f'EW 6.40 {ew("2L", [p2[0], p2[1], p2[2], -20.], 6.40):.0f} eV, 6.70 {ew("2L", [p2[0], p2[1], -20., p2[3]], 6.70):.0f} eV; '
      f'K(6.70)/K(6.40) = {10 ** (p2[3] - p2[2]):.2f}')

# ---- figure: counts / keV, ObsIDs summed, model L folded
C0, p0, sc0 = res['L']
d0 = DAT[0]
cmid = (d0['cmin'] + d0['cmax']) / 2
S = sum(d['S'] for d in DAT); Bs = sum(d['B'] / d['r'] for d in DAT)
mu = sum(folded('L', p0, d, s)[0] for d, s in zip(DAT, (1., sc0))); cont = sum(folded('L', p0, d, s)[1] for d, s in zip(DAT, (1., sc0)))
edges = np.arange(3.0, 8.01, 0.25)
idx = np.digitize(cmid, edges) - 1
nb = len(edges) - 1
cb = np.array([S[idx == k].sum() for k in range(nb)]); bb = np.array([Bs[idx == k].sum() for k in range(nb)])
w = np.diff(edges); x = (edges[:-1] + edges[1:]) / 2
fine = (cmid >= 3) & (cmid <= 8)
dch = d0['cmax'] - d0['cmin']
PAL = {'light': ('#fcfcfb', '#0b0b0b', '#52514e', '#2a78d6'), 'dark': ('#000000', '#f0efec', '#c3c2b7', '#3987e5')}
for mode, (bg, ink, ink2, acc) in PAL.items():
    fig, ax = plt.subplots(figsize=(7.2, 5.0), facecolor=bg); ax.set_facecolor(bg)
    err = np.sqrt(np.maximum(cb, 1)) / w
    ax.errorbar(x, (cb - bb) / w, xerr=w / 2, yerr=err, fmt='o', ms=6, color=ink, mfc=ink, elinewidth=1.4, capsize=0, zorder=3,
                label=f'Chandra ACIS-I, {sum(d["t"] for d in DAT) / 1e3:.0f} ks')
    ax.plot(cmid[fine], (mu / dch)[fine], color=acc, lw=2, zorder=2, label='fit: power law + Gaussian')
    ax.plot(cmid[fine], (cont / dch)[fine], color=acc, lw=1.4, ls='--', zorder=2, label='continuum alone')
    top = 1.32 * max(np.max((cb - bb) / w + err), np.max((mu / dch)[fine]))      # headroom: line labels sit above the data
    ax.set_ylim(min(0, ax.get_ylim()[0]), top)
    for lab, E in LINES.items():
        ax.axvline(E, color=ink2, lw=0.9, ls=':', zorder=1)
    ax.text(6.38, top * 0.98, '6.40\ncold Fe', color=ink2, fontsize=11, ha='right', va='top')
    ax.text(6.72, top * 0.98, '6.70\nFe XXV', color=ink2, fontsize=11, ha='left', va='top')
    ax.text(6.99, top * 0.80, '6.97\nFe XXVI', color=ink2, fontsize=11, ha='left', va='top')
    ax.set_xlim(3, 8)
    ax.set_xlabel('photon energy (keV)', color=ink, fontsize=13); ax.set_ylabel('counts per keV', color=ink, fontsize=13)
    ax.tick_params(colors=ink2, labelsize=11)
    for sp in ax.spines.values():
        sp.set_color(ink2)
    leg = ax.legend(loc='upper left', frameon=False, fontsize=11)
    for t in leg.get_texts():
        t.set_color(ink)
    fig.tight_layout(); p = OUT.format(mode); fig.savefig(p, dpi=150, facecolor=bg); plt.close(fig)
    print(f'wrote {os.path.relpath(p, ROOT)} ({os.path.getsize(p) / 1e3:.0f} kB)')
