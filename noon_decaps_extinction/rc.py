"""Red-clump / bulge-population differential reddening behind the Noon+23 clouds,
from the full DECaPS2 object catalogue (no per-star model fits).
W = z - R (r-z), R = A_z/E(r-z) = 1.27 (SFD11 DECam, R_V=3.1) is reddening-free,
so for red-clump stars W is a distance indicator and r-z measures reddening."""
import sys; sys.path.insert(0, '.')
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import norm
from scipy.optimize import curve_fit
from scipy.ndimage import binary_dilation, gaussian_filter
from analyze import M, sample_map, AV_PER_NH, DCL
W_DIR = '/tmp/claude-0/s/147542632975/scratchpad/work/'
R = 1.217 / 0.959
AV_PER_ERZ = 3.1 / 0.959          # A_V / E(r-z)
MU_GC = 5*np.log10(8200) - 5      # 14.57
SIG_RC = 0.17                     # RC intrinsic + photometric W scatter (mag) ~ 8% in distance

def cloud_masks(cl, l, b):
    L, B = M[f'{cl}_l'], M[f'{cl}_b']
    nhi = sample_map(cl, 'nhi', l, b); inmap = np.isfinite(nhi)
    mask = M[f'{cl}_nhi'] > 0
    mask = binary_dilation(gaussian_filter(mask.astype(float), 3) > 0.05, iterations=15)
    ii = np.clip(np.round((l - L[0]) / (L[1] - L[0])).astype(int), 0, len(L) - 1)
    jj = np.clip(np.round((b - B[0]) / (B[1] - B[0])).astype(int), 0, len(B) - 1)
    return inmap, inmap & mask[jj, ii]

def gauss_quad(x, a, mu, s, c0, c1, c2):
    return a*np.exp(-0.5*((x-mu)/s)**2) + c0 + c1*(x-14) + c2*(x-14)**2

def load(cl, verbose=True):
    s = np.load(W_DIR + cl + '_obj.npy')
    r, z = s['mean_mag_r'], s['mean_mag_z']
    ok = np.isfinite(r) & np.isfinite(z) & (s['fracflux_avg_r'] > 0.6) & (s['fracflux_avg_z'] > 0.6) \
         & (s['snr_avg_r'] > 10) & (s['snr_avg_z'] > 10)
    s = s[ok]; r, z = s['mean_mag_r'], s['mean_mag_z']
    c = r - z; W = z - R*c; l, b = s['glon'], s['glat']
    inmap, near = cloud_masks(cl, l, b)
    off = ~near
    # --- red clump in W (off-cloud, red giant colours)
    rg = off & (c > 1.1) & (c < 1.8) & (W > 12.8) & (W < 15.8)
    h, e = np.histogram(W[rg], bins=60, range=(12.8, 15.8)); x = 0.5*(e[1:]+e[:-1])
    p, _ = curve_fit(gauss_quad, x, h, p0=[h.max(), 14.3, 0.25, h.min(), 0, 0])
    Wpk, sW = p[1], abs(p[2])
    bg = gauss_quad(Wpk, 0, Wpk, 1, *p[3:]); fRGB = bg/(bg + p[0])   # contamination at peak
    # colour ridge vs W (off-cloud median), for each population
    def ridge(sel, lo, hi, dw=0.1):
        ed = np.arange(lo, hi+dw, dw); xc = 0.5*(ed[1:]+ed[:-1])
        med = np.array([np.median(c[sel & (W >= ed[k]) & (W < ed[k+1])]) if (sel & (W >= ed[k]) & (W < ed[k+1])).sum() > 30 else np.nan for k in range(len(xc))])
        g = np.isfinite(med); return np.interp(W, xc[g], med[g])
    pops = {}
    rc = (np.abs(W - Wpk) < 3*sW) & (c > 1.05) & (c < 1.9)
    rc_r = ridge(off & rc, Wpk-3*sW, Wpk+3*sW)
    rc &= np.abs(c - rc_r) < 0.3
    pops['RC'] = rc
    # bulge turn-off / subgiants: W 16.6-19.5, r-z>0.85 (drop the blue disk-dwarf plume)
    to = (W > 16.6) & (W < 19.5) & (c > 0.85) & (c < 1.6)
    to_r = ridge(off & to, 16.6, 19.5); to &= np.abs(c - to_r) < 0.35
    pops['TO'] = to
    # upper RGB (brighter than the clump)
    ug = (W > 11.0) & (W < Wpk - 3*sW) & (c > 1.2) & (c < 2.4)
    ug_r = ridge(off & ug, 11.0, Wpk - 3*sW, 0.2); ug &= np.abs(c - ug_r) < 0.35
    pops['UGB'] = ug
    dc = np.full(len(c), np.nan)
    for k, rr in [('RC', rc_r), ('TO', to_r), ('UGB', ug_r)]:
        dc[pops[k]] = (c - rr)[pops[k]]
    # distances for RC: mu = MU_GC + (W - Wpk)  (bulge RC peak placed at 8.2 kpc)
    mu = MU_GC + (W - Wpk)
    if verbose:
        print(f'{cl}: {len(s)} good stars; RC peak W={Wpk:.3f}, sigma_W={sW:.3f}, RGB contamination at peak {fRGB:.2f}; '
              + ', '.join(f'{k}={v.sum()}' for k, v in pops.items()) + f'; in-map={inmap.sum()}')
    return dict(l=l, b=b, c=c, W=W, dc=dc, pops=pops, inmap=inmap, off=off, Wpk=Wpk, sW=sW, fRGB=fRGB, mu=mu)

def foreground(S, K=20, near_cut=-0.10):
    """local foreground colour offset = median dc of K nearest near-side RC stars
    (W < Wpk + near_cut, i.e. d < ~7.8 kpc: in front of both clouds)"""
    ref = S['pops']['RC'] & (S['W'] < S['Wpk'] + near_cut)
    xy = np.c_[S['l']*np.cos(np.deg2rad(S['b'])), S['b']]
    t = cKDTree(xy[ref]); dist, idx = t.query(xy, k=K+1)
    vals = S['dc'][ref][idx]
    isref = np.zeros(len(xy), bool); isref[ref] = True
    selfm = isref[:, None] & (dist[:, :1] == 0)
    vals = np.where(selfm, vals[:, list(range(1, K+1)) + [K]][:, :K+1], vals)[:, :K]
    return np.median(vals, axis=1), ref, np.median(dist[:, K])*60

def pbehind(S, D):
    """P(behind cloud at distance D kpc). RC: from W, with RGB contamination;
    others: bulge fraction beyond D from the RC distance distribution."""
    muD = 5*np.log10(D*1000) - 5
    rc = S['pops']['RC']
    # bulge fraction beyond D: fraction of (deconvolved) RC W distribution beyond muD
    s_true = np.sqrt(max(S['sW']**2 - SIG_RC**2, 0.05**2))
    f_bulge = norm.sf((muD - MU_GC) / s_true)
    p = np.full(len(S['c']), f_bulge)
    prc = norm.sf((muD - S['mu']) / SIG_RC)
    p[rc] = (1 - S['fRGB'])*prc[rc] + S['fRGB']*f_bulge
    return p, f_bulge
