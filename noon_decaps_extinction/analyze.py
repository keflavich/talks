import numpy as np, sys
from scipy.spatial import cKDTree
from scipy.stats import norm
from scipy.ndimage import binary_dilation, gaussian_filter
W = '/tmp/claude-0/s/147542632975/scratchpad/work/'
M = np.load(W + 'maps.npz')
DCL = {'C1': 8.7, 'C2': 9.7}   # Noon+23 kinematic-model distances (kpc); 8.2 kpc alternative
AV_PER_NH = 3.1 / 5.8e21       # Bohlin+78, R_V=3.1 : 5.3e-22 mag cm^2

def sample_map(cl, key, l, b):
    m = M[f'{cl}_{key}']; L = M[f'{cl}_l']; B = M[f'{cl}_b']
    ix = np.round((l - L[0]) / (L[1] - L[0])).astype(int)
    iy = np.round((b - B[0]) / (B[1] - B[0])).astype(int)
    ok = (ix >= 0) & (ix < len(L)) & (iy >= 0) & (iy < len(B))
    out = np.full(l.shape, np.nan); out[ok] = m[iy[ok], ix[ok]]
    return out

def prep(cl, chi2max=10, D=None):
    D = D or DCL[cl]
    s = np.load(W + cl + '.npy')
    s = s[(s['chi2'] < chi2max) & np.isfinite(s['extinction_3']) & (s['dist_3'] > 0)]
    l, b = s['glon'], s['glat']
    d = s['dist_3']; sig = np.clip(np.log(s['dist_4'] / s['dist_2']) / 2, 0.03, None)
    pb = norm.sf((np.log(D) - np.log(d)) / sig)             # P(star behind cloud)
    nhi = sample_map(cl, 'nhi', l, b); nh2 = sample_map(cl, 'nh2', l, b)
    # cloud mask (dilated) to exclude from the off-cloud foreground reference
    mask = M[f'{cl}_nhi'] > 0
    mask = binary_dilation(gaussian_filter(mask.astype(float), 3) > 0.05, iterations=15)
    oncl = sample_map(cl, 'nhi', l, b) * 0 + 0
    ix_m = np.nan_to_num(sample_map(cl, 'nhi', l, b) * 0 + 1)  # 1 inside map footprint
    L = M[f'{cl}_l']; B = M[f'{cl}_b']
    inmap = ix_m > 0
    ii = np.clip(np.round((l - L[0]) / (L[1] - L[0])).astype(int), 0, len(L) - 1)
    jj = np.clip(np.round((b - B[0]) / (B[1] - B[0])).astype(int), 0, len(B) - 1)
    near_cloud = inmap & mask[jj, ii]
    return dict(s=s, l=l, b=b, d=d, sig=sig, pb=pb, av=s['extinction_3'],
                nhi=np.nan_to_num(nhi), nh2=np.nan_to_num(nh2), inmap=inmap,
                near_cloud=near_cloud, D=D)

def foreground(P, K=40, dmin=4.5):
    """Foreground A_V for every star: median A_V of the K nearest stars on the sky
    that lie beyond the Galactic dust layer (d>dmin) but confidently in FRONT of
    the cloud (P_behind<0.1). These see the full disk foreground, not the cloud."""
    ref = (P['d'] > dmin) & (P['pb'] < 0.1)
    xy = np.c_[P['l'] * np.cos(np.deg2rad(P['b'])), P['b']]
    t = cKDTree(xy[ref]); dist, idx = t.query(xy, k=K + 1)
    avr = P['av'][ref][idx]
    selfref = np.zeros(len(xy), bool); selfref[ref] = True
    # drop the star itself if it is a reference star
    avr = np.where(selfref[:, None] & (dist[:, :1] == 0), np.c_[avr[:, 1:], avr[:, -1:]], avr)
    return np.median(avr[:, :K], axis=1), np.median(dist[:, K]) * 60

def fit(x, y, w=None, nboot=300, rng=np.random.default_rng(1)):
    """least-squares slope through origin + offset, bootstrap errors"""
    A = np.c_[x, np.ones_like(x)]
    c = np.linalg.lstsq(A, y, rcond=None)[0]
    bs = []
    for _ in range(nboot):
        k = rng.integers(0, len(x), len(x)); bs.append(np.linalg.lstsq(A[k], y[k], rcond=None)[0])
    return c, np.std(bs, axis=0)
