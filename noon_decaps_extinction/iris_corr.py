"""IRIS 100 um (4.3' beam) vs Noon+23 gas, with shifted-map nulls; expectation from the field's own I100/A_V."""
import sys, glob, json; sys.path.insert(0, '.')
import numpy as np
from astropy.io import fits; from astropy.wcs import WCS; from astropy.coordinates import SkyCoord, FK4; import astropy.units as u
from scipy.ndimage import gaussian_filter, map_coordinates
from analyze import M, AV_PER_NH
IR = '/tmp/claude-0/s/147542632975/scratchpad/iris/'
import os
BAND = os.environ.get('IRB','4'); FWHM = {'4':258.0,'3':240.0,'2':228.0}[BAND]; PIX = 45.0; CIB100 = {'4':0.8,'3':0.25,'2':0.05}[BAND]
rng = np.random.default_rng(5)
SHIFTS = [(rng.uniform(8, 16)/60, rng.uniform(0, 2*np.pi)) for _ in range(300)]
def iris(L, B):
    out = np.full(L.shape, np.nan); c = SkyCoord(L*u.deg, B*u.deg, frame='galactic').transform_to(FK4(equinox='B1950'))
    for f in sorted(glob.glob(IR + f'I11?B{BAND}H0.fits')):
        h = fits.getheader(f); w = WCS(h, naxis=2); d = fits.getdata(f).astype(float).squeeze()
        x, y = w.wcs_world2pix(c.ra.deg, c.dec.deg, 0)
        v = map_coordinates(d, [y, x], order=1, cval=np.nan)
        ok = np.isfinite(v) & (x > 3) & (y > 3) & (x < d.shape[1]-4) & (y < d.shape[0]-4) & (v > -5)
        out[ok & ~np.isfinite(out)] = v[ok & ~np.isfinite(out)]
    return out
def gas_grid(cl, key, L, B):
    ml, mb = M[f'{cl}_l'], M[f'{cl}_b']; g = np.nan_to_num(M[f'{cl}_{key}']); pix = abs(ml[1]-ml[0])*3600
    gs = gaussian_filter(g, FWHM/2.355/pix, mode='constant')
    fi = (L - ml[0])/(ml[1]-ml[0]); fj = (B - mb[0])/(mb[1]-mb[0])
    return map_coordinates(gs, [fj, fi], order=1, cval=0.0)     # gas outside the Noon map footprint = 0 (masked there anyway)
res = {}
for cl in ['C1', 'C2']:
    ml, mb = M[f'{cl}_l'], M[f'{cl}_b']; lc, bc = ml.mean(), mb.mean()
    n = int(1.4*3600/PIX); ax = (np.arange(n) - n/2)*PIX/3600
    L, B = np.meshgrid(lc - ax, bc + ax); I = iris(L, B)
    S = np.load(cl + '.npy'); far = (S['dist_3'] > 6) & np.isfinite(S['extinction_3']) & (S['chi2'] < 10)
    AVfg = float(np.median(S['extinction_3'][far]))
    Ifield = float(np.nanmedian(I)); k_exp = (Ifield - CIB100)/AVfg * AV_PER_NH*1e20   # MJy/sr per 1e20 cm^-2 for field-like dust
    def fit(dl, db):
        co = 2*gas_grid(cl, 'nh2', L - dl, B - db); hi = gas_grid(cl, 'nhi', L - dl, B - db)
        s = np.isfinite(I)
        if co[s].max() < 0.2e20: return np.nan, np.nan
        X = L[s]-lc; Y = B[s]-bc
        A = np.c_[np.ones(s.sum()), X, Y, X*X, Y*Y, X*Y, co[s]/1e20, hi[s]/1e20]
        c, *_ = np.linalg.lstsq(A, I[s], rcond=None); return c[6], c[7]
    k0 = np.array(fit(0, 0)); nl = np.array([fit(r*np.cos(t), r*np.sin(t)) for r, t in SHIFTS]); nl = nl[np.isfinite(nl[:, 0])]
    med = np.median(nl, 0); sd = 1.4826*np.median(np.abs(nl - med), 0)
    res[cl] = dict(k_co=k0[0]-med[0], k_co_err=sd[0], k_hi=k0[1]-med[1], k_hi_err=sd[1], k_expected_fielddust=k_exp, I_field=Ifield, AV_fg=AVfg,
                   ratio_co=(k0[0]-med[0])/k_exp, ratio_co_err=sd[0]/k_exp, ratio_hi=(k0[1]-med[1])/k_exp, ratio_hi_err=sd[1]/k_exp)
    print(cl, {k: round(v, 3) for k, v in res[cl].items()})
    np.savez(f'iris_{cl}_B{BAND}.npz', L=L, B=B, I=I)
json.dump(res, open(f'iris_results_B{BAND}.json', 'w'), indent=1)
