"""AKARI FIS (65/90/140/160 um, ~1' beams) vs Noon+23 gas: is there dust emission from the clouds?"""
import sys, glob, json; sys.path.insert(0, '.')
import numpy as np
from astropy.io import fits; from astropy.wcs import WCS; from astropy.coordinates import SkyCoord; import astropy.units as u
from scipy.ndimage import gaussian_filter, map_coordinates
from analyze import M, AV_PER_NH
AK = '/tmp/claude-0/s/147542632975/scratchpad/akari/'
BANDS = {'N60': (65, 63), 'WideS': (90, 78), 'WideL': (140, 88), 'N160': (160, 88)}   # um, beam FWHM arcsec
PIX = 15.0
rng = np.random.default_rng(5)
SHIFTS = [(rng.uniform(8, 16)/60, rng.uniform(0, 2*np.pi)) for _ in range(300)]
BRIGHT = {'C1': [(358.1251, -3.7747, 2.5)], 'C2': []}             # G=6.4 star; masked (arcmin)
def akari_on_grid(cl, band, L, B):
    out = np.full(L.shape, np.nan)
    c = SkyCoord(L*u.deg, B*u.deg, frame='galactic')
    for f in glob.glob(AK + f'*_{band}_fixstripe.fits'):
        h = fits.getheader(f); w = WCS(h); d = fits.getdata(f).astype(float)
        e = c.barycentricmeanecliptic; x, y = w.wcs_world2pix(e.lon.deg, e.lat.deg, 0)
        v = map_coordinates(d, [y, x], order=1, cval=np.nan)
        ok = np.isfinite(v) & (x > 5) & (y > 5) & (x < d.shape[1]-5) & (y < d.shape[0]-5)
        out[ok & ~np.isfinite(out)] = v[ok & ~np.isfinite(out)]
    return out
def gas_grid(cl, key, L, B, fwhm):
    ml, mb = M[f'{cl}_l'], M[f'{cl}_b']; g = M[f'{cl}_{key}']
    pix = abs(ml[1]-ml[0])*3600
    gs = gaussian_filter(g, fwhm/2.355/pix)
    fi = (L - ml[0])/(ml[1]-ml[0]); fj = (B - mb[0])/(mb[1]-mb[0])
    v = map_coordinates(gs, [fj, fi], order=1, cval=np.nan)
    inside = (fi > 3) & (fj > 3) & (fi < len(ml)-4) & (fj < len(mb)-4)
    return np.where(inside, v, np.nan)
res = {}
for cl in ['C1', 'C2']:
    ml, mb = M[f'{cl}_l'], M[f'{cl}_b']
    lc, bc = np.mod(ml.mean(), 360), mb.mean()
    n = int(0.9*3600/PIX); ax = (np.arange(n) - n/2)*PIX/3600
    L, B = np.meshgrid(lc - ax, bc + ax)                           # 0.9 deg field on 15" grid (l increasing to left)
    res[cl] = {}
    for band, (lam, fwhm) in BANDS.items():
        I = akari_on_grid(cl, band, L, B)
        for (gl, gb, r) in BRIGHT[cl]: I[((L-gl)*np.cos(np.deg2rad(gb)))**2 + (B-gb)**2 < (r/60)**2] = np.nan
        def fit(dl, db):
            co = 2*gas_grid(cl, 'nh2', L - dl, B - db, fwhm); hi = gas_grid(cl, 'nhi', L - dl, B - db, fwhm)
            s = np.isfinite(I) & np.isfinite(co) & np.isfinite(hi)
            if s.sum() < 200 or co[s].max() < 5e20: return np.nan, np.nan
            X = (L[s]-lc); Y = (B[s]-bc)
            A = np.c_[np.ones(s.sum()), X, Y, X*X, Y*Y, X*Y, co[s]/1e20, hi[s]/1e20]
            c, *_ = np.linalg.lstsq(A, I[s], rcond=None)
            return c[6], c[7]
        k0 = fit(0, 0); nl = np.array([fit(r*np.cos(t), r*np.sin(t)) for r, t in SHIFTS]); nl = nl[np.isfinite(nl[:, 0])]
        med = np.median(nl, 0); sd = 1.4826*np.median(np.abs(nl - med), 0)
        # empirical emissivity of the foreground (disk) dust in the same field: I per A_V, A_V_total ~ median DECaPS far-star A_V
        Ifield = np.nanmedian(I)
        res[cl][band] = dict(lam=lam, k_co=k0[0], k_co_err=sd[0], k_co_nullmed=med[0], k_hi=k0[1], k_hi_err=sd[1],
                             I_field_median=Ifield, n_null=len(nl))
        print(cl, band, f'k_CO = {k0[0]-med[0]:+.3f} ± {sd[0]:.3f}  k_HI = {k0[1]-med[1]:+.3f} ± {sd[1]:.3f} MJy/sr per 1e20 cm^-2 ; field median I = {Ifield:.1f} MJy/sr; nulls {len(nl)}')
    np.savez(f'akari_{cl}.npz', L=L, B=B, **{b: akari_on_grid(cl, b, L, B) for b in BANDS})
json.dump(res, open('akari_results.json', 'w'), indent=1, default=float)
