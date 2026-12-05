"""SPHEREx DR1/QR cutouts: gas-correlated surface brightness vs wavelength toward Noon+23 clouds."""
import sys, glob, json, os; sys.path.insert(0, '.')
import numpy as np, warnings; warnings.filterwarnings('ignore')
from astropy import log; log.setLevel('ERROR')
from astropy.io import fits; from astropy.wcs import WCS
from astropy.coordinates import SkyCoord; import astropy.units as u
from scipy.ndimage import map_coordinates, median_filter, gaussian_filter, binary_dilation
from analyze import M
M = {k: np.array(M[k]) for k in M.files}
from multiprocessing import Pool
SPX = '/tmp/claude-0/s/147542632975/scratchpad/spx/'
_r = np.random.default_rng(99); SHIFTS = [(_r.uniform(8, 14)/60, _r.uniform(0, 2*np.pi)) for _ in range(60)]
SIG_PX = 4.0                          # gaussian sigma in SPHEREx 6.15" px  (~58" FWHM)
MAPPIX = abs(M['C1_l'][1] - M['C1_l'][0])*3600
GSM = {}                              # smoothed gas maps, matched kernel
for cl in ['C1', 'C2']:
    for k in ['nhi', 'nh2']:
        s = SIG_PX*6.15/(abs(M[f'{cl}_l'][1]-M[f'{cl}_l'][0])*3600)
        GSM[f'{cl}_{k}'] = gaussian_filter(M[f'{cl}_{k}'], s, mode='constant')
def gas_at(cl, l, b, dl=0.0, db=0.0):
    Lm, Bm = M[f'{cl}_l'], M[f'{cl}_b']
    ix = (np.mod(l - dl, 360) - Lm[0])/(Lm[1]-Lm[0]); iy = (b - db - Bm[0])/(Bm[1]-Bm[0])
    inm = (ix >= 0) & (iy >= 0) & (ix <= len(Lm)-1) & (iy <= len(Bm)-1)
    hi = map_coordinates(GSM[f'{cl}_nhi'], [iy, ix], order=1, cval=0.0)
    h2 = map_coordinates(GSM[f'{cl}_nh2'], [iy, ix], order=1, cval=0.0)
    return hi, 2*h2, inm
def fit(y, x1, x2, sel):
    A = np.c_[x1[sel]/1e20, x2[sel]/1e20, np.ones(sel.sum())]
    return np.linalg.lstsq(A, y[sel], rcond=None)[0][:2]
def process(args):
    cl, f = args
    try:
        h = fits.open(f)
        img = h['IMAGE'].data.astype(float) - h['ZODI'].data.astype(float)
        flg = h['FLAGS'].data; var = h['VARIANCE'].data
        H = h['IMAGE'].header
        w = WCS(H); ww = WCS(H, fobj=h, key='W')
    except Exception as e:
        return None
    ny, nx = img.shape
    if nx < 150 or ny < 150: return None
    yy, xx = np.mgrid[0:ny, 0:nx]
    sky = w.pixel_to_world(xx.ravel(), yy.ravel()).galactic
    l = sky.l.deg.reshape(ny, nx); b = sky.b.deg.reshape(ny, nx)
    lam = ww.pixel_to_world_values(xx.ravel(), yy.ravel())[0].reshape(ny, nx)
    bad = ((flg & ~(1 << 21)) != 0) | ~np.isfinite(img) | ~np.isfinite(var)
    f0 = np.where(bad, np.nan, img)
    # star removal: median filter (~55"), then clip bright residuals and dilate
    tmp = np.where(bad, np.nanmedian(f0), f0)
    med = median_filter(tmp, size=9)
    resid = tmp - med; mad = 1.4826*np.median(np.abs(resid[~bad]))
    star = binary_dilation(resid > 5*mad, iterations=1) | bad
    s = np.where(star, np.nan, tmp)
    s2 = np.where(star, np.nanmedian(s), s)
    sm = median_filter(s2, size=9)
    bg = median_filter(sm, size=61)                            # ~6' background
    r = sm - bg
    good = ~star; rg = np.where(good, r, 0)
    y = gaussian_filter(rg, SIG_PX)/np.maximum(gaussian_filter(good.astype(float), SIG_PX), 1e-3)
    edge = np.zeros_like(good); edge[12:-12, 12:-12] = True
    use = edge & (gaussian_filter(good.astype(float), SIG_PX) > 0.5)
    x1, x2, inm = gas_at(cl, l, b)
    sel = use & inm
    if (x2[sel] > 0.5e20).sum() < 30 or (x1[sel] > 0.3e20).sum() < 200: return None
    k = fit(y, x1, x2, sel)
    # nulls
    nl = []
    for rr, th in SHIFTS:                      # SAME shifts for every exposure (sky noise is common)
        a1, a2, inm2 = gas_at(cl, l, b, rr*np.cos(th), rr*np.sin(th))
        ss = use & inm2
        if (a2[ss] > 0.5e20).sum() < 30 or (a1[ss] > 0.3e20).sum() < 200: nl.append([np.nan, np.nan]); continue
        nl.append(fit(y, a1, a2, ss))
    nl = np.array(nl)
    if np.isfinite(nl[:, 0]).sum() < 10: return None
    wgt = x2*sel; lam_c = np.sum(lam*wgt)/np.sum(wgt)
    wgt1 = x1*sel; lam_hi = np.sum(lam*wgt1)/np.sum(wgt1)
    return dict(file=os.path.basename(f), lam_h2=float(lam_c), lam_hi=float(lam_hi),
                k_hi=float(k[0]), null_hi=nl[:, 0].tolist(), k_h2=float(k[1]), null_h2=nl[:, 1].tolist(),
                level=float(np.nanmedian(f0)), level_clean=float(np.median(sm[sel])), zodi=float(np.nanmedian(h['ZODI'].data)), fstar=float(star.mean()))
if __name__ == '__main__':
    jobs = [(cl, f) for cl in ['C1', 'C2'] for f in sorted(glob.glob(f'{SPX}{cl}/*.fits'))]
    with Pool(4) as p:
        out = p.map(process, jobs, chunksize=4)
    res = {'C1': [], 'C2': []}
    for (cl, f), o in zip(jobs, out):
        if o: res[cl].append(o)
    json.dump(res, open('spherex_results.json', 'w'))
    print({k: len(v) for k, v in res.items()}, 'of', len(jobs))
