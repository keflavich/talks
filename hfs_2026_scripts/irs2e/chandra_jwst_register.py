"""IRS2E deep-dive (hfs_extreme_2026.html, slide 12-irs2e-which-source): how good is the Chandra astrometry, and where is the
X-ray source of W51 IRS2E on the JWST (Gaia DR3) frame?  2026-12-01.
Public data only: Chandra ACIS-I ObsIDs 2524 + 3711 (archive evt2, processing N003, DS 8.4.5), JWST GO 6151 NIRCam F210M
(epoch 2025.34), Gaia DR3, MOXC (Townsley+ 2014, J/ApJS/213/1), Tang+ 2022 (ALMA CA1-CA3).

Inputs (made first):
  chandra_wavdetect_astrom.sh  -> <astrom>/wav/wav_{2524,3711,merged}.fits   (wavdetect 0.5-8 keV over the NIRCam field)
  chandra_jwst_catalog.py      -> <astrom>/jwst_f210m_cat.fits              (DAOStarFinder + NaN-core saturated stars)
  check_gaia_astrometry.py (rerun 2026-12-01): NIRCam F210M - Gaia DR3 = +20 / +14 mas (dRA*, dDec), rms 12 / 14 mas per
     star, 223 stars, error of the mean ~1 mas.
Steps:
 1. Each X-ray list (merged first, then 2524 and 3711 starting from the merged offset) against the NIRCam list.
    X-ray position error per axis = max(wavdetect error, sigma_PSF(theta) / sqrt(net counts)) (wavdetect reports zero
    errors for a few faint sources).  Counterpart = the NIRCam source inside r_s = 3.03 sigma (99% for a 2-D Gaussian;
    sigma = X-ray error (+) sigma_add, >= 0.10"; r_s clipped to 0.3-1.0") with the largest likelihood ratio
    exp(-r^2 / 2 sigma^2) / n(>= its F210M flux), n = local surface density (30" circle, footprint-corrected); saturated
    (NaN-core) stars count as brighter than any unsaturated source.  It is accepted if the chance of a source at least
    as bright at least as close, P = 1 - exp(-pi r^2 n), is < P_MAX (0.01; 0.003 and 0.03 as checks).  X-ray sources
    within 2" of another X-ray source, and within 3" of IRS2E, are not used.
    Offset = weighted mean of (NIRCam - Chandra), weights 1 / (sigma_X^2 + sigma_J^2 + sigma_add^2) per axis, sigma_add
    set so that chi2/dof = 1; 3-sigma (chi2_2 > 11.8) clipping, iterated; re-matched with the new offset 3 times.
    False matches: the same selection on the X-ray list shifted by 15" in 8 directions.
    Checks: hard (E_med > 3 keV, mostly W51 members) vs softer; saturated vs unsaturated counterparts; off-axis < 2' vs
    > 2'; shift + rotation about the pointing; 2524 vs 3711 from X-ray-X-ray matches.
 2. Chandra vs Gaia DR3 at the Chandra epoch (2002.46; each Gaia star moved with its own proper motion): the direct test
    of the CXC aspect solution.  Nearest Gaia star, accepted if P(chance within r) < 0.01 (r < 0.65").
 3. MOXC (merged 2524+3711, tied to 2MASS by Townsley+ 2014) vs NIRCam, as in 1 (ePos, a "1-sigma error circle", is
    used as the per-axis error [check]); and MOXC vs wavdetect (same events): the shift MOXC applied to the CXC frame.
 4. IRS2E: unbinned Poisson maximum-likelihood fit of the events within R = 1.2" of MOXC p1_367 (circular Gaussian PSF,
    common free width; flat background from a 3-6" annulus with other sources masked; L-BFGS-B with bounds).  Models:
      a  one source
      b  + MOXC p1_366 at its MOXC offset from p1_367 (0.64" at PA 8.5 deg; MOXC PosType "eye"), free counts
      c  + a second source, free position and counts
      d  + the HRMA PSF hook: 5% of the counts at 0.7" toward PA = 195 - ROLL_NOM = 47 deg (CXC psf_artifact caveat:
         ~0.6-0.8", ~5%, PA 195 - ROLL +-25 deg)
      e  b + d
    All models include MOXC p1_372 (1.97" NE, 48 counts) at its MOXC offset with its MOXC counts scaled by exposure.
    Errors: 200 bootstrap resamplings of the events (Poisson total).  Bands 0.5-8 keV (adopted) and 2-8 keV; Moffat
    (beta 2.5) as a PSF-shape check.  The one-source fitter on isolated bright near-axis sources vs wavdetect.
 5. Registered IRS2E = ML position + (NIRCam - Chandra) - (NIRCam - Gaia); offsets from CA1-CA3 (Tang+ 2022, ALMA epoch
    2015.83 [check]), the NIRCam stpsf position (19:23:40.1153 +14:31:05.728, Gaia frame, 2025.34) and MOXC p1_367.
    Adopted: merged events, model b.  Error = centroid (bootstrap) (+) registration (error of the mean or bootstrap,
    whichever is larger) (+) registration systematic (half-spread over P_MAX 0.003/0.01/0.03, the off-axis < 2' subset,
    and the route through MOXC) (+) NIRCam-Gaia (+) source-model systematic (half-spread of models a-e).
    (The reference positions are wavdetect positions, which carry the same PSF hook; models d/e therefore over-correct
    if anything, and are kept only inside the model spread.)
    Epochs: the registration absorbs the mean proper motion of the reference stars over 2002.46 -> 2025.34, so the result
    is an epoch-2025.34 position for a source that moves like them.  The ALMA comparison moves it back to 2015.83 with
    the IRS2 maser motion (Xu+ 2009: -2.49 E, -5.51 N mas/yr).
Writes (to <astrom>): register_results.txt (the printout), matches_<tag>.ecsv / .reg, gaia_matches_<tag>.ecsv,
  irs2e_fits.ecsv, register_offsets.png, irs2e_xray_fit.png.
usage: python -I chandra_jwst_register.py <astrom dir> <gaia tsv> <moxc field tsv>     (NBOOT=20 for a quick run)
"""
import warnings; warnings.filterwarnings('ignore')
import sys, os, time
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.table import Table
from astropy.coordinates import SkyCoord
from astropy.time import Time
import astropy.units as u
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.stats import ncx2
from matplotlib.path import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

AST, GAIA_TSV, MOXC_TSV = sys.argv[1:4]
D = '/Users/adam/work/w51/chandra/'
EVT = {2524: D + 'acisf02524N003_evt2.fits.gz', 3711: D + 'acisf03711N003_evt2.fits.gz'}
J210 = '/Users/adam/work/w51/jwst/jw06151-o001_t003_nircam_clear-f210m_i2d.fits'
JWG = np.array([0.020, 0.014])          # arcsec, NIRCam F210M - Gaia DR3 (check_gaia_astrometry.py, rerun 2026-12-01)
JWG_ERR = np.array([0.002, 0.002])      # error of the mean ~1 mas; 2 mas allowed for field-dependent residuals [check]
CA = {'CA1': SkyCoord('19h23m40.11825s +14d31m05.7697s'), 'CA2': SkyCoord('19h23m40.09887s +14d31m05.7533s'),
      'CA3': SkyCoord('19h23m40.09924s +14d31m05.6428s')}  # Tang+ 2022 table 1 (as in make_irs2e_ca1_zoom.py)
JW_FIT = SkyCoord('19h23m40.1153s +14d31m05.728s')        # NIRCam stpsf fit of IRS2E, Gaia frame, epoch 2025.34
PM_W51 = np.array([-2.49, -5.51]) * 1e-3                  # arcsec/yr (dRA*, dDec), IRS2 masers (Xu+ 2009)
EP_ALMA = 2015.83                                          # [check] as in make_irs2e_ca1_zoom.py
P_MAX, FLOOR, RMAX, RMIN = 0.01, 0.10, 1.0, 0.3
R_FIT, NBOOT = 1.2, int(os.environ.get('NBOOT', 200))
F_HOOK, R_HOOK = 0.05, 0.7
AU_PER_ARCSEC = 5400.
rng = np.random.default_rng(20261201)
LOG = []
T0 = time.time()


def out(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def sig_psf(th):
    """approximate Gaussian sigma of the ACIS-I PSF (arcsec) vs off-axis angle (arcmin): 50% EE radius ~0.42" on axis,
    growing roughly as theta^2; only used as a floor on the position errors"""
    return (0.42 + 0.04 * np.asarray(th) ** 2) / 1.177


# ---------------------------------------------------------------- frames
h0 = fits.getheader(EVT[2524], 1)
PNT = SkyCoord(h0['RA_PNT'], h0['DEC_PNT'], unit='deg')
PA_HOOK = np.radians(195. - h0['ROLL_NOM'])
PL = WCS(naxis=2); PL.wcs.ctype = ['RA---TAN', 'DEC--TAN']; PL.wcs.crval = [h0['RA_NOM'], h0['DEC_NOM']]
PL.wcs.crpix = [0, 0]; PL.wcs.cdelt = [-1 / 3600, 1 / 3600]


def plane(ra, dec):
    x, y = PL.wcs_world2pix(np.atleast_1d(ra), np.atleast_1d(dec), 0)
    return np.c_[-x, y]                     # (east, north) in arcsec on the tangent plane at the 2524 nominal pointing


def pl1(c):
    return plane(c.ra.deg, c.dec.deg)[0]


def sky(p):
    p = np.atleast_2d(p); ra, dec = PL.wcs_pix2world(-p[:, 0], p[:, 1], 0)
    return SkyCoord(ra, dec, unit='deg')


def evwcs(hd):
    ix = {hd[f'TTYPE{i}'].lower(): i for i in range(1, hd['TFIELDS'] + 1)}
    w = WCS(naxis=2)
    w.wcs.ctype = [hd[f'TCTYP{ix["x"]}'], hd[f'TCTYP{ix["y"]}']]
    w.wcs.crval = [hd[f'TCRVL{ix["x"]}'], hd[f'TCRVL{ix["y"]}']]
    w.wcs.crpix = [hd[f'TCRPX{ix["x"]}'], hd[f'TCRPX{ix["y"]}']]
    w.wcs.cdelt = [hd[f'TCDLT{ix["x"]}'], hd[f'TCDLT{ix["y"]}']]
    return w


EV, EPOCH, EXPO = {}, {}, {}
for ob, f in EVT.items():
    h = fits.open(f)[1]; e = h.data; hd = h.header
    ra, de = evwcs(hd).wcs_pix2world(e['x'], e['y'], 1)                # event x, y are FITS (1-based) sky pixels
    EV[ob] = dict(p=plane(ra, de), E=e['energy'] / 1e3)
    EPOCH[ob] = Time([hd['DATE-OBS'], hd['DATE-END']]).decimalyear.mean(); EXPO[ob] = hd['EXPOSURE'] / 1e3
EV['merged'] = dict(p=np.vstack([EV[2524]['p'], EV[3711]['p']]), E=np.concatenate([EV[2524]['E'], EV[3711]['E']]))
EXPO['merged'] = EXPO[2524] + EXPO[3711]
EPOCH['merged'] = (EPOCH[2524] * EXPO[2524] + EPOCH[3711] * EXPO[3711]) / EXPO['merged']
hj = fits.open(J210, memmap=True)
EP_JW = Time(hj[0].header['DATE-OBS']).decimalyear
DT = EP_JW - EPOCH['merged']
out(f'Chandra epochs: 2524 {EPOCH[2524]:.3f} ({EXPO[2524]:.1f} ks), 3711 {EPOCH[3711]:.3f} ({EXPO[3711]:.1f} ks); NIRCam '
    f'{EP_JW:.3f}; baseline {DT:.2f} yr; ROLL_NOM {h0["ROLL_NOM"]:.2f} -> PSF hook toward PA {np.degrees(PA_HOOK):.1f} deg')

# ---------------------------------------------------------------- MOXC field list
rows = [l.rstrip('\n').split('\t') for l in open(MOXC_TSV) if not l.startswith('#') and l.strip()]
hdr = [h.strip() for h in rows[0]]; data = [r for r in rows[3:] if len(r) == len(hdr)]
mx = {h: np.array([r[i].strip() for r in data]) for i, h in enumerate(hdr)}
MLAB = list(mx['Label'])
mp = plane(mx['RAJ2000'].astype(float), mx['DEJ2000'].astype(float)); mep = mx['ePos'].astype(float)
mnet = mx['Nct-t'].astype(float)
MOX = {l: mp[i] for i, l in enumerate(MLAB)}
p_irs = MOX['p1_367']
D366, D372 = MOX['p1_366'] - p_irs, MOX['p1_372'] - p_irs
N372 = mnet[MLAB.index('p1_372')]
MOXC_367 = sky(p_irs)[0]
out(f'MOXC: p1_367 (IRS2E) {MOXC_367.to_string("hmsdms", precision=4, sep=":")}; p1_366 at {D366[0]:+.3f} / {D366[1]:+.3f}" '
    f'(PA {np.degrees(np.arctan2(*D366)):.1f}); p1_372 at {np.hypot(*D372):.2f}" ({N372:.0f} counts)')

# ---------------------------------------------------------------- NIRCam catalog
jc = Table.read(os.path.join(AST, 'jwst_f210m_cat.fits'))
jp = plane(jc['ra'], jc['dec']); jsat = np.asarray(jc['sat']) == 1
jrank = np.where(jsat, 1e3 + np.nan_to_num(jc['f210']), np.nan_to_num(jc['f210'], nan=0))   # saturated stars rank first
jsig = np.where(jsat, 0.03, 0.01)                                                         # arcsec per axis
jtree = cKDTree(jp)
fpw = WCS(hj['SCI'].header); FOOT = Path(plane(*fpw.calc_footprint().T))
out(f'NIRCam F210M list: {len(jc)} sources, {jsat.sum()} saturated (NaN-core) stars')


def area_in_foot(c, R, n=6000):
    t = 2 * np.pi * rng.random(n)
    q = c + R * np.sqrt(rng.random(n))[:, None] * np.c_[np.cos(t), np.sin(t)]
    return np.pi * R * R * FOOT.contains_points(q).mean()


DENS = {}


def density_ge(c, ranks, key):
    """surface density (per arcsec^2) of NIRCam sources ranked >= each of `ranks`, within 30" of c"""
    if key not in DENS:
        idx = jtree.query_ball_point(c, 30.)
        DENS[key] = (np.sort(jrank[idx]), max(area_in_foot(c, 30.), 1.))
    s, a = DENS[key]
    return (len(s) - np.searchsorted(s, ranks, 'left')) / a


# ---------------------------------------------------------------- X-ray lists
def emed(evp, E, c, r=1.2):
    s = (np.hypot(*(evp - c).T) < r) & (E > 0.5) & (E < 8)
    return np.median(E[s]) if s.sum() else np.nan


XR = {}
for tag in (2524, 3711, 'merged'):
    t = Table.read(os.path.join(AST, 'wav', f'wav_{tag}.fits'), hdu=1)
    w = evwcs(fits.getheader(EVT[2524 if tag == 'merged' else tag], 1))
    ra, de = w.wcs_pix2world(t['X'], t['Y'], 1)
    chk = SkyCoord(ra, de, unit='deg').separation(SkyCoord(t['RA'], t['DEC'], unit='deg')).arcsec.max()
    assert chk < 0.005, chk                                     # wavdetect RA/DEC = event-file WCS of X, Y (1-based)
    p = plane(t['RA'], t['DEC'])
    th = SkyCoord(t['RA'], t['DEC'], unit='deg').separation(PNT).arcmin
    net = np.asarray(t['NET_COUNTS'])
    fl = sig_psf(th) / np.sqrt(np.maximum(net, 1))
    sx = np.maximum(np.asarray(t['X_ERR']) * 0.492, fl); sy = np.maximum(np.asarray(t['Y_ERR']) * 0.492, fl)
    d = np.hypot(*(p[:, None, :] - p[None, :, :]).transpose(2, 0, 1)); np.fill_diagonal(d, 99)
    em = np.array([emed(EV[tag]['p'], EV[tag]['E'], c) for c in p])
    XR[tag] = dict(p=p, sx=sx, sy=sy, th=th, nn=d.min(1), net=net, em=em, inf=FOOT.contains_points(p),
                   irs=np.hypot(*(p - p_irs).T), nfl=np.sum((np.asarray(t['X_ERR']) * 0.492 < fl) | (np.asarray(t['Y_ERR']) * 0.492 < fl)))
    out(f'wavdetect {tag}: {len(t)} sources, {XR[tag]["inf"].sum()} inside the NIRCam footprint; median error '
        f'{np.median(np.hypot(sx, sy) / np.sqrt(2)):.3f}" per axis ({XR[tag]["nfl"]} raised to the PSF/sqrt(N) floor)')


def wmean(d, s2):
    w = 1 / s2; m = (d * w).sum(0) / w.sum(0); return m, 1 / np.sqrt(w.sum(0))


def fit_offset(d, sX, sJ, clip=True, nboot=2000):
    """d: (N,2) reference - Chandra; sX: (N,2) per-axis X-ray errors; sJ: (N,) reference errors"""
    keep = np.ones(len(d), bool)

    def chi2(sa, kp):
        s2 = sX[kp] ** 2 + sJ[kp, None] ** 2 + sa ** 2
        m, _ = wmean(d[kp], s2); return np.sum((d[kp] - m) ** 2 / s2) / max(2 * kp.sum() - 2, 1)
    for _ in range(10):
        sa = 0.
        if keep.sum() > 2 and chi2(0., keep) > 1:
            lo, hi = 0., 2.
            for _ in range(60):
                mid = (lo + hi) / 2; lo, hi = (mid, hi) if chi2(mid, keep) > 1 else (lo, mid)
            sa = hi
        s2 = sX ** 2 + sJ[:, None] ** 2 + sa ** 2
        m, em = wmean(d[keep], s2[keep])
        k2 = np.sum((d - m) ** 2 / s2, 1)
        new = (k2 < 11.83) if clip else keep
        if (new == keep).all() or new.sum() < 3:
            break
        keep = new
    n = keep.sum(); rr = d[keep] - m
    bs = [wmean(d[keep][i], s2[keep][i])[0] for i in (rng.integers(0, n, n) for _ in range(nboot))] if n > 2 else [m]
    return dict(m=m, em=em, ebs=np.std(bs, 0), sa=sa, keep=keep, n=n, rms=np.sqrt(np.mean(rr ** 2, 0)),
                med=np.median(d[keep], 0), umean=d[keep].mean(0),
                uerr=d[keep].std(0, ddof=1) / np.sqrt(n) if n > 1 else np.full(2, np.nan), chi2_0=chi2(0., keep))


def match(X, off, sa, sel, shift=np.zeros(2), pmax=P_MAX, tag=''):
    rows = []
    for i in np.where(sel)[0]:
        c = X['p'][i] + off + shift
        sg = np.sqrt((X['sx'][i] ** 2 + X['sy'][i] ** 2) / 2 + max(sa, FLOOR) ** 2)
        rs = np.clip(3.03 * sg, RMIN, RMAX)
        idx = jtree.query_ball_point(c, rs)
        if not idx:
            continue
        idx = np.array(idx); r = np.hypot(*(jp[idx] - c).T)
        n = density_ge(c, jrank[idx], (tag, i, tuple(np.round(shift, 1))))
        lr = np.exp(-r ** 2 / (2 * sg * sg)) / n
        j = int(np.argmax(lr)); k = idx[j]
        pc = 1 - np.exp(-np.pi * max(r[j], 0.03) ** 2 * n[j])
        if pc < pmax:
            rows.append((i, k, pc, rs))
    return rows


def initial_offset(X, sel):
    bright = np.where(jrank > np.percentile(jrank[~jsat], 97))[0]
    bt = cKDTree(jp[bright]); pairs = []
    for i in np.where(sel)[0]:
        for k in bt.query_ball_point(X['p'][i], 2.0):
            pairs.append(jp[bright[k]] - X['p'][i])
    pairs = np.array(pairs); g = np.arange(-1.5, 1.501, 0.025); best = (0, None)
    for gx in g:
        for gy in g:
            n = np.sum(np.hypot(pairs[:, 0] - gx, pairs[:, 1] - gy) < 0.35)
            if n > best[0]:
                best = (n, np.array([gx, gy]))
    return best[1], best[0]


def fmt(m, e, unit=1e3, f='+.0f'):
    return f'{m[0] * unit:{f}} +- {e[0] * unit:.0f} / {m[1] * unit:{f}} +- {e[1] * unit:.0f}'


SHIFTS = 15. * np.array([[1, 0], [-1, 0], [0, 1], [0, -1], [.7071, .7071], [-.7071, .7071], [.7071, -.7071], [-.7071, -.7071]])


def register(tag, X, off0, pmax=P_MAX, tagkey=None, errJ=None):
    tagkey = tagkey or tag
    sel = X['inf'] & (X['nn'] > 2.0) & (X['irs'] > 3.0)
    off, sa = off0, FLOOR
    for it in range(4):
        rows = match(X, off, sa, sel, pmax=pmax, tag=tagkey)
        if len(rows) < 2:
            return None
        ii = np.array([r[0] for r in rows]); kk = np.array([r[1] for r in rows])
        d = jp[kk] - X['p'][ii]; sX = np.c_[X['sx'][ii], X['sy'][ii]]
        F = fit_offset(d, sX, jsig[kk] if errJ is None else errJ[kk])
        off, sa = F['m'], F['sa']
    fm = [len(match(X, off, sa, sel, s, pmax=pmax, tag=tagkey)) for s in SHIFTS]
    return dict(F=F, ii=ii, kk=kk, d=d, sX=sX, fm=np.mean(fm), nsel=sel.sum(), P=np.array([r[2] for r in rows]))


def report(tag, R, X, label):
    F, ii, kk, d, sX = R['F'], R['ii'], R['kk'], R['d'], R['sX']; k = F['keep']; sa = F['sa']
    out(f'{len(ii)} accepted matches (P_chance < {P_MAX}) of {R["nsel"]} usable X-ray sources; {F["n"]} kept after 3-sigma '
        f'clipping ({(~k).sum()} rejected); {np.sum(jsat[kk][k])} of the kept have saturated NIRCam cores; '
        f'{np.sum(X["em"][ii][k] > 3)} have E_med > 3 keV')
    out(f'  false matches (X-ray list shifted 15", 8 directions): {R["fm"]:.2f} accepted per trial '
        f'(expected contamination {R["fm"] / max(len(ii), 1) * 100:.0f}%)')
    out(f'  {label} (dRA*, dDec) = {fmt(F["m"], F["em"])} mas  (bootstrap error {F["ebs"][0] * 1e3:.0f} / {F["ebs"][1] * 1e3:.0f})')
    out(f'    unweighted mean {fmt(F["umean"], F["uerr"])} mas; median {F["med"][0] * 1e3:+.0f} / {F["med"][1] * 1e3:+.0f} mas')
    out(f'    rms of residuals {F["rms"][0] * 1e3:.0f} / {F["rms"][1] * 1e3:.0f} mas; median X-ray error '
        f'{np.median(sX[k], 0)[0] * 1e3:.0f} / {np.median(sX[k], 0)[1] * 1e3:.0f} mas; chi2/dof with no extra term '
        f'{F["chi2_0"]:.2f}; extra term sigma_add {sa * 1e3:.0f} mas per axis')
    for lab, s in (('hard E_med>3 keV', X['em'][ii] > 3), ('softer E_med<3 keV', X['em'][ii] <= 3),
                   ('unsaturated NIRCam', ~jsat[kk]), ('saturated NIRCam', jsat[kk]),
                   ("off-axis < 2'", X['th'][ii] < 2), ("off-axis > 2'", X['th'][ii] >= 2)):
        s = s & k
        if s.sum() >= 2:
            s2 = sX[s] ** 2 + jsig[kk][s, None] ** 2 + sa ** 2; m, e = wmean(d[s], s2)
            out(f'    {lab:20s} N={s.sum():3d}: {fmt(m, e)} mas')
    if k.sum() >= 4:
        q = X['p'][ii][k] - pl1(PNT)
        s2 = (sX[k] ** 2 + jsig[kk][k, None] ** 2 + sa ** 2)
        A = np.zeros((2 * k.sum(), 3)); b = np.r_[d[k][:, 0], d[k][:, 1]]; wv = np.r_[1 / s2[:, 0], 1 / s2[:, 1]]
        A[:k.sum(), 0] = 1; A[k.sum():, 1] = 1; A[:k.sum(), 2] = -q[:, 1]; A[k.sum():, 2] = q[:, 0]
        C = np.linalg.inv(A.T @ (A * wv[:, None])); par = C @ (A.T @ (b * wv))
        qi = p_irs - pl1(PNT)
        out(f'    shift + rotation: rotation {np.degrees(par[2]) * 60:+.1f} +- {np.degrees(np.sqrt(C[2, 2])) * 60:.1f} arcmin '
            f'(shift then {par[0] * 1e3:+.0f} / {par[1] * 1e3:+.0f}); effect of the rotation at IRS2E ({np.hypot(*qi) / 60:.2f}\' '
            f'from the pointing) {abs(par[2]) * np.hypot(*qi) * 1e3:.1f} mas')


RES, MT = {}, {}
for tag in ('merged', 2524, 3711):
    X = XR[tag]
    if tag == 'merged':
        sel = X['inf'] & (X['nn'] > 2.0) & (X['irs'] > 3.0)
        off0, n0 = initial_offset(X, sel)
        out(f'\n=== NIRCam vs Chandra {tag}: grid-search start {off0[0]:+.3f} / {off0[1]:+.3f}" ({n0} pairs within 0.35")')
    else:
        off0 = RES['merged']['F']['m']
        out(f'\n=== NIRCam vs Chandra {tag}: start from the merged offset')
    R = register(tag, X, off0)
    if R is None:
        out('  fewer than 2 matches'); continue
    RES[tag] = R
    report(tag, R, X, 'NIRCam - Chandra')
    if tag == 'merged':
        for pm in (0.003, 0.03):
            R2 = register(tag, X, R['F']['m'], pmax=pm)
            out(f'    P_MAX = {pm}: {len(R2["ii"])} matches, {R2["F"]["n"]} kept, {R2["fm"]:.2f} false per trial: '
                f'{fmt(R2["F"]["m"], R2["F"]["em"])} mas, rms {R2["F"]["rms"][0] * 1e3:.0f} / {R2["F"]["rms"][1] * 1e3:.0f}')
            RES[f'merged_P{pm}'] = R2
    F = R['F']; ii, kk, d, sX = R['ii'], R['kk'], R['d'], R['sX']
    MT[tag] = Table({'x_ra': sky(X['p'][ii]).ra.deg, 'x_dec': sky(X['p'][ii]).dec.deg, 'x_err_ra': sX[:, 0], 'x_err_dec': sX[:, 1],
                     'net': X['net'][ii], 'emed': X['em'][ii], 'theta': X['th'][ii], 'j_ra': jc['ra'][kk], 'j_dec': jc['dec'][kk],
                     'j_f210': jc['f210'][kk], 'j_f182': jc['f182'][kk], 'j_sat': jc['sat'][kk], 'p_chance': R['P'],
                     'dra': d[:, 0], 'ddec': d[:, 1], 'kept': F['keep']})
    MT[tag].meta['comment'] = 'dra, ddec = NIRCam - Chandra (arcsec, dRA*cos(dec), dDec), tangent plane at the 2524 pointing'
    MT[tag].write(os.path.join(AST, f'matches_{tag}.ecsv'), overwrite=True)
    with open(os.path.join(AST, f'matches_{tag}.reg'), 'w') as fh:
        fh.write('# Region file format: DS9\nfk5\n')
        for r in MT[tag]:
            col = 'green' if r['kept'] else 'red'
            fh.write(f'circle({r["x_ra"]:.7f},{r["x_dec"]:.7f},0.5") # color={col} text={{X {r["net"]:.0f}ct}}\n')
            fh.write(f'point({r["j_ra"]:.7f},{r["j_dec"]:.7f}) # point=x color={col}\n')

# CXC frame error implied by the NIRCam registration, for reference stars moving with W51 (maser PM) or with the Gaia field
Fm = RES['merged']['F']
for lab, pm in (('W51 (maser PM)', PM_W51), ('Gaia field median (-1.8, -4.7 mas/yr)', np.array([-1.8, -4.7]) * 1e-3)):
    eC = pm * DT + JWG - Fm['m']
    out(f'  => CXC frame error at {EPOCH["merged"]:.2f} (Chandra - true), if the reference stars move like {lab}: '
        f'{fmt(eC, Fm["em"])} mas, |e| = {np.hypot(*eC) * 1e3:.0f} mas')

# 2524 vs 3711 directly (X-ray - X-ray)
A_, B_ = XR[2524], XR[3711]
tb = cKDTree(A_['p']); dd, jj = tb.query(B_['p'])
s = (dd < 1.0) & (B_['nn'] > 3) & (A_['nn'][jj] > 3) & (B_['net'] > 4) & (B_['irs'] > 3)
if s.sum() >= 3:
    d = A_['p'][jj[s]] - B_['p'][s]; sX = np.hypot(np.c_[A_['sx'][jj[s]], A_['sy'][jj[s]]], np.c_[B_['sx'][s], B_['sy'][s]])
    F = fit_offset(d, sX, np.zeros(s.sum()))
    RES['x2524m3711'] = F
    out(f'\n=== 2524 - 3711 from {s.sum()} common X-ray sources ({F["n"]} kept): {fmt(F["m"], F["em"])} mas; rms '
        f'{F["rms"][0] * 1e3:.0f} / {F["rms"][1] * 1e3:.0f}; sigma_add {F["sa"] * 1e3:.0f}')
    if 2524 in RES and 3711 in RES:
        dd_ = RES[3711]['F']['m'] - RES[2524]['F']['m']
        out(f'    vs (NIRCam-3711) - (NIRCam-2524) = {fmt(dd_, np.hypot(RES[3711]["F"]["em"], RES[2524]["F"]["em"]))} mas')

# ---------------------------------------------------------------- Gaia at the Chandra epoch
rows = [l.rstrip('\n').split('\t') for l in open(GAIA_TSV) if not l.startswith('#') and l.strip()]
hdr = [h.strip() for h in rows[0]]; data = [r for r in rows[3:] if len(r) == len(hdr)]; col = {h: i for i, h in enumerate(hdr)}
g = {k: np.array([float(r[col[k]]) if r[col[k]].strip() else np.nan for r in data]) for k in
     ('RA_ICRS', 'DE_ICRS', 'e_RA_ICRS', 'e_DE_ICRS', 'pmRA', 'pmDE', 'e_pmRA', 'e_pmDE', 'Gmag', 'RUWE')}
gok = np.isfinite(g['pmRA']) & (g['RUWE'] < 1.4)
gcen = plane(290.9165, 14.5135)[0]; ngal = gok.sum() / (np.pi * 180. ** 2)
out(f'\n=== Chandra vs Gaia DR3 moved to the Chandra epoch: {gok.sum()} Gaia stars (5/6-p, RUWE < 1.4) in the 180" cone, '
    f'{ngal * 3600:.1f} per arcmin^2; accepted if P(chance) < 0.01, i.e. r < {np.sqrt(0.01 / np.pi / ngal):.2f}"')
for tag in ('merged', 2524, 3711):
    X = XR[tag]; dt = EPOCH[tag] - 2016.0
    gc = SkyCoord(g['RA_ICRS'][gok] * u.deg, g['DE_ICRS'][gok] * u.deg).spherical_offsets_by(
        g['pmRA'][gok] * dt * u.mas, g['pmDE'][gok] * dt * u.mas)
    gp = plane(gc.ra.deg, gc.dec.deg)
    gs = np.hypot(np.hypot(g['e_RA_ICRS'][gok], g['e_pmRA'][gok] * abs(dt)), np.hypot(g['e_DE_ICRS'][gok], g['e_pmDE'][gok] * abs(dt))) * 1e-3 / np.sqrt(2)
    gt = cKDTree(gp)
    sel = (X['nn'] > 2.0) & (X['irs'] > 3.0) & (np.hypot(*(X['p'] - gcen).T) < 175)
    dd, kk = gt.query(X['p'])
    acc = sel & (1 - np.exp(-np.pi * dd ** 2 * ngal) < 0.01)
    ii, kk = np.where(acc)[0], kk[acc]
    nfalse = []
    for sh in SHIFTS:
        d2, _ = gt.query(X['p'][sel] + sh); nfalse.append(np.sum(1 - np.exp(-np.pi * d2 ** 2 * ngal) < 0.01))
    if len(ii) < 2:
        out(f'{tag}: {len(ii)} Gaia matches'); continue
    d = gp[kk] - X['p'][ii]; sX = np.c_[X['sx'][ii], X['sy'][ii]]
    F = fit_offset(d, sX, gs[kk])
    RES[tag]['G'] = F
    pmm = np.c_[g['pmRA'][gok][kk], g['pmDE'][gok][kk]][F['keep']]
    out(f'{tag}: {sel.sum()} usable X-ray sources, {len(ii)} Gaia pairs, {F["n"]} kept; false (shifted lists) '
        f'{np.mean(nfalse):.2f} per trial: Gaia({EPOCH[tag]:.2f}) - Chandra = {fmt(F["m"], F["em"])} mas (bootstrap '
        f'{F["ebs"][0] * 1e3:.0f} / {F["ebs"][1] * 1e3:.0f}); rms {F["rms"][0] * 1e3:.0f} / {F["rms"][1] * 1e3:.0f}; '
        f'sigma_add {F["sa"] * 1e3:.0f}; |offset| {np.hypot(*F["m"]) * 1e3:.0f} mas')
    out(f'    their mean Gaia PM {pmm.mean(0)[0]:+.2f} / {pmm.mean(0)[1]:+.2f} mas/yr')
    gtab = Table({'gaia_G': g['Gmag'][gok][kk], 'ruwe': g['RUWE'][gok][kk], 'pmra': g['pmRA'][gok][kk], 'pmde': g['pmDE'][gok][kk],
                  'x_net': X['net'][ii], 'x_emed': X['em'][ii], 'x_theta': X['th'][ii], 'x_err_ra': sX[:, 0], 'x_err_dec': sX[:, 1],
                  'sep': np.hypot(*d.T), 'dra': d[:, 0], 'ddec': d[:, 1], 'kept': F['keep'], 'in_nircam': X['inf'][ii]})
    gtab.write(os.path.join(AST, f'gaia_matches_{tag}.ecsv'), overwrite=True)
    if tag == 'merged':
        for r in gtab:
            out(f'      G {r["gaia_G"]:5.1f}  X {r["x_net"]:5.1f} ct  E_med {r["x_emed"]:.1f}  theta {r["x_theta"]:.1f}\'  '
                f'err {r["x_err_ra"] * 1e3:.0f}/{r["x_err_dec"] * 1e3:.0f}  Gaia-X {r["dra"] * 1e3:+5.0f} / {r["ddec"] * 1e3:+5.0f} mas'
                f'{"" if r["kept"] else "  (clipped)"}{"  [in NIRCam field]" if r["in_nircam"] else ""}')
    eC_nircam = PM_W51 * (EP_JW - EPOCH[tag]) + JWG - RES[tag]['F']['m']
    dd_ = F['m'] + eC_nircam
    out(f'    compare: NIRCam registration predicts Gaia - Chandra = {fmt(-eC_nircam, RES[tag]["F"]["em"])} mas (W51 PM); '
        f'difference {dd_[0] * 1e3:+.0f} / {dd_[1] * 1e3:+.0f} mas = {dd_[0] / np.hypot(F["em"][0], RES[tag]["F"]["em"][0]):+.1f} / '
        f'{dd_[1] / np.hypot(F["em"][1], RES[tag]["F"]["em"][1]):+.1f} sigma')

# ---------------------------------------------------------------- MOXC vs NIRCam, MOXC vs wavdetect
mnn = np.hypot(*(mp[:, None, :] - mp[None, :, :]).transpose(2, 0, 1)); np.fill_diagonal(mnn, 99)
MX = dict(p=mp, sx=mep, sy=mep, nn=mnn.min(1), inf=FOOT.contains_points(mp), irs=np.hypot(*(mp - p_irs).T),
          em=mx['E-t'].astype(float), th=mx['theta'].astype(float), net=mnet)
out(f'\n=== MOXC vs NIRCam ({MX["inf"].sum()} MOXC sources in the NIRCam footprint)')
R = register('moxc', MX, RES['merged']['F']['m'])
RES['moxc'] = R
report('moxc', R, MX, 'NIRCam - MOXC')
out('    (ePos, the MOXC "1-sigma error circle", used as the per-axis error [check])')
X = XR['merged']; tb = cKDTree(mp); dd, jj = tb.query(X['p'])
s = (dd < 0.5) & (X['nn'] > 3) & (MX['nn'][jj] > 3) & (X['net'] > 10) & (X['irs'] > 3)
d = mp[jj[s]] - X['p'][s]; sX = np.hypot(np.c_[X['sx'][s], X['sy'][s]], np.c_[mep[jj[s]], mep[jj[s]]])
F = fit_offset(d, sX, np.zeros(s.sum()))
RES['moxc_m_cxc'] = F
out(f'  MOXC - wavdetect(merged, CXC frame), {s.sum()} isolated sources > 10 counts ({F["n"]} kept): {fmt(F["m"], F["em"])} mas; '
    f'rms {F["rms"][0] * 1e3:.0f} / {F["rms"][1] * 1e3:.0f}  (the frame shift MOXC applied + AE-vs-wavdetect differences)')
eM = PM_W51 * DT + JWG - R['F']['m']
out(f'  => MOXC frame error (MOXC - true at 2002.46) for references moving with W51: {fmt(eM, R["F"]["em"])} mas')


# ---------------------------------------------------------------- IRS2E: unbinned ML fit
GR = 0.02
gx, gy = np.meshgrid(np.arange(-1.6, 1.6 + GR / 2, GR), np.arange(-1.6, 1.6 + GR / 2, GR))
HOOK = R_HOOK * np.array([np.sin(PA_HOOK), np.cos(PA_HOOK)])       # (east, north)


def psf(r2, s, kind):
    if kind == 'gauss':
        return np.exp(-r2 / (2 * s * s)) / (2 * np.pi * s * s)
    b = 2.5
    return (b - 1) / (np.pi * s * s) * (1 + r2 / (s * s)) ** -b


def frac_in(x, y, s, R, kind):
    if kind == 'gauss':
        return ncx2.cdf((R / s) ** 2, 2, max((x * x + y * y) / s ** 2, 1e-10))
    ing = gx ** 2 + gy ** 2 < R * R
    return psf((gx[ing] - x) ** 2 + (gy[ing] - y) ** 2, s, kind).sum() * GR * GR


def components(p, model, n372):
    """returns list of (x, y, N) and sigma; p = [x1, y1, lnN1, ln s, extra...]"""
    x1, y1, ln1, lns = p[:4]; N1 = np.exp(ln1); s = np.exp(lns); c = [(x1, y1, N1)]; k = 4
    if model in ('b', 'e'):
        c.append((x1 + D366[0], y1 + D366[1], np.exp(p[k]))); k += 1
    if model == 'c':
        c.append((p[k], p[k + 1], np.exp(p[k + 2]))); k += 3
    if model in ('d', 'e'):
        c.append((x1 + HOOK[0], y1 + HOOK[1], F_HOOK * N1))
    c.append((x1 + D372[0], y1 + D372[1], n372))
    return c, s


def mlfit(ev, model, bdens, n372, kind='gauss', p0=None, R=R_FIT):
    n = len(ev)

    def nll(p):
        cc, s = components(p, model, n372)
        lam = np.full(n, bdens); tot = bdens * np.pi * R * R
        for x, y, N in cc:
            lam = lam + N * psf((ev[:, 0] - x) ** 2 + (ev[:, 1] - y) ** 2, s, kind)
            tot += N * frac_in(x, y, s, R, kind)
        return tot - np.sum(np.log(lam))
    lnN = (np.log(1), np.log(3 * n + 10))
    bounds = [(-0.6, 0.6), (-0.6, 0.6), lnN, (np.log(0.15), np.log(1.0))]
    if model in ('b', 'e'):
        bounds.append((np.log(0.01), np.log(n + 10)))
    if model == 'c':
        bounds += [(-R, R), (-R, R), (np.log(0.01), np.log(n + 10))]
    starts = [p0] if p0 is not None else []
    if not starts:
        b0 = [ev.mean(0)[0], ev.mean(0)[1], np.log(0.9 * n), np.log(0.4 if kind == 'gauss' else 0.6)]
        if model in ('b', 'e'):
            starts = [np.r_[b0, np.log(0.1 * n)]]
        elif model == 'c':
            starts = [np.r_[b0, 0.8 * np.sin(a), 0.8 * np.cos(a), np.log(0.1 * n)] for a in np.radians(np.arange(0, 360, 45))]
            starts += [np.r_[b0, D366, np.log(0.1 * n)]]
        else:
            starts = [np.array(b0)]
    best = None
    for st in starts:
        st = np.clip(st, [b[0] + 1e-6 for b in bounds], [b[1] - 1e-6 for b in bounds])
        r = minimize(nll, st, method='L-BFGS-B', bounds=bounds)
        if best is None or r.fun < best.fun:
            best = r
    return best.x, best.fun


def bkg_density(evp, E, c, emin, emax, srcs):
    r = np.hypot(*(evp - c).T); s = (r > 3) & (r < 6) & (E > emin) & (E < emax)
    for q in srcs:
        s &= np.hypot(*(evp - q).T) > 1.5
    t = 2 * np.pi * rng.random(40000)
    q = c + 6 * np.sqrt(rng.random(40000))[:, None] * np.c_[np.cos(t), np.sin(t)]
    ok = np.hypot(*(q - c).T) > 3
    for qq in srcs:
        ok &= np.hypot(*(q - qq).T) > 1.5
    return s.sum() / (np.pi * 36 * ok.mean())


MODELS = {'a': 'one source', 'b': '+ p1_366 tied', 'c': '+ free 2nd source', 'd': '+ PSF hook', 'e': '+ p1_366 + hook'}
FIT, FROWS = {}, []
out(f'\n=== IRS2E (MOXC p1_367) unbinned ML fits, CXC frame; position of the main source relative to MOXC p1_367 '
    f'(mas, dRA* / dDec); R = {R_FIT}"; p1_372 fixed at its MOXC offset with {N372:.0f} counts x exposure fraction')
for tag in ('merged', 2524, 3711):
    for band, (e0, e1) in (('0.5-8', (0.5, 8.0)), ('2-8', (2.0, 8.0))):
        evp, E = EV[tag]['p'], EV[tag]['E']
        srcs = [q for q in np.vstack([XR[tag]['p'], mp]) if 3 < np.hypot(*(q - p_irs)) < 7.5]
        bd = bkg_density(evp, E, p_irs, e0, e1, srcs)
        s = (np.hypot(*(evp - p_irs).T) < R_FIT) & (E > e0) & (E < e1)
        ev = evp[s] - p_irs
        n372 = N372 * EXPO[tag] / EXPO['merged'] * (1 if band == '0.5-8' else 0.75)   # [check] 2-8 keV share of p1_372
        L = {}
        for model in (MODELS if band == '0.5-8' else ('a', 'b', 'e')):
            x, nl = mlfit(ev, model, bd, n372)
            nb = NBOOT if (band == '0.5-8' and model in ('a', 'b', 'e')) else (max(20, NBOOT // 4) if model != 'c' else 0)
            bs = []
            for _ in range(nb):
                eb = ev[rng.integers(0, len(ev), rng.poisson(len(ev)))]
                bs.append(mlfit(eb, model, bd, n372, p0=x)[0][:2])
            err = np.std(bs, 0) if nb else np.full(2, np.nan)
            cc, sg = components(x, model, n372)
            L[model] = nl
            FIT[(tag, band, model)] = dict(pos=x[:2], err=err, sig=sg, N=[c_[2] for c_ in cc], nll=nl, comps=cc, n=len(ev), bd=bd)
            extra = ''
            if model in ('b', 'e'):
                extra = f'; p1_366 {cc[1][2]:.1f} counts'
            if model == 'c':
                extra = (f'; 2nd source {cc[1][2]:.1f} counts at {cc[1][0] * 1e3:+.0f} / {cc[1][1] * 1e3:+.0f} (r {np.hypot(cc[1][0] - x[0], cc[1][1] - x[1]):.2f}", '
                         f'PA {np.degrees(np.arctan2(cc[1][0] - x[0], cc[1][1] - x[1])):.0f})')
            out(f'{str(tag):6s} {band:5s} {model} {MODELS[model]:18s}: {len(ev)} ev (bkg {bd * np.pi * R_FIT ** 2:.1f}, p1_372 '
                f'{n372 * frac_in(x[0] + D372[0], x[1] + D372[1], sg, R_FIT, "gauss"):.1f}): '
                f'{x[0] * 1e3:+4.0f} +- {err[0] * 1e3:2.0f} / {x[1] * 1e3:+4.0f} +- {err[1] * 1e3:2.0f}, N {cc[0][2]:.0f}, '
                f'sigma {sg:.2f}", 2 ln L gain vs a {2 * (L.get("a", nl) - nl):.1f}{extra}')
            FROWS.append((str(tag), band, model, x[0], x[1], err[0], err[1], sg, cc[0][2], len(ev), 2 * (L.get('a', nl) - nl)))
        if band == '0.5-8':
            for model in ('a', 'b'):
                x, _ = mlfit(ev, model, bd, n372, kind='moffat')
                FIT[(tag, band, model + '_moffat')] = dict(pos=x[:2])
                out(f'{str(tag):6s} {band:5s} {model} Moffat beta 2.5     : {x[0] * 1e3:+4.0f} / {x[1] * 1e3:+4.0f}, '
                    f'width {np.exp(x[3]):.2f}"')
Table(rows=FROWS, names=('obs', 'band', 'model', 'dra', 'ddec', 'err_ra', 'err_dec', 'sigma_psf', 'counts', 'n_events',
                         'two_dlnL_vs_a')).write(os.path.join(AST, 'irs2e_fits.ecsv'), overwrite=True)

# validation: the one-source ML fitter vs wavdetect on isolated, bright, near-axis sources
X = XR['merged']; sel = (X['nn'] > 4) & (X['th'] < 3) & (X['net'] > 25) & (X['irs'] > 3)
dv, ev_ = [], []
for i in np.where(sel)[0]:
    evp, E = EV['merged']['p'], EV['merged']['E']
    s = (np.hypot(*(evp - X['p'][i]).T) < 1.5) & (E > 0.5) & (E < 8)
    bd = bkg_density(evp, E, X['p'][i], 0.5, 8, [q for q in X['p'] if 3 < np.hypot(*(q - X['p'][i])) < 7.5])
    x, _ = mlfit(evp[s] - X['p'][i], 'a', bd, 0.0, R=1.5)
    dv.append(x[:2]); ev_.append([X['sx'][i], X['sy'][i]])
dv, ev_ = np.array(dv), np.array(ev_)
m, e = wmean(dv, ev_ ** 2 * 0.25 + 0.005 ** 2)
out(f'one-source ML - wavdetect, {len(dv)} isolated sources (merged, off-axis < 3\', > 25 counts): weighted {fmt(m, e)} mas; '
    f'rms {dv.std(0)[0] * 1e3:.0f} / {dv.std(0)[1] * 1e3:.0f} mas')

# ---------------------------------------------------------------- registered IRS2E
REF = {'CA1': CA['CA1'], 'CA2': CA['CA2'], 'CA3': CA['CA3'], 'NIRCam': JW_FIT, 'MOXC p1_367 (published)': MOXC_367}
dt_alma = EP_ALMA - EP_JW


def regpos(tag, model, band='0.5-8', reg=None):
    f = FIT[(tag, band, model)]; F = RES[reg or tag]['F']
    pos = p_irs + f['pos'] + F['m'] - JWG
    eF = np.maximum(F['em'], F['ebs'])
    return pos, f['err'], eF


out('\n=== IRS2E X-ray position on the Gaia DR3 frame = ML position + (NIRCam - Chandra) - (NIRCam - Gaia); epoch 2025.34 '
    'for a source moving with the reference stars')
out('    model   obs      position (ICRS)               centroid err   registration err   X-CA1 sep   X-CA2 sep   X-NIRCam sep  (mas)')
REG = {}
for tag in ('merged', 2524, 3711):
    if tag not in RES:
        continue
    for model in ('a', 'b', 'c', 'd', 'e'):
        pos, ec, eF = regpos(tag, model)
        REG[(tag, model)] = (pos, ec, eF)
        sp = [np.hypot(*(pos - pl1(REF[k]))) * 1e3 for k in ('CA1', 'CA2', 'NIRCam')]
        out(f'    {model} {MODELS[model]:18s} {str(tag):6s} {sky(pos)[0].to_string("hmsdms", precision=4, sep=":")}  '
            f'{ec[0] * 1e3:3.0f} / {ec[1] * 1e3:3.0f}      {eF[0] * 1e3:3.0f} / {eF[1] * 1e3:3.0f}          '
            f'{sp[0]:4.0f}        {sp[1]:4.0f}        {sp[2]:4.0f}')
# 3711 with the 2524 registration plus the X-ray-X-ray offset, and the per-ObsID combination
if 'x2524m3711' in RES:
    f3 = FIT[(3711, '0.5-8', 'b')]; Fx = RES['x2524m3711']
    pos3 = p_irs + f3['pos'] + Fx['m'] + RES[2524]['F']['m'] - JWG
    e3 = np.hypot(np.hypot(f3['err'], Fx['em']), np.maximum(RES[2524]['F']['em'], RES[2524]['F']['ebs']))
    p2, ec2, eF2 = REG[(2524, 'b')]; e2 = np.hypot(ec2, eF2)
    out(f'    b, 3711 via the 2524 registration + (2524 - 3711): {sky(pos3)[0].to_string("hmsdms", precision=4, sep=":")} +- '
        f'{e3[0] * 1e3:.0f} / {e3[1] * 1e3:.0f};  2524 - 3711 positions: {(p2 - pos3)[0] * 1e3:+.0f} / {(p2 - pos3)[1] * 1e3:+.0f} '
        f'mas (+- {np.hypot(e2[0], e3[0]) * 1e3:.0f} / {np.hypot(e2[1], e3[1]) * 1e3:.0f}; the registration error of 2524 is common)')

# adopted: merged events, model b, merged registration.
# model systematic = half the spread of models a-e (c left out when its 2nd source sits on the fit boundary);
# registration systematic = half the spread of the merged offset over P_MAX 0.003 / 0.01 / 0.03, the off-axis < 2'
# subset, and the route through MOXC ((NIRCam - MOXC) + (MOXC - wavdetect)).
pos, ec, eF = REG[('merged', 'b')]
cc_c = FIT[('merged', '0.5-8', 'c')]['comps'][1]
use = ['a', 'b', 'd', 'e'] + ([] if max(abs(cc_c[0]), abs(cc_c[1])) > R_FIT - 0.02 else ['c'])
allp = np.array([REG[('merged', m)][0] for m in use])
esys = (allp.max(0) - allp.min(0)) / 2
Rm = RES['merged']; k_ = Rm['F']['keep'] & (XR['merged']['th'][Rm['ii']] < 2)
s2_ = Rm['sX'][k_] ** 2 + jsig[Rm['kk']][k_, None] ** 2 + Rm['F']['sa'] ** 2
VAR = {'P<0.01 (adopted)': Rm['F']['m'], 'P<0.003': RES['merged_P0.003']['F']['m'], 'P<0.03': RES['merged_P0.03']['F']['m'],
       "off-axis < 2'": wmean(Rm['d'][k_], s2_)[0], 'via MOXC': RES['moxc']['F']['m'] + RES['moxc_m_cxc']['m']}
vv = np.array(list(VAR.values())); esys_reg = (vv.max(0) - vv.min(0)) / 2
out('\nregistration variants, NIRCam - Chandra(merged) (mas): ' +
    '; '.join(f'{k} {v[0] * 1e3:+.0f} / {v[1] * 1e3:+.0f}' for k, v in VAR.items()) +
    f'  -> half-spread {esys_reg[0] * 1e3:.0f} / {esys_reg[1] * 1e3:.0f}')
band_d = FIT[('merged', '2-8', 'b')]['pos'] - FIT[('merged', '0.5-8', 'b')]['pos']
moff_d = FIT[('merged', '0.5-8', 'b_moffat')]['pos'] - FIT[('merged', '0.5-8', 'b')]['pos']
etot = np.sqrt(ec ** 2 + eF ** 2 + esys_reg ** 2 + JWG_ERR ** 2 + esys ** 2)
out(f'\nADOPTED (merged, model b, 0.5-8 keV): {sky(pos)[0].to_string("hmsdms", precision=4, sep=":")}  (ICRS / Gaia DR3 frame, '
    f'epoch 2025.34)')
out(f'    error per axis (dRA* / dDec, mas): centroid {ec[0] * 1e3:.0f} / {ec[1] * 1e3:.0f}; registration statistical '
    f'{eF[0] * 1e3:.0f} / {eF[1] * 1e3:.0f}, systematic {esys_reg[0] * 1e3:.0f} / {esys_reg[1] * 1e3:.0f}; NIRCam-Gaia '
    f'{JWG_ERR[0] * 1e3:.0f} / {JWG_ERR[1] * 1e3:.0f}; source model (half-spread of {",".join(use)}) '
    f'{esys[0] * 1e3:.0f} / {esys[1] * 1e3:.0f};  total {etot[0] * 1e3:.0f} / {etot[1] * 1e3:.0f}')
out(f'    band check (2-8 minus 0.5-8 keV) {band_d[0] * 1e3:+.0f} / {band_d[1] * 1e3:+.0f}; Moffat minus Gauss '
    f'{moff_d[0] * 1e3:+.0f} / {moff_d[1] * 1e3:+.0f} mas')
REG['adopted'] = (pos, etot)


def offsets(pos, err, title):
    out(f'\n  {title}: X-ray - reference (dRA* / dDec, mas), separation +- error (mas, au), significance')
    for name, c in REF.items():
        q = pl1(c)
        vs = [('as registered, 2025.34', pos)]
        if name.startswith('CA'):
            vs.append((f'X-ray moved to {EP_ALMA} (maser PM)', pos + PM_W51 * dt_alma))
        if name.startswith('MOXC'):
            vs.append((f'X-ray moved to {EPOCH["merged"]:.2f} (maser PM)', pos + PM_W51 * (EPOCH['merged'] - EP_JW)))
        for lab, pp in vs:
            dd = pp - q; sep = np.hypot(*dd); ss = np.sqrt((dd[0] * err[0]) ** 2 + (dd[1] * err[1]) ** 2) / max(sep, 1e-9)
            out(f'    {name:24s} {lab:36s} {dd[0] * 1e3:+5.0f} / {dd[1] * 1e3:+5.0f}   {sep * 1e3:4.0f} +- {ss * 1e3:3.0f} mas '
                f'({sep * AU_PER_ARCSEC:4.0f} +- {ss * AU_PER_ARCSEC:3.0f} au)  {sep / ss:4.1f} sigma')


offsets(pos, etot, 'ADOPTED')
pa_, eca_, eFa_ = REG[('merged', 'a')]
offsets(pa_, np.sqrt(eca_ ** 2 + eFa_ ** 2 + esys_reg ** 2 + JWG_ERR ** 2 + esys ** 2), 'model a (one source), merged')
p2_, ec2_, eF2_ = REG[(2524, 'b')]
offsets(p2_, np.sqrt(ec2_ ** 2 + eF2_ ** 2 + esys_reg ** 2 + JWG_ERR ** 2 + esys ** 2), 'ObsID 2524 alone, model b, its own registration')

# MOXC p1_367 put on the Gaia frame with the MOXC -> NIRCam offset
FM = RES['moxc']['F']
pmx = p_irs + FM['m'] - JWG; emx = np.sqrt((0.03) ** 2 + np.maximum(FM['em'], FM['ebs']) ** 2 + JWG_ERR ** 2)
dd = pos - pmx
out(f'\nMOXC p1_367 registered (NIRCam - MOXC offset): {sky(pmx)[0].to_string("hmsdms", precision=4, sep=":")} +- '
    f'{emx[0] * 1e3:.0f} / {emx[1] * 1e3:.0f} mas; ADOPTED - it = {dd[0] * 1e3:+.0f} / {dd[1] * 1e3:+.0f} mas '
    f'(sep {np.hypot(*dd) * 1e3:.0f}; the two share the events, not the deblending or the reference list)')
for name in ('CA1', 'CA2', 'CA3', 'NIRCam'):
    q = pl1(REF[name]); d1 = pmx - q; d2 = pmx + PM_W51 * dt_alma - q
    out(f'    registered MOXC p1_367 - {name:6s}: {d1[0] * 1e3:+.0f} / {d1[1] * 1e3:+.0f} (sep {np.hypot(*d1) * 1e3:.0f} mas)'
        + (f'; moved to {EP_ALMA}: sep {np.hypot(*d2) * 1e3:.0f} mas' if name.startswith('CA') else ''))
q = pl1(REF['CA1']); d1 = p_irs - q
out(f'    published MOXC p1_367 - CA1 (no registration, no epoch correction): {d1[0] * 1e3:+.0f} / {d1[1] * 1e3:+.0f}, sep '
    f'{np.hypot(*d1) * 1e3:.0f} mas;  - CA2: sep {np.hypot(*(p_irs - pl1(REF["CA2"]))) * 1e3:.0f} mas')
for a_, b_ in (('CA1', 'CA2'), ('CA1', 'CA3'), ('CA1', 'NIRCam'), ('CA2', 'NIRCam')):
    dd = pl1(REF[a_]) - pl1(REF[b_])
    out(f'    {a_} - {b_}: {dd[0] * 1e3:+.0f} / {dd[1] * 1e3:+.0f} (sep {np.hypot(*dd) * 1e3:.0f} mas, as listed)')

# NIRCam NaN-core centroid of IRS2E, for comparison with the stpsf fit
qj = pl1(JW_FIT)
ks = np.where(jsat)[0]; k = ks[np.argmin(np.hypot(*(jp[ks] - qj - JWG).T))]
dd = jp[k] - JWG - qj
out(f'NIRCam F210M NaN-hole centroid of IRS2E (moved onto Gaia) - stpsf fit = {dd[0] * 1e3:+.0f} / {dd[1] * 1e3:+.0f} mas '
    f'({int(jc["nan_near"][k])} NaN px)')

# ---------------------------------------------------------------- figures
C1, C2, C3, GRY, MUT = '#2a78d6', '#eb6834', '#1baf7a', '#c3c2b7', '#898781'
tags = [t for t in ('merged', 2524, 3711) if t in RES]
fig, axs = plt.subplots(1, len(tags), figsize=(4.4 * len(tags), 4.7), sharex=True, sharey=True)
for ax, tag in zip(np.atleast_1d(axs), tags):
    R = RES[tag]; F = R['F']; k = F['keep']; hard = MT[tag]['emed'] > 3
    for s, c, lab in ((k & hard, C1, 'kept, E$_{med}$ > 3 keV'), (k & ~hard, C2, 'kept, softer'), (~k, MUT, 'clipped')):
        if s.sum():
            ax.errorbar(R['d'][s, 0], R['d'][s, 1], xerr=R['sX'][s, 0], yerr=R['sX'][s, 1], fmt='o', ms=4, lw=0.8, color=c, label=lab)
    ax.errorbar(*F['m'], xerr=F['em'][0], yerr=F['em'][1], fmt='s', ms=8, color='k', capsize=3, label='weighted mean')
    pred = PM_W51 * (EP_JW - EPOCH[tag]) + JWG
    ax.plot(*pred, '+', ms=14, mew=2, color=C3, label='expected for a perfect CXC frame\n(W51 maser PM x 22.9 yr + JWST-Gaia)')
    ax.axhline(0, color=GRY, lw=0.6); ax.axvline(0, color=GRY, lw=0.6)
    ax.set_title(f'{"merged 2524+3711" if tag == "merged" else "ObsID " + str(tag)}: {F["n"]} matches', fontsize=10)
    ax.set_xlabel('NIRCam $-$ Chandra, $\\Delta\\alpha\\cos\\delta$ (arcsec)')
    ax.set_xlim(0.8, -0.8); ax.set_ylim(-0.8, 0.8); ax.set_aspect('equal')
np.atleast_1d(axs)[0].set_ylabel('NIRCam $-$ Chandra, $\\Delta\\delta$ (arcsec)')
np.atleast_1d(axs)[0].legend(fontsize=7, loc='upper left')
fig.tight_layout(); fig.savefig(os.path.join(AST, 'register_offsets.png'), dpi=130); plt.close(fig)

fig, ax = plt.subplots(figsize=(6.4, 6.2))
evp, E = EV['merged']['p'], EV['merged']['E']
s = (np.hypot(*(evp - p_irs).T) < 2.2) & (E > 0.5) & (E < 8)
c0 = pl1(CA['CA1']); corr = RES['merged']['F']['m'] - JWG
ax.scatter(*(evp[s] + corr - c0).T, s=5, color=GRY, label='0.5-8 keV events, registered (2002.5 positions)')
for name in ('CA1', 'CA2', 'CA3'):
    q = pl1(CA[name]) - c0
    ax.plot(*q, 'o', ms=10, mfc='none', mec=C3, mew=1.6); ax.annotate(name, q, xytext=(6, 6), textcoords='offset points', fontsize=9)
q = pl1(JW_FIT) - c0
ax.plot(*q, 'D', ms=8, color=C2, label='NIRCam IRS2E (stpsf, 2025.34)')
etot = REG['adopted'][1]
ax.errorbar(*(pos - c0), xerr=etot[0], yerr=etot[1], fmt='s', ms=7, color=C1, capsize=3, label='X-ray, registered (2025.34)')
ax.errorbar(*(pos + PM_W51 * dt_alma - c0), xerr=etot[0], yerr=etot[1], fmt='s', ms=7, mfc='none', color=C1, capsize=3,
            label=f'X-ray moved to {EP_ALMA} (maser PM)')
ax.plot(*(p_irs - c0), 'x', color='k', ms=9, label='MOXC p1_367 as published')
ax.plot(*(pmx - c0), 'P', color='k', ms=8, label='MOXC p1_367 registered')
ax.plot(*(p_irs + D366 + corr - c0), '+', color=MUT, ms=10, mew=1.5, label='MOXC p1_366 (same shift as the events)')
hk = pos + HOOK - c0
ax.annotate('', xy=hk, xytext=pos - c0, arrowprops=dict(arrowstyle='->', color=MUT, lw=1))
ax.text(*hk, ' PSF hook\n direction', fontsize=7, color=MUT)
ax.set_xlim(1.3, -1.3); ax.set_ylim(-1.3, 1.3); ax.set_aspect('equal')
ax.set_xlabel('$\\Delta\\alpha\\cos\\delta$ from CA1 (arcsec)'); ax.set_ylabel('$\\Delta\\delta$ from CA1 (arcsec)')
ax.legend(fontsize=6.5, loc='lower left'); ax.set_title('W51 IRS2E: Chandra registered to NIRCam / Gaia DR3', fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(AST, 'irs2e_xray_fit.png'), dpi=130); plt.close(fig)
out(f'\nwrote {AST}/register_results.txt, matches_*.ecsv/.reg, gaia_matches_*.ecsv, irs2e_fits.ecsv, register_offsets.png, '
    f'irs2e_xray_fit.png ({time.time() - T0:.0f} s)')
open(os.path.join(AST, 'register_results.txt'), 'w').write('\n'.join(LOG) + '\n')
