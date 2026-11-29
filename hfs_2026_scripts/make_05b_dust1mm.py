"""Slide 5.1-w51e-sgrb2n-layers (hfs_extreme_2026.html), build after the ALMA 3 mm layer: dust column density from
1.3 mm minus a free-free estimate from 3 mm, as contours over the 3 mm image.  2026-11-29.
Adam: "add a build to 5.1-w51e-sgrb2n-layers/3 that shows the dust column density (freefree subbed) as an overlay contour"

Same subtraction as slide 7.1 (local_only/build07/make_07_dust1mm.py; load/to_beam/frame/jy2k/offset copied from there):
  1. both bands to one common beam, onto the 5.1 frames (920 x 837 px, 2.0 x 1.82 pc, north up; centres as make_05b.py);
  2. all of the 3 mm treated as optically thin free-free:  S_ff(1.3 mm) = S(3 mm) (nu_1 / nu_3)^-0.1;
  3. dust = S(1.3 mm) - S_ff, as Rayleigh-Jeans T_B at nu_1 in the common beam.
  Thin dust at 3 mm is removed with it (~5% of the dust for beta = 1.5); optically thick HII regions are under-subtracted.
Then column density at one assumed dust temperature, with the optical depth kept:
  tau = -ln(1 - T_B / J_nu(T_d)),  N(H2) = tau / (kappa_nu * 2.8 m_p),
  kappa_nu from dust_emissivity (0.0114 cm^2/g of gas at 271.1 GHz, beta = 1.75), as the old W51 analysis (masscalc.py).
  T_d = 40 K for both regions [check]; pixels with T_B >= J_nu(T_d) (thick at 40 K: the hot cores) are put above the top level.
Levels N(H2) = 1e23, 3e23, 1e24, 3e24, 1e25, 3e25 cm^-2 (shared with 7.1); a level whose T_B equivalent is below 4 sigma of the residual is dropped
(W51-E: 1e24 is 3.8 sigma, dropped; Sgr B2 N: 1e25 and 3e25 only).  At 40 K, 3e25 is tau ~ 1.2-1.3: temperature-sensitive.
The residual rms is the 1.3 mm noise itself (the same where the 3 mm is empty), not subtraction residuals.
Data (all published):
  W51-E     3 mm: ALMA-IMF B3 12m robust 0 (the image of the 3 mm layer).  1.3 mm: Ginsburg+ 2017 B6 12m (2013.1.00308.S,
            W51_te_continuum_best.fits, 0.21 x 0.19"); no frequency in its header: 226.6 GHz, the old analysis'
            continuum_frequency (constants.py / masscalc.py).  The mosaic edge falls inside the frame (not drawn).
  Sgr B2 N  3 mm: Ginsburg+ 2018 12m TE only (as 7.1, 0.49 x 0.42"; 96 GHz assumed [check]).  1.3 mm: Sanchez-Monge+ 2017
            continuum of the whole 211-275 GHz survey (alvaro/SgrB2N_all_b04_continuum.fits, 0.4"); nu = RESTFRQ = 242.04 GHz
            (the header's CRVAL3 is 273.06 GHz) [check].  Single field ~36" across: the frame is only partly covered (edge not drawn: Adam, "hide the dotted outlines").
Writes (untracked, new names) assets/hfs_builds/w51e_2pc_dust1mm_ncont.png and sgrb2n_2pc_dust1mm_ncont.png;
--check DIR also writes each contour layer blended on its 3 mm PNG into DIR.
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys, numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from astropy import constants as const
from reproject import reproject_interp
from radio_beam import Beam, Beams
from astropy.convolution import convolve_fft
from scipy import ndimage as ndi
from skimage.registration import phase_cross_correlation
from dust_emissivity import dust
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds')
NX, NY = 920, 837
PCPX = 2.0 / NX
TD = 40.                                       # K, assumed dust temperature [check]
LEVELS = (1e23, 3e23, 1e24, 3e24, 1e25, 3e25)  # N(H2), cm^-2; the same set as 7.1 (make_07_dust1mm.py --ncontours); 1e23-1e24 are below 4 sigma here
COLOR = '#00ffff'


def target(center, d_pc):
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [center.ra.deg, center.dec.deg]
    w.wcs.crpix = [(NX + 1) / 2, (NY + 1) / 2]; s = PCPX / d_pc * 206264.806 / 3600; w.wcs.cdelt = [-s, s]; return w


def load(f, nu_default=None, nu_force=None):
    h = fits.open(f)[0]; hd = h.header
    nu = hd.get('CRVAL3') if 'FREQ' in str(hd.get('CTYPE3', '')) else None
    nu = nu_force or (nu / 1e9 if nu else nu_default)
    bm = Beam(major=hd['BMAJ'] * u.deg, minor=hd['BMIN'] * u.deg, pa=(float(hd.get('BPA', 0.)) or 1e-6) * u.deg)   # (radio_beam fails on a PA of exactly 0)
    return np.squeeze(h.data).astype(float), WCS(hd).celestial, bm, nu


def to_beam(d, w, bm, cb):
    """Jy/beam image -> Jy/(common beam)"""
    if bm == cb:
        return d
    pix = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * u.deg
    k = cb.deconvolve(bm).as_kernel(pix)
    good = np.isfinite(d)
    o = convolve_fft(np.where(good, d, 0), k, normalize_kernel=True, allow_huge=True) * (cb.sr / bm.sr).decompose().value
    o[~good] = np.nan
    return o


def frame(d, w, wt):
    o, _ = reproject_interp((d, w), wt, shape_out=(NY, NX), order='bilinear'); return o     # FITS convention, row 0 = bottom


def jy2k(nu, cb):
    return 1.222e6 / (nu ** 2 * cb.major.to(u.arcsec).value * cb.minor.to(u.arcsec).value)


def offset(a, b, pas):
    m = np.isfinite(a) & np.isfinite(b)
    f = lambda x: np.log10(np.clip(np.where(m, x, 0), 1e-4, None) / 1e-4)
    sh, err, _ = phase_cross_correlation(f(a), f(b), upsample_factor=20, normalization=None)
    return sh * pas


def j_nu(nu, T):
    x = (const.h * nu * u.GHz / const.k_B).to(u.K).value
    return x / np.expm1(x / T)


def tau_per_nh2(nu):
    return (dust.kappa(nu * u.GHz) * 2.8 * const.m_p).to(u.cm ** 2).value


def run(tag, f3, f1, wt, d_pc, nu3_default=None, nu1_force=None):
    pas = PCPX / d_pc * 206264.806
    d3, w3, b3, nu3 = load(f3, nu3_default); d1, w1, b1, nu1 = load(f1, nu_force=nu1_force)
    cb = Beams(beams=[b3, b1]).common_beam()
    print(f'{tag}: 3 mm {nu3:.2f} GHz beam {b3.major.to(u.arcsec):.3f} x {b3.minor.to(u.arcsec):.3f}; 1.3 mm {nu1:.2f} GHz beam '
          f'{b1.major.to(u.arcsec):.3f} x {b1.minor.to(u.arcsec):.3f}; common {cb.major.to(u.arcsec):.3f} x {cb.minor.to(u.arcsec):.3f}')
    s3 = frame(to_beam(d3, w3, b3, cb), w3, wt); s1 = frame(to_beam(d1, w1, b1, cb), w1, wt)
    ff = s3 * (nu1 / nu3) ** -0.1
    sh = offset(ff, s1, pas)
    print(f'  1.3 mm vs 3 mm offset (rows, cols) = ({sh[0]:+.3f}, {sh[1]:+.3f})"  [frame px {pas:.4f}"]  (reported, not applied)')
    K = jy2k(nu1, cb); t1, td = s1 * K, (s1 - ff) * K
    cov = np.isfinite(td)
    m = cov & (t1 > 3)
    print(f'  1.3 mm coverage {100 * cov.mean():.0f}%;  where T_B(1.3 mm) > 3 K, free-free removed {(ff * K)[m].sum() / t1[m].sum():.2f} of the flux')
    pos = np.nansum(np.clip(td, 0, None)); neg = -np.nansum(np.clip(td, None, 0))
    far = cov & ~ndi.binary_dilation(np.nan_to_num(t1) > 30, iterations=int(3 / pas))
    q = td[far]; sig = 1.4826 * np.median(np.abs(q - np.median(q)))
    quiet = far & (np.abs(ff * K) < 0.1)                 # no 3 mm emission: the 1.3 mm noise alone, no subtraction residuals
    qq = td[quiet]; sig_q = 1.4826 * np.median(np.abs(qq - np.median(qq))) if quiet.sum() > 1000 else np.nan
    print(f'  rms where the 3 mm is empty (|ff| < 0.1 K): {sig_q:.2f} K over {100 * quiet.sum() / cov.sum():.0f}% of the covered frame')
    J = j_nu(nu1, TD); tpn = tau_per_nh2(nu1)
    thick = cov & (td >= J)
    with np.errstate(all='ignore'):
        nh2 = -np.log1p(-np.clip(td / J, None, 1 - 1e-9)) / tpn
    nh2[thick] = 1e30
    print(f'  dust: negative/positive flux {neg / pos:.2f};  residual rms {sig:.2f} K;  T_B max {np.nanmax(td):.0f} K;  '
          f'J_nu({TD:.0f} K) = {J:.1f} K: {thick.sum()} px thick at T_d (above the top level)')
    print(f'  N(H2) per K at low tau: {1 / (J * tpn):.3g} cm^-2;  20 K would give x{j_nu(nu1, TD) / j_nu(nu1, 20.):.2f}, 100 K x{j_nu(nu1, TD) / j_nu(nu1, 100.):.2f} (thin)')
    return nh2, cov, sig, J, tpn


def render(nh2, cov, sig, J, tpn, name):
    tb_lev = {L: J * -np.expm1(-L * tpn) for L in LEVELS}
    lev = [L for L in LEVELS if tb_lev[L] >= 4 * sig]
    dpi = 100
    fig = plt.figure(figsize=((NX + 0.01) / dpi, (NY + 0.01) / dpi), dpi=dpi)    # (+0.01: 9.2 in x 100 dpi floors to 919 px)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
    ax.contour(np.ma.masked_invalid(np.log10(np.clip(np.where(cov, nh2, np.nan), 1e20, None))), levels=np.log10(lev),
               colors=[COLOR], linewidths=2.2)
    ax.set_xlim(-0.5, NX - 0.5); ax.set_ylim(-0.5, NY - 0.5)
    p = os.path.join(OUT, name); fig.savefig(p, dpi=dpi, transparent=True); plt.close(fig)
    im = Image.open(p); assert im.size == (NX, NY), im.size
    print(f'  wrote {os.path.relpath(p, ROOT)}: levels {["%.0e" % L for L in lev]} cm^-2 = T_B {[round(tb_lev[L], 2) for L in lev]} K '
          f'(4 sigma = {4 * sig:.2f} K)')
    return p


chk = sys.argv[sys.argv.index('--check') + 1] if '--check' in sys.argv else None
jobs = [('W51-E', SkyCoord('19h23m43.92s +14d30m31.4s'), 5400.,
         '/Users/adam/work/w51/alma/almaimf/W51-E_B3_uid___A001_X1296_X10b_continuum_merged_12M_robust0_selfcal6_finaliter.image.tt0.fits',
         '/Users/adam/work/w51/alma/FITS/W51_te_continuum_best.fits', dict(nu1_force=226.6),
         'w51e_2pc_dust1mm_ncont.png', 'w51e_2pc_alma3mm.png'),
        ('Sgr B2 N', SkyCoord('17h47m19.87s', '-28d22m18.4s', frame='icrs'), 8200.,
         '/Users/adam/work/sgrb2/alma/FITS/SgrB2_selfcal_full_TE_selfcal4_ampphase.image.pbcor.fits',
         '/Users/adam/work/sgrb2/SgrB2_ALMA_3mm_Mosaic/FITS/alvaro/SgrB2N_all_b04_continuum.fits', dict(nu3_default=96., nu1_force=242.04),
         'sgrb2n_2pc_dust1mm_ncont.png', 'sgrb2n_2pc_alma3mm.png')]
for tag, c, d_pc, f3, f1, kw, name, base in jobs:
    r = run(tag, f3, f1, target(c, d_pc), d_pc, **kw)
    p = render(*r, name)
    if chk:
        b = Image.open(os.path.join(OUT, base)).convert('RGBA'); b.alpha_composite(Image.open(p).convert('RGBA'))
        b.convert('RGB').save(os.path.join(chk, 'chk_' + name.replace('.png', '.jpg')), quality=85)
