"""Slide 14 (14-survive-into-hii-phase) build after ALMA 3 mm: 1.3 mm continuum minus a free-free estimate from 3 mm, 2026-11-29.
The W51 frame centre comes from a GO 6151 header, as in make_07.py. Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Adam: "let's try the 1.3mm emission with a free-free estimate based on 3mm emission subtracted.  This will work for optically
thin free-free emission and have a negligible effect on the morphology (though possible biasing effect on the column density
that I can ignore).  It will do poorly on the optically thick HII regions - it will under-subtract them if we assume
optically thin."

Method, per region:
  1. both bands to one common beam (radio_beam common beam; Jy/beam rescaled by the beam-area ratio), onto slide 14's frame;
  2. all of the 3 mm treated as optically thin free-free:  S_ff(1.3 mm) = S(3 mm) (nu_1 / nu_3)^-0.1;
  3. dust = S(1.3 mm) - S_ff(1.3 mm), shown as T_B at nu_1 in the common beam.
  Dust at 3 mm is also scaled and removed: for thin dust with beta = 1.5 that takes ~5% off the dust, ~18% for alpha = 2
  (optically thick dust); a small bias on column, none on morphology.  Optically thick (UC/HC) HII regions, alpha up to 2,
  are under-subtracted by up to ~5x and stay as residual peaks.
Data:
  W51-IRS2  B3: ALMA-IMF 12m robust 0 (98.6 GHz, 0.285 x 0.268");  B6: ALMA-IMF 12m robust 0 (224.5 GHz, 0.51 x 0.44").
            Both are the .image.tt0 (no primary-beam correction; no pb files local) [check near the frame's edges].
  Sgr B2 M  3 mm: Ginsburg+ 2018 12m TE only (SgrB2_selfcal_full_TE_selfcal4_ampphase.image.pbcor.fits, 0.49 x 0.42"), not the
            TC+TE+7m image of the 3 mm layer: it is closer in uv coverage to the 12m-only 1.3 mm, so less over-subtraction of
            extended free-free.  The header has no frequency: 96 GHz assumed [check]; the ff scaling is insensitive to it
            ((213/92)^-0.1 = 0.92, (213/100)^-0.1 = 0.93).
            1.3 mm: Sanchez-Monge+ 2017 line-free continuum (SgrB2M_LF_spw0_b04_restfreq_continuum.fits, 212.95 GHz, 0.40"),
            a single field ~36" across: the frame (50 x 45") is only partly covered; outside is filled grey.
Usage:  python make_07_dust1mm.py [--shift] [--render] [--contours]
  --shift     applies the measured 1.3 mm vs 3 mm offset (default: report only)
  --render    the stand-alone dust layers (w51irs2_2pc_dust1mm.png, sgrb2m_2pc_dust1mm.png; 2026-11-29, first version)
  --contours  transparent contour overlays for the 3 mm layer (w51irs2_2pc_dust1mm_cont.png, sgrb2m_2pc_dust1mm_cont.png),
              Adam 2026-11-29: "instead of showing the subtracted data on their own, show them as a contour or color overlay
              on the previous continuum image".  One level set for both panels, each drawing only levels >= 4 sigma.
  --ncontours the same as N(H2) contours (w51irs2_2pc_dust1mm_ncont.png, sgrb2m_2pc_dust1mm_ncont.png), Adam 2026-11-29:
              "switch to N(H2) so the slides match" (slide 5.1, ../make_05b_dust1mm.py): T_d = 40 K [check], kappa from
              dust_emissivity (0.0114 cm^2/g of gas at 271.1 GHz, beta = 1.75), mu = 2.8, optical depth kept
              (tau = -ln(1 - T_B / J_nu(T_d))); pixels thick at 40 K go above the top level.  Same N(H2) levels as 5.1.
"""
import warnings; warnings.filterwarnings('ignore')
import os, sys, numpy as np
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
import astropy.units as u
from reproject import reproject_interp
from radio_beam import Beam, Beams
from astropy.convolution import convolve_fft
from scipy import ndimage as ndi
from astropy import constants as const
from dust_emissivity import dust
from skimage.registration import phase_cross_correlation
import matplotlib; matplotlib.use('Agg')
from matplotlib import cm
Image.MAX_IMAGE_PIXELS = None

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds')
NX, NY = 920, 837
PCPX = 2.0 / NX
SHIFT = '--shift' in sys.argv


def target(center, d_pc):
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [center.ra.deg, center.dec.deg]
    w.wcs.crpix = [(NX + 1) / 2, (NY + 1) / 2]; s = PCPX / d_pc * 206264.806 / 3600; w.wcs.cdelt = [-s, s]; return w


# frames exactly as make_07.py
J = '/Users/adam/work/w51/jwst/'
w480 = WCS(fits.getheader(J + 'jw06151-o001_t003_nircam_clear-f335m_i2d.fits', 'SCI'))
ex = Image.open(os.path.join(ROOT, 'assets', 'w51irs2_nircam.png'))
Mex = np.array([[-0.4961, 0.0041, 2796.0421], [-0.0041, -0.4961, 1323.401]])
cx, cy = Mex @ np.array([ex.size[0] / 2, ex.size[1] / 2, 1])
wt51 = target(w480.pixel_to_world(cx, 2506 - 1 - cy), 5400.)
wtB = target(SkyCoord('17h47m20.17s', '-28d23m04.6s', frame='icrs'), 8200.)


def load(f, nu_default=None):
    h = fits.open(f)[0]; hd = h.header
    nu = hd.get('CRVAL3') if 'FREQ' in str(hd.get('CTYPE3', '')) else None
    nu = nu / 1e9 if nu else nu_default
    bm = Beam(major=hd['BMAJ'] * u.deg, minor=hd['BMIN'] * u.deg, pa=(float(hd.get('BPA', 0.)) or 1e-6) * u.deg)   # (radio_beam fails on a PA of exactly 0 with this astropy)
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
    o, _ = reproject_interp((d, w), wt, shape_out=(NY, NX), order='bilinear'); return o


def jy2k(nu, cb):
    return 1.222e6 / (nu ** 2 * cb.major.to(u.arcsec).value * cb.minor.to(u.arcsec).value)


def offset(a, b, pas):
    """shift (arcsec, +x = east-west pixel axis as plotted) of b relative to a, from the 3 mm structure shared by both
    (log-compressed so the brightest peak does not dominate)"""
    m = np.isfinite(a) & np.isfinite(b)
    f = lambda x: np.log10(np.clip(np.where(m, x, 0), 1e-4, None) / 1e-4)
    sh, err, _ = phase_cross_correlation(f(a), f(b), upsample_factor=20, normalization=None)
    return sh * pas


def run(tag, f3, f1, wt, d_pc, nu3_default=None, grey_outside=False):
    pas = PCPX / d_pc * 206264.806
    d3, w3, b3, nu3 = load(f3, nu3_default); d1, w1, b1, nu1 = load(f1)
    cb = Beams(beams=[b3, b1]).common_beam()
    print(f'{tag}: 3 mm {nu3:.2f} GHz beam {b3.major.to(u.arcsec):.3f} x {b3.minor.to(u.arcsec):.3f}; 1.3 mm {nu1:.2f} GHz beam '
          f'{b1.major.to(u.arcsec):.3f} x {b1.minor.to(u.arcsec):.3f}; common {cb.major.to(u.arcsec):.3f} x {cb.minor.to(u.arcsec):.3f} PA {cb.pa.to(u.deg):.0f}')
    s3 = frame(to_beam(d3, w3, b3, cb), w3, wt); s1 = frame(to_beam(d1, w1, b1, cb), w1, wt)
    sh = offset(s3 * (nu1 / nu3) ** -0.1, s1, pas)
    print(f'  1.3 mm vs 3 mm offset (rows, cols) = ({sh[0]:+.3f}, {sh[1]:+.3f})"   [frame px {pas:.4f}"]')
    if SHIFT:
        s1 = ndi.shift(np.nan_to_num(s1, nan=np.nan), sh / pas, order=1, cval=np.nan); print('  shift applied')
    ff = s3 * (nu1 / nu3) ** -0.1
    dust = s1 - ff
    K = jy2k(nu1, cb); t1, tff, td = s1 * K, ff * K, dust * K
    cov = np.isfinite(td)
    print(f'  1.3 mm coverage of the frame {100 * cov.mean():.0f}%;  T_B(1.3 mm) max {np.nanmax(t1):.0f} K')
    for thr in (3., 10., 30.):
        m = cov & (t1 > thr)
        if m.any():
            print(f'  where T_B(1.3 mm) > {thr:3.0f} K: predicted ff / observed 1.3 mm  pct 10/50/90 = '
                  f'{np.round(np.percentile(tff[m] / t1[m], [10, 50, 90]), 2)};  flux removed {tff[m].sum() / t1[m].sum():.2f}')
    pos = np.nansum(np.clip(td, 0, None)); neg = -np.nansum(np.clip(td, None, 0))
    print(f'  dust map: negative/positive flux = {neg / pos:.2f};  pixels < -3 K: {100 * np.nanmean(td < -3):.1f}% of covered')
    far = cov & ~ndi.binary_dilation(np.nan_to_num(t1) > 30, iterations=int(3 / pas))
    q = td[far]; sig = 1.4826 * np.median(np.abs(q - np.median(q)))
    print(f'  residual robust rms away from > 30 K emission: {sig:.2f} K;  dust T_B max {np.nanmax(td):.0f} K')
    return t1, tff, td, cov, sig, nu1


def render(td, cov, name, tmin=0.3, tmax=300., grey=(70, 70, 70), sig=None):
    """same colour scale as the 3 mm layer (log T_B 0.3-300 K, inferno); negatives (over-subtracted free-free) -> black.
    sig: robust rms of the residual; the layer fades to black between 2 and 4 sigma (Sgr B2 M: the 1.3 mm image is
    dynamic-range limited, rms ~2.5 K at 0.49", so its blotchy background is suppressed)."""
    x = np.clip(np.log10(np.clip(np.nan_to_num(td, nan=0), tmin, None) / tmin) / np.log10(tmax / tmin), 0, 1)
    rgb = cm.get_cmap('inferno')(x)[..., :3]
    if sig:
        f = np.clip((np.nan_to_num(td) - 2 * sig) / (2 * sig), 0, 1)
        rgb = rgb * f[..., None] + np.array(cm.get_cmap('inferno')(0.)[:3]) * (1 - f[..., None])
    rgb = (rgb * 255).round().astype(np.uint8)
    rgb[~cov] = grey
    rgb = np.flipud(rgb)                                         # display orientation (north up)
    p = os.path.join(OUT, name); Image.fromarray(rgb).save(p, optimize=True)
    print(f'  wrote {os.path.relpath(p, ROOT)} ({os.path.getsize(p) / 1e3:.0f} kB)')


LEVELS = (0.3, 1., 3., 10., 30.)     # dust T_B (K) at 1.3 mm in the common beam


def render_contours(td, cov, name, sig, levels=LEVELS, color='#00ffff', lw=2.2):
    """transparent 920 x 837 overlay for the 3 mm layer, display orientation (north up, as render()).  Levels below 4 sigma
    of the residual are dropped.  No coverage edge drawn (Adam 2026-11-29: "hide the dotted outlines; they are distracting")."""
    import matplotlib.pyplot as plt
    lev = [l for l in levels if l >= 4 * sig]
    dpi = 100
    fig = plt.figure(figsize=((NX + 0.01) / dpi, (NY + 0.01) / dpi), dpi=dpi)    # (+0.01: 9.2 in x 100 dpi floors to 919 px)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
    ax.contour(np.ma.masked_invalid(np.where(cov, td, np.nan)), levels=lev, colors=[color], linewidths=lw)
    ax.set_xlim(-0.5, NX - 0.5); ax.set_ylim(-0.5, NY - 0.5)    # array row 0 at the bottom: the flipud of render()
    p = os.path.join(OUT, name); fig.savefig(p, dpi=dpi, transparent=True); plt.close(fig)
    im = Image.open(p); assert im.size == (NX, NY), im.size
    print(f'  wrote {os.path.relpath(p, ROOT)} ({os.path.getsize(p) / 1e3:.0f} kB); levels {lev} K (4 sigma = {4 * sig:.2f} K)')


TD = 40.                                              # K, assumed dust temperature [check]; as make_05b_dust1mm.py
NLEVELS = (1e23, 3e23, 1e24, 3e24, 1e25, 3e25)        # N(H2), cm^-2; the same set as make_05b_dust1mm.py


def j_nu(nu, T):
    x = (const.h * nu * u.GHz / const.k_B).to(u.K).value
    return x / np.expm1(x / T)


def render_ncontours(td, cov, sig, nu1, name, color='#00ffff', lw=2.2):
    """render_contours() with N(H2) levels at T_d = TD; a level is drawn only if its T_B equivalent is >= 4 sigma"""
    import matplotlib.pyplot as plt
    J = j_nu(nu1, TD); tpn = (dust.kappa(nu1 * u.GHz) * 2.8 * const.m_p).to(u.cm ** 2).value
    with np.errstate(all='ignore'):
        nh2 = -np.log1p(-np.clip(td / J, None, 1 - 1e-9)) / tpn
    thick = cov & (td >= J); nh2[thick] = 1e30
    tb_lev = {L: J * -np.expm1(-L * tpn) for L in NLEVELS}
    lev = [L for L in NLEVELS if tb_lev[L] >= 4 * sig]
    dpi = 100
    fig = plt.figure(figsize=((NX + 0.01) / dpi, (NY + 0.01) / dpi), dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_axis_off()
    ax.contour(np.ma.masked_invalid(np.log10(np.clip(np.where(cov, nh2, np.nan), 1e20, None))), levels=np.log10(lev),
               colors=[color], linewidths=lw)
    ax.set_xlim(-0.5, NX - 0.5); ax.set_ylim(-0.5, NY - 0.5)
    p = os.path.join(OUT, name); fig.savefig(p, dpi=dpi, transparent=True); plt.close(fig)
    im = Image.open(p); assert im.size == (NX, NY), im.size
    print(f'  wrote {os.path.relpath(p, ROOT)}: nu {nu1:.2f} GHz, J_nu({TD:.0f} K) = {J:.1f} K, {1 / (J * tpn):.3g} cm^-2 per K (thin), '
          f'{thick.sum()} px thick; levels {["%.0e" % L for L in lev]} cm^-2 = T_B {[round(tb_lev[L], 2) for L in lev]} K (4 sigma = {4 * sig:.2f} K)')
    return p


A = '/Users/adam/work/w51/alma/almaimf/'
r51 = run('W51-IRS2', A + 'W51-IRS2_B3_uid___A001_X1296_X18f_continuum_merged_12M_robust0_selfcal4_finaliter.image.tt0.fits',
          A + 'W51-IRS2_B6_uid___A001_X1296_X187_continuum_merged_12M_robust0_selfcal9_finaliter.image.tt0.fits', wt51, 5400.)
S = '/Users/adam/work/sgrb2/alma/FITS/'
rB = run('Sgr B2 M', S + 'SgrB2_selfcal_full_TE_selfcal4_ampphase.image.pbcor.fits',
         S + '1mm/SgrB2M_LF_spw0_b04_restfreq_continuum.fits', wtB, 8200., nu3_default=96.)
np.savez_compressed(os.path.join(HERE, 'dust1mm_diag.npz'), **{f'w51_{k}': v for k, v in zip(['t1', 'tff', 'td', 'cov', 'sig'], r51)},
                    **{f'b2m_{k}': v for k, v in zip(['t1', 'tff', 'td', 'cov', 'sig'], rB)})
if '--render' in sys.argv:
    render(r51[2], r51[3], 'w51irs2_2pc_dust1mm.png')                 # W51 rms 0.04 K: the 0.3 K floor is ~7 sigma already
    render(rB[2], rB[3], 'sgrb2m_2pc_dust1mm.png', sig=rB[4])
if '--contours' in sys.argv:
    render_contours(r51[2], r51[3], 'w51irs2_2pc_dust1mm_cont.png', r51[4])
    render_contours(rB[2], rB[3], 'sgrb2m_2pc_dust1mm_cont.png', rB[4])
if '--ncontours' in sys.argv:
    for r, name, base in [(r51, 'w51irs2_2pc_dust1mm_ncont.png', 'w51irs2_2pc_alma3mm.png'), (rB, 'sgrb2m_2pc_dust1mm_ncont.png', 'sgrb2m_2pc_alma3mm.png')]:
        p = render_ncontours(r[2], r[3], r[4], r[5], name)
        if '--check' in sys.argv:
            b = Image.open(os.path.join(OUT, base)).convert('RGBA'); b.alpha_composite(Image.open(p).convert('RGBA'))
            b.convert('RGB').save(os.path.join(sys.argv[sys.argv.index('--check') + 1], 'chk_' + name.replace('.png', '.jpg')), quality=85)
