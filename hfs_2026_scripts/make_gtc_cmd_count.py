"""Slide 3 of hfs_extreme_2026.html: the GTC EMIR equivalent of Taehwa Yoo's NIRCam CMD (the build at
3-ridge-column-matchedscale/1, made by make_yoo_cmd_count.py).  2026-12-02.

Adam (2026-12-02): "make the equivalent of 3-ridge-column-matchedscale/1 from Aden's GTC data".

Data: Dawson, Ginsburg & Roman-Zuniga 2025, AJ 170, 144 (2025AJ....170..144D), Table 3 (the full GTC catalog,
machine-readable: https://content.cld.iop.org/journals/1538-3881/170/3/144/revision1/ajadec8at3_mrt.txt), copied to
data/dawson2025_ajadec8at3_mrt.txt.  JHKs from GTC EMIR, calibrated to UKIDSS GPS; saturated stars replaced by UKIDSS/2MASS.
Isochrone: PARSEC v1.2S, 1 Myr, Z = 0.0152, UKIDSS ZYJHK Vega (CMD 3.9 web form, 2026-12-02, Av = 0), data/parsec_v12S_1Myr_Z0152_ukidss.dat.

Same construction as Taehwa's figure (his: F162M vs F162M - F210M; here H vs H - Ks):
  * distance 5.4 kpc (his; Dawson+ used 5.1 kpc);
  * the bands hold stars that deredden onto the 1 Myr isochrone above 10 Msun.  Q = H - R (H - Ks) is reddening-free, so
    each band is a range of Q: B = 10 Msun to O9.5 V, O = O9.5 V to the top of the isochrone;
  * O9.5 V = log L 4.68 (Martins+ 2005, observational scale), as in his figure, where the O9.5 marker sits on the band edge.
    On this isochrone that is 20.3 Msun (his notes quote 15.55 Msun, Martins' spectroscopic mass).  O3 / O5 / O7 markers at
    log L 5.84 / 5.49 / 5.14 (Martins+ 2005);
  * extinction law: Rieke & Lebofsky 1985 (A_J, A_H, A_K = 0.282, 0.175, 0.112 A_V), the law Dawson+ adopted, so
    R = A_H / E(H - Ks) = 2.78 and E(J - H) / E(H - Ks) = 1.70.  (His figure used CT06 for the NIRCam bands.);
  * only stars without an IR excess (his "lower branch"): with J, the excess is (H - Ks) - (H - Ks)_0 - [(J - H) - (J - H)_0] / 1.70,
    hot-star intrinsic colours from the isochrone at 20 Msun; rejected if > 0.1 + 2 sigma.  Without J (most of the red
    sources), the excess cannot be tested and the star is kept: J is not an inclusion criterion, and all band stars are
    plotted alike, with one legend entry like his (Adam (2026-12-02, later): "drop the extra legend, keep all the points though.  There's no need to have J-band detection as an
    inclusion criterion.  Do downselect the GTC only to the JWST FOV");
  * field: the JWST FOV of his CMD, i.e. where both of his bands have data: GO 6151 F150W2/F162M and F210M i2d coverage,
    saturated holes filled (15.45 arcmin^2 = 38.1 pc^2 at 5.4 kpc, the draft's '38 pc^2'), so the two cards count the same area;
  * Dawson+'s foreground flag (Notes 'A') removed;
  * S/N >= 5 in both H and Ks (sigma <= 0.217 mag).  Added 2026-12-02 after Adam asked: "On 3-ridge-column-matchedscale/1, how
    is there a star at H=25 mag?  That can't be."  It was GTC J192340.77+143058.21, H = 25.62 +- 16.49 (a Ks-only detection
    whose H flux is consistent with zero), dereddened into the O band.  Without the cut the FOV gave O 114, B 139;
  * Taehwa's foreground cut, A_V >= 12.  Added 2026-12-02 after Adam asked: "let's remove the stars from the GTC sample that fail
    the JWST-derived extinction cut; these are foreground sources and can be excluded now that we know better where to put the
    cut."  His cut is AV_FG = 12 (paper_figures.ipynb cell 3: "A_V from the F162M vs F162M-F210M CMD below this: foreground"),
    with A_V from his get_av (av_spatial_map_branches.ipynb cell 2): CT06 MWLoc, each star slid along the reddening vector
    onto the straight line through the 1 Myr PARSEC isochrone at 0.1 and 20 Msun.  Here the same construction runs on H vs
    H - Ks (CT06 at the UKIDSS H, K effective wavelengths 1.6313, 2.2010 um, Hewett+ 2006: A_H, A_Ks = 0.177, 0.108 A_V, so
    A_V = 12 is H - Ks = 0.71 at the 20 Msun end).  It removes no band star.  Dawson+'s foreground flag already removed every
    band star below A_V = 12 (11 O, 26 B); it also removes 5 O-band stars at A_V = 12-15 that this cut alone would keep.
    The lowest A_V left in the bands is 17.5 (O) and 14.7 (B), H - Ks >= 0.96.
    Per-star check against his catalog (gtc_band_coords.py lists the 285 GTC band stars, excess ones included;
    export_yoo_v5_av_at_gtc.py runs his own code on HiPerGator -> data/yoo_v5_av_at_gtc_cands.csv; not used by this script):
    281 have a v5 source within 0.6".  Taking the brightest one in F210M as the counterpart, no O-band star and 2 B-band
    stars (rows 4576, 6043) have a counterpart with A_V < 12.  Both counterparts are 2.4-2.7 mag fainter in F210M than the GTC
    Ks (median Ks - F210M over the bands: -0.3, MAD 0.2) and far bluer (F162M - F210M 0.5, 0.4 vs H - Ks 2.9, 2.1).  So they are
    other stars, not the GTC source, and these two are kept.  The same holds for the 13 excess stars (3 O, 10 B) with an
    A_V < 12 counterpart, all 1-3 mag fainter in F210M than in Ks.
Counts printed at the end (2026-12-02, in the JWST FOV, with the S/N cut): O band 109 (27 of them with J; Dawson+'s own masses give 29 >= 20 Msun
there), B band 135 (28 with J); 18 O-band and 23 B-band stars with J show an excess and are excluded.  Taehwa's JWST count in the
same field: O 67, B 127.  The count depends on the law: with Nishiyama+ 2009 (A_J, A_H, A_Ks = 3.02, 1.73, 1;
R = 2.37) the same FOV gives O 44, B 87 (45, 91 before the S/N cut).  Not on the figure (as for his card);
the numbers go in the slide notes.

HFS_BG=black (default, the black deck) -> assets/hfs_builds/gtc_dawson2025_cmd_ob_dk.png;
HFS_BG=white -> gtc_dawson2025_cmd_ob_wb.png, in Taehwa's colours (2026-12-02, Adam: "GTC first, then JWST.  They should
also be the same color (let's keep the white background)"): this is the one on the slide.  947 x 936 px, the size of yoo_inprep_cmd_v5_masked2.png, on the same axes (H - Ks -0.8 to 6.5, H 7.5 to 28).
"""
import os
import warnings
import numpy as np
from astropy.io import ascii, fits
from astropy.wcs import WCS
from scipy import ndimage
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
CAT = os.path.join(HERE, 'data', 'dawson2025_ajadec8at3_mrt.txt')
ISO = os.path.join(HERE, 'data', 'parsec_v12S_1Myr_Z0152_ukidss.dat')
I2DS = ['/Users/adam/work/w51/jwst/jw06151-o001_t003_nircam_f150w2-f162m_i2d.fits',     # his two CMD bands
        '/Users/adam/work/w51/jwst/jw06151-o001_t003_nircam_clear-f210m_i2d.fits']
BG = os.environ.get('HFS_BG', 'black')
OUT = os.path.join(ROOT, 'assets', 'hfs_builds', 'gtc_dawson2025_cmd_ob_%s.png' % ('dk' if BG == 'black' else 'wb'))

DM = 5 * np.log10(5400 / 10)
AJ, AH, AK = 0.282, 0.175, 0.112                       # Rieke & Lebofsky 1985, A_lambda / A_V
R = AH / (AH - AK)
SJH = (AJ - AH) / (AH - AK)
MARTINS = [('O3', 5.84), ('O5', 5.49), ('O7', 5.14), ('O9.5', 4.68)]

# ---- catalog
t = ascii.read(CAT, format='mrt')
f = lambda c: np.asarray(np.ma.filled(np.ma.asarray(t[c]).astype(float), np.nan), float)
J, H, K, eJ, eH, eK = (f(c) for c in ('Jmag', 'Hmag', 'Ksmag', 'e_Jmag', 'e_Hmag', 'e_Ksmag'))
fg = np.array(['A' in str(x) for x in t['Notes']])
sgn = np.where(np.array([str(x) for x in t['DE-']]) == '-', -1, 1)
sc = SkyCoord(15 * (f('RAh') + f('RAm') / 60 + f('RAs') / 3600) * u.deg,
              sgn * (f('DEd') + f('DEm') / 60 + f('DEs') / 3600) * u.deg)

# ---- isochrone
hdr = [l for l in open(ISO) if l.startswith('# Zini')][0][1:].split()
d = np.genfromtxt(ISO, comments='#')
c = {n: d[:, i] for i, n in enumerate(hdr)}
m, lL = c['Mini'], c['logL']
Hi, Ki, Ji = c['Hmag'] + DM, c['Kmag'] + DM, c['Jmag'] + DM
Qi = Hi - R * (Hi - Ki)
up = m >= 8
Q10 = np.interp(10.0, m, Qi)
Q95 = np.interp(4.68, lL[up], Qi[up])
QTOP = Qi.min()
i20 = np.argmin(abs(m - 20))
HK0, JH0 = Hi[i20] - Ki[i20], Ji[i20] - Hi[i20]

# ---- A_V as Taehwa's get_av computes it for his foreground cut (see the docstring), on H vs H - Ks
from dust_extinction.averages import CT06_MWLoc
_ct06 = CT06_MWLoc()
CH, CK = (float(_ct06(1 / (w * u.um))) for w in (1.6313, 2.2010))      # A_H / A_V, A_Ks / A_V (UKIDSS lambda_eff)
_ms = c['Mass']                                                         # his line uses the current mass (parsec col6)
_a, _b = np.argmin(abs(_ms - 0.1)), np.argmin(abs(_ms - 20))
ISO_SLOPE = (Hi[_b] - Hi[_a]) / ((Hi[_b] - Ki[_b]) - (Hi[_a] - Ki[_a]))
ISO_ICPT = Hi[_a] - ISO_SLOPE * (Hi[_a] - Ki[_a])
AV_FG = 12


def get_av(color, mag):
    m_ext = CH / (CH - CK)
    x = (mag - m_ext * color - ISO_ICPT) / (ISO_SLOPE - m_ext)          # where the reddening vector meets the line
    return np.maximum((mag - (ISO_SLOPE * x + ISO_ICPT)) / CH, 0)       # NaN stays NaN

# ---- selection
E5 = 2.5 / np.log(10) / 5                     # S/N >= 5 in both bands
ok = np.isfinite(H) & np.isfinite(K) & ~fg & (eH <= E5) & (eK <= E5)
Q = H - R * (H - K)
hasJ = np.isfinite(J)
exc = (H - K) - HK0 - ((J - H) - JH0) / SJH
sig = np.sqrt(((1 + 1 / SJH) * eH) ** 2 + eK ** 2 + (eJ / SJH) ** 2)
excess = hasJ & (exc > 0.1 + 2 * sig)
foot = np.ones(len(t), bool)
for fn in I2DS:                     # inside both mosaics; saturated cores (NaN holes) count as covered, or the brightest stars drop out
    hdu = fits.open(fn)['SCI']
    cov = ndimage.binary_fill_holes(np.isfinite(hdu.data) & (hdu.data != 0))
    x, y = (np.round(v).astype(int) for v in WCS(hdu.header).world_to_pixel(sc))
    inside = (x >= 0) & (y >= 0) & (x < cov.shape[1]) & (y < cov.shape[0])
    f1 = np.zeros(len(t), bool)
    f1[inside] = cov[y[inside], x[inside]]
    foot &= f1
AV = get_av(H - K, H)
fgav = AV < AV_FG                   # his foreground; NaN (no H or Ks) is False, and those are not in ok anyway
nfg_av = [(ok & foot & ~excess & fgav & b).sum() for b in ((Q <= Q95) & (Q >= QTOP), (Q > Q95) & (Q <= Q10))]
base = ok & foot & ~excess & ~fgav
inO = base & (Q <= Q95) & (Q >= QTOP)
inB = base & (Q > Q95) & (Q <= Q10)

# ---- figure
dark = BG == 'black'
FG = 'white' if dark else 'black'
BGC = 'black' if dark else 'white'
# white: Taehwa's colours, sampled from yoo_inprep_cmd_v5_source.png (band labels, band fills, isochrone, points with a thin black edge)
PURPLE, GREEN = ('#9d8cff', '#3fd3a2') if dark else ('#7570b3', '#1b9e77')
FILL_O, FILL_B = ('#4b3f9e', '#17705a') if dark else ('#e6e5f1', '#d5ede6')
RED = '#ff5a5a' if dark else '#ff0000'
PT = '#4aa8ff' if dark else '#1e90ff'
PTEDGE, PTLW = (BGC, 0.8) if dark else ('black', 0.5)
# 2026-12-02 (Adam: "make the point sizes the same in the GTC and JWST images"): s = 25 pt^2 draws 7 px markers on this
# 947 x 936 canvas, the size of Taehwa's markers on yoo_inprep_cmd_v5_masked2.png beside it (was 42, 9 px)
PTS = 25
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 20, 'axes.linewidth': 3,
                     'xtick.major.width': 2.5, 'ytick.major.width': 2.5, 'xtick.major.size': 9, 'ytick.major.size': 9})
fig = plt.figure(figsize=(9.47, 9.36), dpi=100, facecolor=BGC)
ax = fig.add_axes([0.125, 0.09, 0.865, 0.895], facecolor=BGC)
X0, X1, Y0, Y1 = -0.8, 6.5, 28.0, 7.5          # Taehwa's axes, so a star sits in the same place on both cards
cc = np.array([X0 - 1, X1 + 1])
ax.fill_between(cc, Q95 + R * cc, Q10 + R * cc, color=FILL_B, alpha=0.55 if dark else 1, lw=0, zorder=1)
ax.fill_between(cc, QTOP + R * cc, Q95 + R * cc, color=FILL_O, alpha=0.45 if dark else 1, lw=0, zorder=1)
for q, col in [(Q10, GREEN), (Q95, '#8a8aa0'), (QTOP, PURPLE)]:
    ax.plot(cc, q + R * cc, color=col, lw=1, alpha=0.5, zorder=1)
ax.plot(Hi - Ki, Hi, color=RED, lw=3, zorder=3)
for lab, L in MARTINS + [('10 M$_\\odot$', None)]:
    if L is None:
        hh, kk = np.interp(10.0, m, Hi), np.interp(10.0, m, Ki)
    else:
        hh, kk = np.interp(L, lL[up], Hi[up]), np.interp(L, lL[up], Ki[up])
    ax.plot(hh - kk, hh, 'o', ms=11, mfc=BGC, mec=RED, mew=2.5, zorder=4)
    ax.text(hh - kk - 0.1, hh, lab, color=RED, fontsize=15, ha='right', va='center', zorder=4)
hk = H - K
sb = inO | inB
ax.scatter(hk[sb], H[sb], s=PTS, c=PT, edgecolors=PTEDGE, linewidths=PTLW, zorder=5)
# reddening vector, A_V = 20
ax.annotate('', xy=(0.4 + 20 * (AH - AK), 17.4 + 20 * AH), xytext=(0.4, 17.4),        # below the B band, clear of the data
            arrowprops=dict(arrowstyle='-|>', color=FG, lw=2.5, mutation_scale=22), zorder=6)
ax.text(0.8, 16.95, '$A_V$ = 20', color=FG, fontsize=16, ha='center', va='center', zorder=6)
ax.set_xlim(X0, X1)
ax.set_ylim(Y0, Y1)
ax.set_xlabel('H $-$ K$_s$', color=FG, fontsize=22, labelpad=4)
ax.set_ylabel('H', color=FG, fontsize=22, labelpad=6)
for s in ax.spines.values():
    s.set_color(FG)
ax.tick_params(colors=FG, labelsize=20)
ax.set_yticks(np.arange(7.5, 28, 2.5))
ax.set_xticks(np.arange(0, 7))
# band names along the bands (angle from the display slope)
p0, p1 = ax.transData.transform([(0, 10), (1, 10 + R)])
ANG = np.degrees(np.arctan2(p1[1] - p0[1], p1[0] - p0[0]))
ax.text(0.72, 0.5 * (Q95 + Q10) + R * 0.72, 'B stars', color=GREEN, fontsize=25, fontweight='bold', rotation=ANG,
        rotation_mode='anchor', ha='center', va='center', zorder=6)
qo = Q95 - 0.45 * (Q95 - QTOP) * 0.6
ax.text(0.72, qo + R * 0.72, 'O stars', color=PURPLE, fontsize=25, fontweight='bold', rotation=ANG,
        rotation_mode='anchor', ha='center', va='center', zorder=6)
leg = ax.legend(handles=[Line2D([], [], color=RED, lw=3, label='PARSEC 1 Myr'),
                         Line2D([], [], ls='', marker='o', ms=PTS ** 0.5, mfc=PT, mec=PTEDGE, mew=PTLW, label='catalog')],
                loc='lower left', fontsize=15, frameon=False, handlelength=1.6, borderaxespad=0.6)
for tx in leg.get_texts():
    tx.set_color(FG)
fig.savefig(OUT, facecolor=BGC)
print('wrote %s  (%s)' % (os.path.relpath(OUT, ROOT), BG))
print('Q bands: 10 Msun %.2f, O9.5 V %.2f (%.1f Msun), top %.2f; R = %.3f, E(J-H)/E(H-K) = %.3f' % (
    Q10, Q95, np.interp(4.68, lL[up], m[up]), QTOP, R, SJH))
print('JWST FOV (%d GTC sources): O band %d (%d with J), B band %d (%d with J); with J but rejected for excess: O %d, B %d' % (
    (ok & foot).sum(), inO.sum(), (inO & hasJ).sum(), inB.sum(), (inB & hasJ).sum(),
    (ok & foot & excess & (Q <= Q95) & (Q >= QTOP)).sum(), (ok & foot & excess & (Q > Q95) & (Q <= Q10)).sum()))
off = (inO | inB) & ((hk > X1) | (H > Y0))
print('band stars outside the axes: %d' % off.sum())
print('A_V < %g (his foreground cut, CT06 on H, Ks) removed from the bands: O %d, B %d; lowest A_V left: O %.1f, B %.1f' % (
    AV_FG, nfg_av[0], nfg_av[1], AV[inO].min(), AV[inB].min()))
