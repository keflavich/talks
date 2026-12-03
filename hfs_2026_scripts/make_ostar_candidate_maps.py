"""Bonus slides after 34 in hfs_extreme_2026.html: where the O-star candidates of the two slide-3 CMD cards sit, on the GTC
image, one slide per catalog on an identical frame so they can be blinked.  2026-12-02.

Adam (2026-12-02): "make plots of where Taehwa's and Aden's O-star candidates are superposed on the GTC image.  Put them in a
'bonus plot' (late slide), one slide after the other so I can blink them and assess.  Go ahead and mix in the IR-excess / no
IR-excess cuts and explain those on the figures too"

Frame: the JWST FOV of Taehwa's CMD (GO 6151 F162M i2d grid, 6x coarser = 0.19"/px, about the GTC pixel), in the mosaic's own
orientation so the strip runs left-right (compass on the figure).  Background: GTC EMIR Ks (Dawson+ 2025,
/Users/adam/work/w51/gtc/FinalMosaics/good_wcs_k_mosaic.fits), asinh stretch.  Dashed line: the JWST coverage.

GTC (Aden; Dawson, Ginsburg & Roman-Zuniga 2025, AJ 170, 144, Table 3): the O-band stars of make_gtc_cmd_count.py (same
selection code, run from that file), split by the IR-excess test, which needs J:
  * no IR excess: J, H, Ks, within 0.1 mag + 2 sigma of the hot-star reddening line in J-H vs H-Ks (on the CMD card);
  * excess untested: no J (on the CMD card);
  * IR excess: J, H, Ks, more than 0.1 mag + 2 sigma redward of that line (NOT on the CMD card).
JWST (Taehwa Yoo; Yoo+ in prep.): data/yoo_v5_ob_classes.csv, exported on HPG by export_yoo_v5_ob_classes.py with his own
selection code (lower_branch_ob_cmd.ipynb, the notebook behind the slide-3 CMD card: v5 catalog, O 67).  Its O-band sources split by
his branch test, which needs F360M and F480M:
  * no IR excess: lower branch, F360M-F480M <= 0.15 + 0.25 (F162M-F210M) (on the CMD card);
  * excess untested: no F360M or no F480M (NOT on the CMD card: his lower branch requires the test);
  * IR excess: upper branch, redder than that line (NOT on the CMD card).
Adam (2026-12-02): "I wanted to see both Taehwa's and Aden's.  So there should be two separate slides I can blink, one with
Taehwa's JWST and one with Aden's GTC sample."

(2026-12-03) Adam: "there are many slides that have "5.4 kpc" and "8.2 kpc" on them for w51/sgrb2.  That information is
unnecessary and doesn't need to be repeated.   Remove it.": the captions no longer say "at 5.4 kpc" (the isochrone is still
placed at 5.4 kpc, as in make_gtc_cmd_count.py).

Outputs (black deck): assets/hfs_builds/ostar_cands_gtc_on_gtcks_dk.png (and ostar_cands_jwst_on_gtcks_dk.png).
"""
import os
import warnings
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import astropy.units as u
from reproject import reproject_interp
from scipy import ndimage
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from astropy.coordinates import SkyCoord
from astropy.table import Table

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
KS = '/Users/adam/work/w51/gtc/FinalMosaics/good_wcs_k_mosaic.fits'
DS = 6                                  # i2d pixels per map pixel (0.031" -> 0.19")

# ---- the GTC selection, from the CMD script itself (everything above its figure code)
_src = open(os.path.join(HERE, 'make_gtc_cmd_count.py')).read()
G = {'__file__': os.path.join(HERE, 'make_gtc_cmd_count.py'), '__name__': 'gtc_cmd'}
exec(compile(_src[:_src.index('# ---- figure')], 'make_gtc_cmd_count.py', 'exec'), G)
sc, ok, foot, Q, hasJ, excess = (G[k] for k in ('sc', 'ok', 'foot', 'Q', 'hasJ', 'excess'))
oband = ok & foot & ~G['fgav'] & (Q <= G['Q95']) & (Q >= G['QTOP'])        # fgav: Taehwa's A_V < 12 foreground cut (removes none)
gtc_noexc, gtc_untested, gtc_exc = oband & hasJ & ~excess, oband & ~hasJ, oband & excess
assert (gtc_noexc | gtc_untested).sum() == G['inO'].sum()

# ---- frame: the F162M i2d grid, coarsened; turned 180 deg if needed so north points up-ish
h = fits.open(G['I2DS'][0])['SCI']
wi = WCS(h.header).celestial
cov = ndimage.binary_fill_holes(np.isfinite(h.data) & (h.data != 0))
ny, nx = cov.shape[0] // DS, cov.shape[1] // DS
wt = wi.slice((slice(0, ny * DS, DS), slice(0, nx * DS, DS)))
covt = cov[:ny * DS:DS, :nx * DS:DS]
c0 = wt.pixel_to_world(nx / 2, ny / 2)
xn, yn = wt.world_to_pixel(c0.directional_offset_by(0 * u.deg, 0.01 * u.deg))  # 0.01 deg north
flip = (yn - ny / 2) < 0
if flip:
    assert wt.sip is None and not wt.has_distortion
    wt = wt.deepcopy()                  # 180 deg turn: p' = N + 1 - p on both axes (FITS 1-based), linear matrix negated
    wt.wcs.crpix = [nx + 1 - wt.wcs.crpix[0], ny + 1 - wt.wcs.crpix[1]]
    if wt.wcs.has_cd():
        wt.wcs.cd = -wt.wcs.cd
    else:
        wt.wcs.pc = -wt.wcs.get_pc()
    wt.wcs.set()
    covt = covt[::-1, ::-1]

with fits.open(KS) as hk:
    ks, _ = reproject_interp((hk[0].data.astype(float), WCS(hk[0].header)), wt, shape_out=(ny, nx))
good = np.isfinite(ks)
lo, hi = np.nanpercentile(ks[good], [5, 99.85])
img = np.arcsinh(np.clip((ks - lo) / (hi - lo), 0, None) * 30) / np.arcsinh(30)
img[~good] = 0

PIX = np.abs(wt.proj_plane_pixel_scales()[0].to_value('arcsec'))
PC = 5400 * np.pi / 180 / 3600        # pc per arcsec at 5.4 kpc
COL = {'noexc': '#3fd0ff', 'untested': '#ffd23f', 'exc': '#ff5ad2'}
MK = {'noexc': 'o', 'untested': 's', 'exc': 'D'}


def draw(groups, title, note, out):
    """groups: list of (key, SkyCoord, legend text); same frame and stretch for every slide."""
    fig = plt.figure(figsize=(14.8, 7.22), dpi=200, facecolor='black')
    ax = fig.add_axes([0.005, 0.165, 0.99, 0.83], facecolor='black')
    ax.imshow(img, origin='lower', cmap='gray', vmin=0, vmax=1, interpolation='nearest')
    ax.contour(covt.astype(float), [0.5], colors='white', linewidths=0.8, linestyles='--', alpha=0.6)
    hand = []
    for key, sel, lab in groups:
        x, y = wt.world_to_pixel(sel)
        ax.scatter(x, y, s=105 if key != 'exc' else 80, marker=MK[key], facecolors='none', edgecolors=COL[key],
                   linewidths=1.4, zorder=5)
        hand.append(Line2D([], [], ls='', marker=MK[key], ms=11, mfc='none', mec=COL[key], mew=1.8, label=lab))
    ax.set_xlim(-0.5, nx - 0.5)
    ax.set_ylim(-0.5, ny - 0.5)
    ax.set_axis_off()
    # compass and scale bar, lower left
    x0, y0 = 70, 70
    for d, lab in [(0, 'N'), (90, 'E')]:
        c = wt.pixel_to_world(x0, y0)
        x1, y1 = wt.world_to_pixel(c.directional_offset_by(d * u.deg, 12 * u.arcsec))
        ax.annotate('', xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle='-|>', color='white', lw=1.6, mutation_scale=12))
        ax.text(x0 + 1.3 * (x1 - x0), y0 + 1.3 * (y1 - y0), lab, color='white', fontsize=13, ha='center', va='center')
    L = 1 / PC / PIX
    xb = nx - 60 - L
    ax.plot([xb, xb + L], [40, 40], color='white', lw=3, solid_capstyle='butt')
    ax.text(xb + L / 2, 52, '1 pc', color='white', fontsize=14, ha='center', va='bottom')
    ax.text(12, ny - 14, title, color='white', fontsize=17, ha='left', va='top',
            bbox=dict(facecolor='black', alpha=0.65, edgecolor='none', pad=4))
    leg = fig.legend(handles=hand, loc='lower left', bbox_to_anchor=(0.005, 0.098), ncol=len(hand), frameon=False,
                     fontsize=14, handletextpad=0.3, columnspacing=1.8)
    for t in leg.get_texts():
        t.set_color('white')
    fig.text(0.008, 0.012, note, color='#bbbbbb', fontsize=12.5, ha='left', va='bottom', linespacing=1.35)
    fig.savefig(out, facecolor='black')
    plt.close(fig)
    print('wrote', os.path.relpath(out, ROOT))


draw([('noexc', sc[gtc_noexc], 'no IR excess (J, H, K$_s$): %d' % gtc_noexc.sum()),
      ('untested', sc[gtc_untested], 'excess untested (no J): %d' % gtc_untested.sum()),
      ('exc', sc[gtc_exc], 'IR excess (J, H, K$_s$): %d, not on the CMD card' % gtc_exc.sum())],
     'GTC EMIR (Dawson+ 2025): O-star candidates from H vs H $-$ K$_s$',
     'Candidates: GTC stars in the JWST field that deredden (Rieke & Lebofsky 1985) onto the 1 Myr PARSEC isochrone above O9.5 V.\n'
     'IR excess: more than 0.1 mag + 2$\\sigma$ redward of the hot-star reddening line in J $-$ H vs H $-$ K$_s$, so the test needs J.\n'
     'A K-band excess mimics a more luminous, more reddened star.  Background: GTC K$_s$, asinh stretch; dashed line: JWST coverage.',
     os.path.join(ROOT, 'assets', 'hfs_builds', 'ostar_cands_gtc_on_gtcks_dk.png'))
mf = np.asarray(np.ma.filled(np.ma.asarray(G['t']['mass1']).astype(float), np.nan))
print('GTC O band in the JWST FOV: %d no excess, %d untested, %d excess; Dawson+ 1 Myr mass >= 20 in the FOV: %d (%d of them no-excess O band)' % (
    gtc_noexc.sum(), gtc_untested.sum(), gtc_exc.sum(), (ok & foot & (mf >= 20)).sum(), (gtc_noexc & (mf >= 20)).sum()))
print('frame %d x %d px, %.3f"/px, turned 180: %s' % (nx, ny, PIX, flip))

# ---- JWST (Taehwa), same frame
y5 = Table.read(os.path.join(HERE, 'data', 'yoo_v5_ob_classes.csv'), format='ascii.csv', comment='#')
yO = y5[y5['band'] == 'O']
ysc = SkyCoord(yO['ra'], yO['dec'], unit='deg')
yk = {k: np.asarray(yO['branch'] == b) for k, b in [('noexc', 'lower'), ('untested', 'untested'), ('exc', 'upper')]}
assert yk['noexc'].sum() == 67, yk['noexc'].sum()          # the O count on Taehwa's CMD card (slide 3)
x, y = wt.world_to_pixel(ysc)
assert ((x > -0.5) & (x < nx - 0.5) & (y > -0.5) & (y < ny - 0.5)).all()
draw([('noexc', ysc[yk['noexc']], 'no IR excess: %d' % yk['noexc'].sum()),
      ('untested', ysc[yk['untested']], 'excess untested (no F360M or F480M): %d, not on the CMD card' % yk['untested'].sum()),
      ('exc', ysc[yk['exc']], 'IR excess: %d, not on the CMD card' % yk['exc'].sum())],
     'JWST NIRCam (Yoo+ in prep.): O-star candidates from F162M vs F162M $-$ F210M',
     'Candidates: NIRCam stars (A$_V$ > 12) that deredden (Chiar & Tielens 2006) onto the 1 Myr PARSEC isochrone above O9.5 V.\n'
     'IR excess: F360M $-$ F480M redder than 0.15 + 0.25 (F162M $-$ F210M), the upper branch of Yoo+, so the test needs F360M and F480M.\n'
     'A 2 $\\mu$m excess, if present, mimics a more luminous, more reddened star.  Background: GTC K$_s$, asinh stretch; dashed line: JWST coverage.',
     os.path.join(ROOT, 'assets', 'hfs_builds', 'ostar_cands_jwst_on_gtcks_dk.png'))
print('JWST O band: %d no excess, %d untested, %d excess' % tuple(yk[k].sum() for k in ('noexc', 'untested', 'exc')))
