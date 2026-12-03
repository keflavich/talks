"""Slide 0.1 of hfs_extreme_2026.html: W51 and Sgr B2 ridges at matched physical scale, two-step build.

  column    : single-dish N(H2) maps, both panels 18 x 18 pc, one log color scale (step 1)
             W51: ATLASGAL 870 um, optically thin, T = 30 K, kappa_870 = 0.0185 cm^2/g (gas), beam 19.2"
             Sgr B2: SCUBA 450/850 um column map with Herschel dust temperatures (~/work/sgrb2/continuumdata/column_maps)
  columnbox : as column, plus dashed 6 x 6 pc boxes marking the ALMA fields (intermediate build step); labels inside
             the boxes are dropped, because the deck covers each box with the 1/3-size ALMA panel
  alma      : ALMA 3 mm continuum, both panels 6 x 6 pc around the ridges, one T_B color scale (step 2);
             the step-1 N(H2) contours are overlaid so the contour key carries over.
             W51: ALMA-IMF B3 12 m, W51-E + W51-IRS2 fields (not pb-corrected, so the noise is uniform and
             the field edges are attenuated), smoothed from 0.28" to the Sgr B2 physical beam (0.021 pc = 0.80" at 5.4 kpc).
             Sgr B2: 12 m + 7 m mosaic (Ginsburg+ 2018), 0.57 x 0.49" (0.021 pc), 96 GHz assumed (no frequency
             in the header) [check]. Circular geometric-mean beams assumed for the smoothing kernel.
             Not converted to N(H2): 3 mm includes free-free from the HII regions.
Contours: N(H2) = 1e23, 3e23, 1e24 cm^-2 (cyan, light blue, white); the key is color-coded on a dark chip.
White figure background (2026-11-28 "white-background plan"); black again from 2026-12-01 (Adam: "let's revise the deck to
uniformly have black background instead of jumping between black and white backgrounds").  HFS_BG=white|black (default black);
the white outputs are ridge_column_W51_SgrB2_wb_<mode>.png, the black ones ridge_column_W51_SgrB2_dk_<mode>.png.

Rebuilt 2026-11-28 from the session transcript (the original scratchpad ridgefig.py of 2026-11-20 was lost);
step 1 reproduces assets/hfs_ridges/ridge_column_W51_SgrB2_matchedscale.png minus the DR21 box.

alma also carries a 1 pc scale bar in each panel (2026-11-28).
  hfs1      : alma + the W51-E and W51-IRS2 ALMA-IMF N2H+ 1-0 RGBs on W51, spatially matched (slide 3)
  hfs2      : hfs1 + Schworer+ 2019 Fig. 1 on Sgr B2 N, spatially matched; registration in ridge_hfs_overlays.py.
             The overlays sit above the N(H2) contours and below the labels.

HFS_NOLAB=1 (2026-12-01) drops the object labels and their leaders (W51-E, W51-IRS2, N, M, S, DS); everything else is the same,
so the frames still register.  Adam: "on 4-ridge-hfs-overlays/0, fade out the W51-IRS2/W51-E/N/M/S labels - they obscure the
important image".  Outputs ridge_column_W51_SgrB2_dk_hfs1_nolab.png, ..._hfs2_nolab.png; slide 4's base (..._dk_alma.png) keeps
its labels, so they fade out with the first build.

gtc / jwst (2026-12-02): the alma frame with the W51 panel's T_B map replaced by a near-IR color image of the same field, for the
  CMD builds of slide 3 (the CMD cards cover the Sgr B2 panel and the color bar).  Adam (2026-12-02): "on the slides showing the color
  magnitude diagrams, have them show the corresponding gtc and jwst color images replacing/overlaying the alma image".
  gtc : GTC EMIR Ks / H / J (R / G / B), the Dawson+ 2025 mosaics (~/work/w51/gtc/FinalMosaics/good_wcs_?_mosaic.fits, 0.19"/px)
  jwst: JWST NIRCam F210M / F162M / F140M (R / G / B; the bands nearest Ks / H / J), GO 6151 i2d mosaics; saturated cores
        (NaN holes inside the coverage) filled with the channel maximum, so they come out white
  Each channel: asinh stretch between its 0.5 and 99.7 percentiles over the covered part of the panel; no coverage = the
  panel's no-coverage gray.  The N(H2) contours, labels and scale bar stay, so the frames register with alma.

(2026-12-03) Adam: "there are many slides that have "5.4 kpc" and "8.2 kpc" on them for w51/sgrb2.  That information is
unnecessary and doesn't need to be repeated.   Remove it.": the panel subtitles no longer give the distances (still used
for the physical axes: W51 5.4 kpc, Sgr B2 8.2 kpc).

Usage: python make_ridge_column.py column|columnbox|alma|hfs1|hfs2|gtc|jwst OUT.png
"""
import os, sys, warnings
warnings.filterwarnings('ignore')
import numpy as np
from scipy.ndimage import gaussian_filter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.offsetbox import TextArea, HPacker, AnchoredOffsetbox
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from astropy import constants as c
from reproject import reproject_interp

mode, out = sys.argv[1], sys.argv[2]
assert mode in ('column', 'columnbox', 'alma', 'hfs1', 'hfs2', 'gtc', 'jwst')
ALMA = mode in ('alma', 'hfs1', 'hfs2', 'gtc', 'jwst')      # the hfs, gtc, jwst modes are the alma frame plus overlays / swaps
NIR = mode in ('gtc', 'jwst')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
mH, mu = 1.6735e-24, 2.8
BGC = os.environ.get('HFS_BG', 'black')       # figure canvas; see the docstring
NOLAB = os.environ.get('HFS_NOLAB', '0') == '1'   # (2026-12-01) no object labels; see the docstring
assert BGC in ('black', 'white'), BGC
INK, INK2 = ('#222222', '#555555') if BGC == 'white' else ('#eeeeee', '#bbbbbb')
LEVELS = [1e23, 3e23, 1e24]
CCOL = ['#7fdcff', '#4c9bff', 'white']
CLW = [1.2, 1.2, 1.6]


def B(nu, T):
    return 2 * c.h.cgs.value * nu**3 / c.c.cgs.value**2 / np.expm1(c.h.cgs.value * nu / (c.k_B.cgs.value * T))


HALF, PIX = (3.0, 0.01) if ALMA else (9.0, 0.08)   # pc
ZHALF = 3.0                                                      # half-size of the ALMA zoom [pc]


def grid(center, dkpc):
    npx = int(round(2 * HALF / PIX))
    w = WCS(naxis=2)
    w.wcs.ctype = ['RA---TAN', 'DEC--TAN']
    w.wcs.crval = [center.ra.deg, center.dec.deg]
    d = PIX / (dkpc * 1e3) * 180 / np.pi
    w.wcs.cdelt = [-d, d]
    w.wcs.crpix = [npx / 2 + 0.5, npx / 2 + 0.5]
    return w, (npx, npx)


# ---- single-dish column maps (native) ----
hB = fits.open('/Users/adam/work/sgrb2/continuumdata/column_maps/scuba_col_herscheltem.fits')[0]
colB = (np.squeeze(hB.data), WCS(hB.header).celestial)
hW = fits.open('/Users/adam/work/w51/ATLASGAL.49.5.fits')[0]
bm = hW.header['BMAJ'] * 3600
Om = np.pi / (4 * np.log(2)) * (bm / 206265.)**2
colW = (np.squeeze(hW.data) * 1e-23 / Om / (0.0185 * B(345e9, 30.)) / (mu * mH), WCS(hW.header).celestial)

cW = SkyCoord('19h23m42.0s +14d30m50s')
cBz = SkyCoord(266.8347, -28.384, unit='deg')                    # Sgr B2 ALMA-zoom centre
cB = cBz if ALMA else SkyCoord(266.8347, -28.392, unit='deg')
wW, shW = grid(cW, 5.4)
wB, shB = grid(cB, 8.2)
NW, _ = reproject_interp(colW, wW, shape_out=shW)
NB, _ = reproject_interp(colB, wB, shape_out=shB)


SGRB2_BEAM_PC = np.sqrt(0.568 * 0.488) / 206265. * 8.2e3            # 0.0209 pc


def alma_tb(f, wt, sh, nu_default=96.0, dkpc=None):
    h = fits.open(f)[0]
    hd = h.header
    nu = hd.get('CRVAL3') if 'FREQ' in str(hd.get('CTYPE3', '')) else None
    nu = nu / 1e9 if nu else nu_default
    tb = 1.222e6 * np.squeeze(h.data) / (nu**2 * hd['BMAJ'] * 3600 * hd['BMIN'] * 3600)   # Jy/beam -> K (R-J)
    if dkpc is not None:      # smooth to the Sgr B2 physical beam; T_B is a surface brightness, so a normalised kernel keeps it
        target = SGRB2_BEAM_PC / (dkpc * 1e3) * 206265.
        native = np.sqrt(hd['BMAJ'] * hd['BMIN']) * 3600
        sig = np.sqrt(target**2 - native**2) / 2.3548 / (abs(hd['CDELT1']) * 3600)
        ok = np.isfinite(tb)
        num = gaussian_filter(np.where(ok, tb, 0.0), sig, mode='constant')
        den = gaussian_filter(ok.astype(float), sig, mode='constant')
        tb = np.where(ok & (den > 0.5), num / np.maximum(den, 1e-9), np.nan)
        print('  smoothed', round(native, 3), '->', round(target, 3), 'arcsec')
    o, _ = reproject_interp((tb, WCS(hd).celestial), wt, shape_out=sh)
    ctr = SkyCoord(hd['CRVAL1'], hd['CRVAL2'], unit='deg')
    print(os.path.basename(f)[:34], 'nu', round(nu, 2), 'beam', round(hd['BMAJ'] * 3600, 3), round(hd['BMIN'] * 3600, 3),
          'Tb max', round(float(np.nanmax(o)), 1),
          'Tb noise (MAD)', round(float(1.4826 * np.nanmedian(np.abs(o[np.isfinite(o)] - np.nanmedian(o)))), 3))
    return o, ctr


VMIN_ALMA = 0.3


def nir_rgb(center, dkpc, pix=0.004):
    """(2026-12-02) gtc / jwst: R, G, B on a north-up grid of the W51 panel at `pix` pc/px; returns rgb (uint8, rows south->north; no coverage = gray)."""
    from scipy.ndimage import binary_fill_holes
    npx = int(round(2 * HALF / pix))
    w = WCS(naxis=2); w.wcs.ctype = ['RA---TAN', 'DEC--TAN']; w.wcs.crval = [center.ra.deg, center.dec.deg]
    d = pix / (dkpc * 1e3) * 180 / np.pi; w.wcs.cdelt = [-d, d]; w.wcs.crpix = [npx / 2 + 0.5, npx / 2 + 0.5]
    if mode == 'gtc':
        G = '/Users/adam/work/w51/gtc/FinalMosaics/good_wcs_%s_mosaic.fits'
        files, blk = [(G % 'k', 0), (G % 'h', 0), (G % 'j', 0)], 1
    else:
        J = '/Users/adam/work/w51/jwst/jw06151-o001_t003_nircam_%s_i2d.fits'
        files, blk = [(J % 'clear-f210m', 'SCI'), (J % 'f150w2-f162m', 'SCI'), (J % 'clear-f140m', 'SCI')], 4
    chans, covs = [], []
    for f, ext_ in files:
        h = fits.open(f, memmap=True)[ext_]
        a = np.array(h.data, dtype=np.float32); wf = WCS(h.header).celestial
        fin = np.isfinite(a) & (a != 0)
        cov = binary_fill_holes(fin)                     # holes inside the coverage = saturated cores
        a[cov & ~fin] = np.nanmax(np.where(fin, a, np.nan))
        a[~cov] = 0
        if blk > 1:                                      # block-average to ~0.125" before resampling to 0.15"
            ny, nx = (a.shape[0] // blk) * blk, (a.shape[1] // blk) * blk
            a = a[:ny, :nx].reshape(ny // blk, blk, nx // blk, blk).mean(axis=(1, 3))
            cov = cov[:ny, :nx].reshape(ny // blk, blk, nx // blk, blk).mean(axis=(1, 3))
            wf = wf[::blk, ::blk]
        o, _ = reproject_interp((a, wf), w, shape_out=(npx, npx), order='bilinear')
        c_, _ = reproject_interp((cov.astype(float), wf), w, shape_out=(npx, npx), order='bilinear')
        chans.append(np.nan_to_num(o)); covs.append(np.nan_to_num(c_) > 0.99)
        print(f'  {os.path.basename(f)[-28:]}: {100 * covs[-1].mean():.0f}% of the panel covered')
    covered = np.logical_and.reduce(covs)
    out = []
    for o in chans:
        lo, hi = np.percentile(o[covered], [0.5, 99.7])
        x = np.clip((o - lo) / (hi - lo), 0, None)
        out.append(np.clip(np.arcsinh(x / 0.02) / np.arcsinh(1 / 0.02), 0, 1))
    rgb = (np.stack(out, -1) * 255).round().astype(np.uint8)
    rgb[~covered] = (0x55, 0x55, 0x55)                   # the panel's no-coverage gray (cmap 'bad')
    return rgb
# Sgr B2 N (K2 hot core), M, S: 3 mm peaks in the ALMA mosaic (the old figure's N and S were 6-8" off)
B2N, B2M, B2S = SkyCoord('17h47m19.9s -28d22m18.5s'), SkyCoord('17h47m20.2s -28d23m04.8s'), SkyCoord('17h47m20.5s -28d23m45.3s')
if ALMA:
    A = '/Users/adam/work/w51/alma/almaimf/'
    e, ce = alma_tb(A + 'W51-E_B3_uid___A001_X1296_X10b_continuum_merged_12M_robust0_selfcal6_finaliter.image.tt0.fits', wW, shW, dkpc=5.4)
    i2, ci = alma_tb(A + 'W51-IRS2_B3_uid___A001_X1296_X18f_continuum_merged_12M_robust0_selfcal4_finaliter.image.tt0.fits', wW, shW, dkpc=5.4)
    yy, xx = np.mgrid[0:shW[0], 0:shW[1]]

    def dist(cc):
        x, y = wW.world_to_pixel(cc)
        return np.hypot(xx - x, yy - y)
    useE = np.isfinite(e) & (~np.isfinite(i2) | (dist(ce) < dist(ci)))     # overlap: take the nearer pointing centre
    IW = np.where(useE, e, i2)
    IB, _ = alma_tb('/Users/adam/work/sgrb2/alma/FITS/SgrB2_selfcal_TCTE7m_continuum_best.fits', wB, shB)
    imgs, norm = (IW, IB), LogNorm(VMIN_ALMA, 1000)
    subs = ('ALMA-IMF 3 mm', 'ALMA 3 mm (12 m + 7 m)')   # (2026-11-28) beam text moved to the slide notes; (2026-12-03) distances dropped
    if NIR:
        RGBW = nir_rgb(cW, 5.4)
        subs = ({'gtc': 'GTC EMIR Ks / H / J', 'jwst': 'JWST NIRCam F210M / F162M / F140M'}[mode], subs[1])
    cblabel = 'ALMA 3 mm  T$_B$ [K]'
    OFF = {'W51-E': (0.9, -1.0), 'W51-IRS2': (-0.3, 1.0), 'N': (-0.9, 0.25), 'M': (-0.9, 0.25), 'S': (-0.9, -0.3)}
    labs = {'Sgr B2': [('N', B2N), ('M', B2M),
                       ('S', B2S)],
            'W51': [('W51-E', SkyCoord('19h23m43.9s +14d30m30s')), ('W51-IRS2', SkyCoord('19h23m40.0s +14d31m06s'))]}
else:
    imgs, norm = (NW, NB), LogNorm(3e22, 1.5e25)
    subs = ('ATLASGAL 870 µm, T = 30 K', 'SCUBA 450/850 µm, Herschel T')   # (2026-12-03) distances dropped
    cblabel = 'N(H$_2$) [cm$^{-2}$]'
    OFF = {'W51-E': (1.0, -2.6), 'W51-IRS2': (-1.0, 2.2)}
    labs = {'Sgr B2': [('N', B2N), ('M', B2M),
                       ('S', B2S), ('DS', SkyCoord(266.836, -28.42, unit='deg'))],
            'W51': [('W51-E', SkyCoord('19h23m43.9s +14d30m30s')), ('W51-IRS2', SkyCoord('19h23m40.0s +14d31m06s'))]}

# ---- figure: fixed axes positions so the two steps register exactly ----
fig = plt.figure(figsize=(12.8, 6.4), dpi=150, facecolor=BGC)
axs = [fig.add_axes([0.065, 0.11, 0.38, 0.76]), fig.add_axes([0.495, 0.11, 0.38, 0.76])]
cax = fig.add_axes([0.89, 0.11, 0.016, 0.76])
cmap = plt.get_cmap('inferno').copy()
cmap.set_bad('#555555')                       # no coverage
ext = [HALF, -HALF, -HALF, HALF]
for ax, I, N, w, name, sub in [(axs[0], imgs[0], NW, wW, 'W51', subs[0]), (axs[1], imgs[1], NB, wB, 'Sgr B2', subs[1])]:
    I = np.where(np.isfinite(I), np.maximum(I, norm.vmin * 1.001), np.nan)   # <= vmin draws as the lowest colour, not 'bad'
    if NIR and name == 'W51':
        ax.imshow(RGBW, origin='lower', extent=ext, interpolation='antialiased')
    else:
        im = ax.imshow(I, origin='lower', extent=ext, norm=norm, cmap=cmap, interpolation='nearest')
    yy, xx = np.mgrid[0:N.shape[0], 0:N.shape[1]]
    X = HALF - (xx + 0.5) * PIX
    Y = -HALF + (yy + 0.5) * PIX
    cs = ax.contour(X, Y, np.nan_to_num(N), levels=LEVELS, colors=CCOL, linewidths=CLW)
    tgt = {}                  # label -> where its leader line ends, if not on the source
    if (mode in ('hfs1', 'hfs2') and name == 'W51') or (mode == 'hfs2' and name == 'Sgr B2'):
        import ridge_hfs_overlays as hov
        if name == 'W51':
            rgba, oext = hov.n2hp_merged(w, HALF, PIX)      # (2026-11-28) W51-E + W51-IRS2
        else:
            rgba, oext, (xc, yc) = hov.schworer(w, HALF, PIX, 8.2)
            ax.add_patch(plt.Rectangle((oext[1], oext[2]), oext[0] - oext[1], oext[3] - oext[2], fc='none', ec='w',
                                       lw=0.8, zorder=2.6))
            tgt['N'] = (oext[1], yc)          # the N leader stops at the overlay's west edge
        ax.imshow(rgba, extent=oext, origin='upper', zorder=2.5, interpolation='antialiased')
        print(name, 'overlay extent [pc]', np.round(oext, 3))
    if mode == 'columnbox':   # ALMA-field centre on this panel [pc]
        cz = cW if name == 'W51' else cBz
        x, y = w.wcs_world2pix(cz.ra.deg, cz.dec.deg, 0)
        bx, by = HALF - (float(x) + 0.5) * PIX, -HALF + (float(y) + 0.5) * PIX
    for s, t in ([] if NOLAB else labs[name]):
        x, y = w.wcs_world2pix(t.ra.deg, t.dec.deg, 0)
        px, py = HALF - (float(x) + 0.5) * PIX, -HALF + (float(y) + 0.5) * PIX
        if mode == 'columnbox' and max(abs(px - bx), abs(py - by)) < ZHALF:
            continue          # the deck covers the box with the 1/3-size ALMA panel, which carries its own labels
        off = OFF.get(s, (-2.2, 0.4))
        ax.annotate(s, tgt.get(s, (px, py)), xytext=(px + off[0], py + off[1]), color='w', fontsize=12,
                    bbox=dict(fc='black', ec='none', alpha=0.85, pad=1),
                    arrowprops=dict(arrowstyle='-', color='w', lw=0.8))
    ax.set_xlim(HALF, -HALF); ax.set_ylim(-HALF, HALF)
    tk = np.arange(-8, 9, 2) if HALF > 5 else np.arange(-3, 4, 1)
    ax.set_xticks(tk); ax.set_yticks(tk)
    ax.set_title(name, color=INK, fontsize=20)
    if mode == 'columnbox':   # where the ALMA panels of the next step sit
        ax.add_patch(plt.Rectangle((bx - ZHALF, by - ZHALF), 2 * ZHALF, 2 * ZHALF, fc='none', ec='w', ls='--', lw=1.6))
        ax.text(bx + ZHALF, by + ZHALF + 0.2, 'ALMA field', color='w', fontsize=13, ha='left', va='bottom',
                bbox=dict(fc='black', ec='none', alpha=0.6, pad=1))
    ax.text(0.02, 0.02, sub, transform=ax.transAxes, color='0.85', fontsize=12,
            bbox=dict(fc='black', ec='none', alpha=0.7, pad=1))
    if ALMA:                  # (2026-11-28) 1 pc scale bar, lower right (x runs from +3 on the left to -3 on the right)
        x0 = -HALF + 0.25
        ax.plot([x0 + 1.0, x0], [-HALF + 0.28] * 2, color='w', lw=3, solid_capstyle='butt')
        ax.text(x0 + 0.5, -HALF + 0.38, '1 pc', color='w', fontsize=13, ha='center', va='bottom')
    ax.set_xlabel('ΔRA [pc]', color=INK, fontsize=14)
    ax.tick_params(colors=INK2, labelcolor=INK, labelsize=13)
    for sp in ax.spines.values():
        sp.set_color('0.6')
axs[0].set_ylabel('ΔDec [pc]', color=INK, fontsize=14)

# colour-coded contour key on a dark chip (the white level would vanish on the white page)
parts = [TextArea('N(H$_2$) contours:', textprops=dict(color='0.85', fontsize=13))]
for lab, col in zip(['10$^{23}$', '3×10$^{23}$', '10$^{24}$'], CCOL):
    parts.append(TextArea(lab, textprops=dict(color=col, fontsize=14, fontweight='bold')))
key = AnchoredOffsetbox(loc='upper right', child=HPacker(children=parts, align='baseline', pad=0, sep=7),
                        pad=0.35, borderpad=0.5, frameon=True)
key.patch.set_facecolor('black'); key.patch.set_alpha(0.75); key.patch.set_edgecolor('none')
axs[0].add_artist(key)

cb = fig.colorbar(im, cax=cax)
cb.set_label(cblabel, color=INK, fontsize=15)
cb.ax.tick_params(colors=INK2, labelcolor=INK, labelsize=13)
cb.outline.set_edgecolor('0.6')
if not ALMA:
    cb.add_lines(cs)          # mark the contour levels on the colour bar
from matplotlib.transforms import Bbox
# one fixed crop (inches) for every mode, so the build steps register exactly on the slide
fig.savefig(out, dpi=150, facecolor=BGC, bbox_inches=Bbox([[0.22, 0.08], [12.50, 6.06]]))
print('saved', out, fig.get_size_inches() * 150)
