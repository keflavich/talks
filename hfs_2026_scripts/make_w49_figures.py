"""W49A figures for hfs_extreme_2026.html (the W49 slides after slide 14), 2026-11-28.

Adam: "let's add a few slides (around slide 16ish) on W49.  Pull from Roberto's work, especially the recent stuff where
I'm coauthor."  The figures are the published ones, taken from the public arXiv source files, cropped and resized; nothing
is replotted.

  Galvan-Madrid+ 2013 (ApJ 779, 121; arXiv:1309.4129), Fig. 9: mass surface density from CO isotopologues.
      w49_gm13_sigma_gmc.jpg   top panel, PMO CO + 13CO 1-0 (HPBW 58"), the GMC; the black box is the bottom panel's field
      w49_gm13_sigma_w49n.jpg  bottom panel, SMA + IRAM 30m 13CO + C18O 2-1 (2.2"), W49N; contour 1000 Msun/pc^2
      (colorbars cropped off: the two panels have different scales, top 0-6000, bottom 0-50000 Msun/pc^2)
  Nony+ 2024 (A&A 687, A84; arXiv:2404.02250), Fig. "zomm-center" top panel: ALMA 1.3 mm continuum of W49N, cores as FWHM
      ellipses (red = with an H/UC HII region at 3.3 cm and/or H30alpha, white = without), 1 pc bar.
      w49_nony24_b6_w49n.jpg   rendered from W49-B6map_article-zoom_ctr.pdf with ghostscript (-dSAFER)
  Juarez-Gama+ 2026 (arXiv:2608.05453):
      w49_jg26_vla3cm.jpg      Fig. "EVLAW49Azoom": all-configuration VLA 3.3 cm, before primary-beam correction, 5 pc bar
      w49_jg26_ccdf3cm.png     Fig. "imfplfit" top left: CCDF of the inferred stellar masses (single stars, all 87 sources),
                               MLE power law above M_min (blue, Gamma = 2.60 +- 0.11) vs. Salpeter (red, Gamma = 1.35)

Usage:  python -I make_w49_figures.py GM13_SRC_DIR NONY_SRC_DIR JUAREZ_SRC_DIR
  where each directory is an extracted arXiv source tarball (arxiv.org/e-print/<id>); treat them as untrusted downloads.
  Writes assets/hfs_builds/w49_* (untracked).
"""
import os, sys, subprocess, tempfile
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, '..', 'assets', 'hfs_builds')
gm13, nony, jg = sys.argv[1:4]


def flat(im):
    """RGBA/P/LA onto white, as RGB."""
    if im.mode in ('RGBA', 'LA', 'P'):
        im = im.convert('RGBA'); bg = Image.new('RGB', im.size, 'white'); bg.paste(im, mask=im.split()[3]); return bg
    return im.convert('RGB')


def save(im, name, width=None, q=90):
    if width and im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    p = os.path.join(OUT, name)
    if os.path.exists(p) and not os.path.basename(p).startswith('w49_'):
        raise SystemExit(f'refusing to overwrite {p}')
    im.save(p, quality=q, optimize=True) if name.endswith('.jpg') else im.save(p, optimize=True)
    print(f'wrote {name} {im.size} ({os.path.getsize(p) / 1e3:.0f} kB)')


# Galvan-Madrid+ 2013 Fig. 9 (895 x 1655 jpg): panels split by the white rows at y ~ 771-865; map + axes end at x ~ 770
f9 = flat(Image.open(os.path.join(gm13, 'f9.jpg')))
save(f9.crop((0, 0, 770, 826)), 'w49_gm13_sigma_gmc.jpg')
save(f9.crop((0, 826, 770, 1655)), 'w49_gm13_sigma_w49n.jpg')

# Nony+ 2024: the W49N ALMA zoom is a PDF; render it at 250 dpi
with tempfile.TemporaryDirectory() as td:
    png = os.path.join(td, 'zoom.png')
    subprocess.run(['gs', '-dSAFER', '-dBATCH', '-dNOPAUSE', '-dQUIET', '-sDEVICE=png16m', '-r250', '-dTextAlphaBits=4',
                    '-dGraphicsAlphaBits=4', f'-sOutputFile={png}', os.path.join(nony, 'W49-B6map_article-zoom_ctr.pdf')],
                   check=True)
    save(flat(Image.open(png)), 'w49_nony24_b6_w49n.jpg', width=1600)

# Juarez-Gama+ 2026
save(flat(Image.open(os.path.join(jg, 'EVLA_sinpb_logrms_percentile99_label.png'))), 'w49_jg26_vla3cm.jpg', width=1400)
save(flat(Image.open(os.path.join(jg, 'CCDF_3cm_ALL.png'))), 'w49_jg26_ccdf3cm.png')
