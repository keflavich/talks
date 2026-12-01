"""W51 star-formation-history slide (hfs_extreme_2026.html, after the "not vetted" placeholder), 2026-11-29.
Crops of figures from Taehwa Yoo's unpublished JWST paper II draft (Overleaf, /Users/adam/work/w51/Yoo2026JWST2/),
"YSO selection with JWST NIRCam photometry in massive stellar protoclusters". Tracked since 2026-11-30 (Adam: GO 6151 and GO 5365 are public; "Taehwa's unpublished work is OK to share"; "The Sgr B2 RGB images / filaments are OK to share").

Adam: "add, just after my new placeholder "below here has not been vetted", slides that summarize the star formation
histories of the regions as we've learned from Nazar and Taehwa's work ... we may need to include some more material from
/Users/adam/work/w51/Yoo2026JWST2/"

Nothing is replotted; the draft's PNGs are cropped (frame lines found by scanning for dark rows/columns) and resized.
  yoo_inprep_popmap2_lower_upper.jpg  figs/pop_map2.png, left column, top two rows (number density of the lower branch =
                                      no 4.8 um excess, and the upper branch = excess) with its colorbar; RA tick labels
                                      cropped.  Same orientation as the draft's overview figure (north to the left, per its text);
                                      the small 870 um bullseye is W51-IRS2, the larger one W51-E (matched against overview.png).
  yoo_inprep_diskfrac_vs_age.png      figs/disk_fraction_vs_clusters.png, panel (b): disk fraction vs. age for other
                                      clusters, W51 band 48-66%.
Writes into assets/hfs_builds/ (dropbox_only/hfs_extreme_assets/ until 2026-11-30).
"""
import os
from PIL import Image

Image.MAX_IMAGE_PIXELS = None
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..'))
OUT = os.path.join(ROOT, 'assets', 'hfs_builds')
Y = '/Users/adam/work/w51/Yoo2026JWST2/figs/'


def flat(p):
    im = Image.open(p).convert('RGBA'); bg = Image.new('RGBA', im.size, (255, 255, 255, 255)); bg.alpha_composite(im)
    return bg.convert('RGB')


def save(im, name, width):
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    p = os.path.join(OUT, name)
    im.save(p, quality=90, optimize=True) if name.endswith('.jpg') else im.save(p, optimize=True)
    print(f'wrote {os.path.relpath(p, ROOT)} {im.size} ({os.path.getsize(p) / 1e3:.0f} kB)')


# pop_map2.png (4335 x 3350): colorbar box y 256-305; panel rows y 385-1284, 1273-2173, 2162-3062; left column x 295-2308
save(flat(Y + 'pop_map2.png').crop((296, 0, 2252, 2174)), 'yoo_inprep_popmap2_lower_upper.jpg', 1000)   # right edge at x 2252: drops the right column's y ticks that poke into this one
# disk_fraction_vs_clusters.png (2213 x 3264): panel (b) frame y 1671-3004, x 379-2189; keep its axis labels
save(flat(Y + 'disk_fraction_vs_clusters.png').crop((0, 1630, 2213, 3264)), 'yoo_inprep_diskfrac_vs_age.png', 900)
