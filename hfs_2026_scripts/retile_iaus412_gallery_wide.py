"""Re-tile the IAUS 412 gallery builds (make_iaus412_gallery.py; 5 x 4 panels on a 1792 x 1344 canvas for a 4:3 slide)
onto a 2:1 canvas for the wide (1536 x 768) version of hfs_extreme_2026.html: 7 x 3 panels plus the colorbar.

(2026-11-30) The Mysuru screen is ~2:1 and the audience's heads hide its lower part, so the regions this talk is about
go in the top row: distance increases UPWARD (row 3 = nearest seven, row 2 = the next seven, row 1 = the farthest six,
each row left to right in increasing distance).  W51 stays left of Sgr B2, as on slide 2.

The panels are cut from the existing builds, not re-rendered (re-rendering needs the HiPS cut-outs), so the labels,
beam circles and the 5 pc bar (in the Taurus panel) come along unchanged.  Source grid: 330 px panels at a 338 px
pitch, origin (0, 0); colorbar strip x >= 1682.  Output canvas 2472 x 1236 (2:1), shown at 1536 x 768 (x 0.621359):
panels 205.05 px on the slide.

Slide geometry printed at the end (slide px): every panel's top-left corner, for the CSS of slide 1.

Usage: python retile_iaus412_gallery_wide.py IN_DIR OUT_DIR
  reads  IN_DIR/iaus412_gallery_{1_authors,2_regions,3_common,4_w49res}.png
  writes OUT_DIR/iaus412_gallery_{...}_wide.png
"""
import sys
from PIL import Image

NAMES = ['Taurus B211/B213', 'Musca', 'Orion A ISF', 'Serpens South', 'IC 5146 Streamer', 'Cepheus A', 'NGC 2316',
         'DR21 ridge', 'Rosette', 'W33', 'S309 / Bochum 6', 'G328.307+0.423', 'G318.049+0.086', 'G148.24+0.41 hub',
         'Sh 2-284 (NW rim)', 'W51', 'W43-MM1', 'Sgr B2', 'IRAS 19520+2759', 'W49A']   # source order (5 x 4, by distance)
P, PITCH = 330, 338
CW, CH = 2472, 1236            # output canvas (2:1)
SCALE = 1536 / CW              # canvas px -> slide px
X0 = 10                        # left margin (canvas px); grid + colorbar = 7*338 - 8 + 12 + 82 = 2452


def layout():
    """index in NAMES -> (row, col) in the 7 x 3 grid: row 0 = farthest six, row 2 = nearest seven."""
    rows = [list(range(14, 20)), list(range(7, 14)), list(range(0, 7))]
    return {i: (r, c) for r, idx in enumerate(rows) for c, i in enumerate(idx)}


def main(indir, outdir):
    pos = layout()
    for b in ['1_authors', '2_regions', '3_common', '4_w49res']:
        src = Image.open(f'{indir}/iaus412_gallery_{b}.png').convert('RGBA')
        out = Image.new('RGBA', (CW, CH), (255, 255, 255, 255))
        for i, (r, c) in pos.items():
            sr, sc = divmod(i, 5)
            tile = src.crop((sc * PITCH, sr * PITCH, sc * PITCH + P, sr * PITCH + P))
            out.paste(tile, (X0 + c * PITCH, r * PITCH))
        cbar = src.crop((1682, 0, 1792, 1344))
        if cbar.convert('L').getextrema()[0] < 250:          # builds 3-4 have a colorbar; 1-2 do not
            h = 3 * PITCH - 8
            cbar = cbar.resize((round(110 * h / 1344), h), Image.LANCZOS)
            out.paste(cbar, (X0 + 7 * PITCH + 4, 0))
        out.save(f'{outdir}/iaus412_gallery_{b}_wide.png')
    for i, (r, c) in sorted(pos.items(), key=lambda kv: kv[1]):
        print(f'{NAMES[i]:20s} row {r} col {c}: slide ({(X0 + c * PITCH) * SCALE:.2f}, {r * PITCH * SCALE:.2f}), '
              f'size {P * SCALE:.2f}')


if __name__ == '__main__':
    main(*sys.argv[1:3])
