"""Turn a figure drawn on a black canvas into one on a white canvas, leaving the data panels untouched.

usage:
    python whiten_canvas.py IN.png OUT.png --keep x0,y0,x1,y1 [--keep ...] [--cut x0,y0,x1,y1 ...] [--darken 0.7]

--keep   pixel boxes (inclusive, image coordinates, y down) whose contents are copied unchanged:
         image panels, colorbar interiors.
--cut    boxes inside a --keep region that should be whitened anyway (e.g. a black label box drawn on top of a panel).
--darken scale applied to colored canvas pixels (axis labels, arrows) so that light colors stay legible on white;
         1.0 keeps the hue and brightness as drawn.

Outside the kept boxes each pixel is treated as ink of opacity a = max(R,G,B)/255 drawn over black.
That ink is re-composited over white: neutral ink (white/gray text, lines) becomes black ink,
colored ink keeps its hue (times --darken). Antialiased edges therefore stay smooth.
Never overwrite the input: write a new file (convention: *_wb.png).

example (slide 78, Taehwa's W51-E B6 "1-to-many" figure; boxes measured from the frame lines):
    python whiten_canvas.py assets/Taehwa/W51EB6_OneToMany_labeled.png assets/Taehwa/W51EB6_OneToMany_labeled_wb.png \
        --keep 85,11,941,811 --keep 953,11,981,811 --keep 1112,11,1966,811 --keep 1979,11,2007,811 \
        --cut 795,155,1339,545 --darken 0.7
"""
import argparse, os
import numpy as np
from PIL import Image


def box(s):
    v = [int(t) for t in s.split(',')]
    assert len(v) == 4 and v[0] <= v[2] and v[1] <= v[3], s
    return v


def whiten(rgb, keep, cut, darken):
    c = rgb.astype(float)
    mx = c.max(2, keepdims=True)
    a = mx / 255.0                                  # ink opacity over black
    full = np.where(mx > 0, c / np.maximum(mx, 1e-9) * 255.0, 0.0)  # ink color at full opacity
    sat = (full.max(2, keepdims=True) - full.min(2, keepdims=True)) / 255.0
    w = np.clip((sat - 0.10) / 0.15, 0, 1)          # 0 = neutral ink -> black, 1 = colored ink -> keep hue
    ink = w * darken * full                         # neutral part maps to black (0)
    out = (1 - a) * 255.0 + a * ink
    out = np.clip(np.round(out), 0, 255).astype(np.uint8)

    m = np.zeros(rgb.shape[:2], bool)
    for x0, y0, x1, y1 in keep:
        m[y0:y1 + 1, x0:x1 + 1] = True
    for x0, y0, x1, y1 in cut:
        m[y0:y1 + 1, x0:x1 + 1] = False
    out[m] = rgb[m]
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('inp'); p.add_argument('out')
    p.add_argument('--keep', type=box, action='append', default=[])
    p.add_argument('--cut', type=box, action='append', default=[])
    p.add_argument('--darken', type=float, default=0.7)
    A = p.parse_args()
    assert os.path.abspath(A.inp) != os.path.abspath(A.out), 'refusing to overwrite the input'
    assert not os.path.exists(A.out) or A.out.endswith('_wb.png'), 'output exists and is not a _wb file: ' + A.out
    im = Image.open(A.inp)
    if im.mode in ('RGBA', 'LA', 'P'):
        im = im.convert('RGBA')
        assert np.asarray(im)[..., 3].min() == 255, 'input has transparency: it already shows the slide background'
    rgb = np.asarray(im.convert('RGB'))
    Image.fromarray(whiten(rgb, A.keep, A.cut, A.darken)).save(A.out)
    print('wrote', A.out, rgb.shape[1], 'x', rgb.shape[0])
