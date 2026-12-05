"""Recover N(HI) and N(H2) maps of Noon+2023 clouds C1, C2 from the raster
images embedded in their Fig. 1 (arXiv:2304.06356 source, C1C2C3CD.pdf)."""
import sys, numpy as np, pymupdf as fitz
pdf, out = sys.argv[1], sys.argv[2]
d = fitz.open(pdf); page = d[0]

def rgba(xref, smask):
    pm = fitz.Pixmap(d, xref)
    if pm.n != 3: pm = fitz.Pixmap(fitz.csRGB, pm)
    a = np.frombuffer(pm.samples, np.uint8).reshape(pm.h, pm.w, 3).astype(float)
    alpha = None
    if smask:
        sm = fitz.Pixmap(d, smask)
        alpha = np.frombuffer(sm.samples, np.uint8).reshape(sm.h, sm.w)
    return a, alpha

imgs = {im[7]: (im[0], im[1]) for im in page.get_images(full=True)}
def cbar(name, v0, v1):
    a, _ = rgba(*imgs[name]); row = a[a.shape[0] // 2]
    return row, np.linspace(v0, v1, row.shape[0])
# colorbar ranges from tick-label calibration (see notes)
cb_hi = cbar('I8', 0.5 - (163.8 - 88) / 203.6, 2.0 + (530 - 469.1) / 203.6)
cb_h2 = cbar('I9', 2 - (664.1 - 536) / 65.85, 12 + (1441 - 1322.6) / 65.85)

def invert(name, cb):
    a, alpha = rgba(*imgs[name]); cols, vals = cb
    dist = ((a[:, :, None, :] - cols[None, None]) ** 2).sum(-1)
    v = vals[dist.argmin(-1)]
    good = (alpha > 127) if alpha is not None else np.ones(v.shape, bool)
    v[~good] = 0.0       # below the 4/5 sigma masks of the paper
    return v * 1e20, good

# axis calibration: l at left/right image edge, b at top/bottom edge.
MINUS = 9.2  # half-width (pt) of the unicode minus not returned by text extraction
def axis(xpix_lo, xpix_hi, ticks_x, ticks_b):
    (x1, l1), (x2, l2) = ticks_x; s = (l2 - l1) / (x2 - x1)
    lL, lR = l1 + (xpix_lo - x1) * s, l1 + (xpix_hi - x1) * s
    (y1, b1), (y2, b2) = ticks_b; t = (b2 - b1) / (y2 - y1)
    return lL, lR, t, b1, y1

res = {}
# C1: image x 88.5..530.5, y 111.6..511.6
for cl, hi, h2, xt, yt, y0, y1 in [
    ('C1', 'I1', 'I2', ((123.15 - MINUS, -1.7), (511.6 - MINUS, -2.0)),
     ((151.35, -3.7), (503.55, -4.0)), 111.6, 511.6),
    ('C2', 'I4', 'I5', ((136.5 - MINUS, -2.3), (499.1 - MINUS, -2.6)),
     ((598.35, 5.70), (927.75, 5.40)), 549.0, 949.0)]:
    lL, lR, t, bref, yref = axis(88.5, 530.5, xt, yt)
    bT, bB = bref + (y0 - yref) * t, bref + (y1 - yref) * t
    nhi, mhi = invert(hi, cb_hi); nh2, mh2 = invert(h2, cb_h2)
    ny, nx = nhi.shape
    l = lL + (np.arange(nx) + 0.5) / nx * (lR - lL)
    b = bT + (np.arange(ny) + 0.5) / ny * (bB - bT)
    print(cl, 'l %.3f..%.3f b %.3f..%.3f' % (lL, lR, bT, bB), nhi.shape,
          'NHI max %.2e  NH2 max %.2e' % (nhi.max(), nh2.max()))
    res[cl + '_nhi'] = nhi; res[cl + '_nh2'] = nh2; res[cl + '_mh2'] = mh2
    res[cl + '_l'] = np.mod(l, 360); res[cl + '_b'] = b
np.savez(out, **res)
