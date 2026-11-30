"""Make a valid FITS aspect solution from a truncated pcadf*_asol1.fits.gz (slow network: the archive downloads keep
dropping).  Keeps the complete rows only and sets NAXIS2 to match.  The aspect histogram then samples only the first part
of the observation; the dither pattern repeats every ~700-1000 s, so the ARF shape is barely affected (checked for IRS2E,
ObsID 3711: 80% of the rows vs the full file, ARF equal to 5e-5).  Used by irs2e_chandra_extract.sh, 2026-11-30.
usage: python -I chandra_salvage_asol.py <truncated .fits.gz> <out .fits>
"""
import sys, zlib

src, out = sys.argv[1], sys.argv[2]
raw = open(src, 'rb').read()
d = zlib.decompressobj(16 + zlib.MAX_WBITS)
buf = d.decompress(raw)                                   # stops quietly at the truncation point
print(f'{src}: {len(raw)} gz bytes -> {len(buf)} FITS bytes')


def header_end(b, start):
    """byte offset just past the header that starts at `start`, and the header cards"""
    i = start
    while True:
        blk = b[i:i + 2880]
        cards = [blk[k:k + 80].decode('ascii', 'replace') for k in range(0, 2880, 80)]
        i += 2880
        if any(c.startswith('END     ') or c.rstrip() == 'END' for c in cards):
            return i


def key(b, start, end, name):
    for k in range(start, end, 80):
        c = b[k:k + 80].decode('ascii', 'replace')
        if c.startswith(name.ljust(8) + '='):
            return k, c
    raise KeyError(name)


p_end = header_end(buf, 0)                                # primary HDU: NAXIS = 0, no data
e_end = header_end(buf, p_end)
_, c1 = key(buf, p_end, e_end, 'NAXIS1'); n1 = int(c1[10:30])
k2, c2 = key(buf, p_end, e_end, 'NAXIS2'); n2 = int(c2[10:30])
_, cp = key(buf, p_end, e_end, 'PCOUNT'); assert int(cp[10:30]) == 0
nrow = min(n2, (len(buf) - e_end) // n1)
print(f'row {n1} bytes; header says {n2} rows, {nrow} complete ({100 * nrow / n2:.0f}%)')
card = f'NAXIS2  = {nrow:20d} / rows salvaged from a truncated file'.ljust(80).encode('ascii')
assert len(card) == 80
hdr = bytearray(buf[:e_end]); hdr[k2:k2 + 80] = card
data = buf[e_end:e_end + nrow * n1]
pad = (-len(data)) % 2880
open(out, 'wb').write(bytes(hdr) + data + b'\0' * pad)
print('wrote', out)
