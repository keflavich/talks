"""Print the GTC CMD-band candidates (make_gtc_cmd_count.py selection) as a Python literal
GTC = [(row, ra, dec), ...], to prepend to export_yoo_v5_av_at_gtc.py on HiPerGator.  2026-12-02.

All stars in the FOV with good H, Ks that deredden into the O or B band, including the J-tested IR-excess ones (on the
slide-20 map), so the JWST check covers everything either GTC slide shows.  Positions are from the public Dawson+ 2025 MRT.
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, 'make_gtc_cmd_count.py')).read()
G = {'__file__': os.path.join(HERE, 'make_gtc_cmd_count.py'), '__name__': 'gtc_cmd'}
exec(compile(src[:src.index('# ---- figure')], 'make_gtc_cmd_count.py', 'exec'), G)
sel = G['ok'] & G['foot'] & ~G['fgav'] & (G['Q'] >= G['QTOP']) & (G['Q'] <= G['Q10'])
sc = G['sc']
print('GTC = [' + ', '.join('(%d, %.7f, %.7f)' % (i, sc.ra.deg[i], sc.dec.deg[i]) for i in np.flatnonzero(sel)) + ']')
