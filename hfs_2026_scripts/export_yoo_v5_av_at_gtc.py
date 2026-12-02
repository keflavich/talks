"""Run ON HIPERGATOR, with GTC = [(row, ra, dec), ...] prepended (gtc_band_coords.py); prints a CSV to stdout, writes
nothing on HPG.  2026-12-02.

Adam (2026-12-02): "let's remove the stars from the GTC sample that fail the JWST-derived extinction cut; these are
foreground sources and can be excluded now that we know better where to put the cut."

For each GTC CMD-band candidate, every source of Taehwa Yoo's v5 NIRCam catalog within 0.6" with his A_V and population
flags, computed by his own code (lower_branch_ob_cmd.ipynb cells 1 and 3, as in export_yoo_v5_ob_classes.py): A_V from
F162M vs F162M - F210M, CT06 MWLoc, onto the 1 Myr straight-line isochrone; foreground = A_V < AV_FG (12); background =
ATLASGAL 870 um < 1.5 Jy/beam and not foreground.

Run (from the laptop, on a compute node):
  ( ~/mambaforge/envs/py312/bin/python -I hfs_2026_scripts/gtc_band_coords.py; cat hfs_2026_scripts/export_yoo_v5_av_at_gtc.py ) | \
    ssh hpg '/opt/slurm/bin/srun --account=adamginsburg --qos=adamginsburg --mem=24G --cpus-per-task=2 --time=00:25:00 \
      --chdir=/tmp /blue/adamginsburg/adamginsburg/miniconda3/envs/python312/bin/python -' \
    > hfs_2026_scripts/data/yoo_v5_av_at_gtc_cands.csv
"""
import io
import json
import os
import sys
from contextlib import redirect_stdout
from unittest import mock

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import astropy.units as u
from astropy.coordinates import SkyCoord, search_around_sky

NBDIR = '/blue/adamginsburg/t.yoo/w51_nircam/analysis/plots_for_paper'
nb = json.load(open(f'{NBDIR}/lower_branch_ob_cmd.ipynb'))
src1 = ''.join(nb['cells'][1]['source'])
src3 = ''.join(nb['cells'][3]['source'])
CUT = '# spectroscopically classified'
assert src3.count(CUT) == 1 and 'fg5 = ' in src3[:src3.index(CUT)]
# the same two environment fixes as export_yoo_v5_ob_classes.py (astroquery cache_timeout=None; /home/t.yoo isochrone copy)
import datetime
import astroquery.query
astroquery.query.timedelta = lambda seconds=None, **kw: (datetime.timedelta.max if seconds is None
                                                         else datetime.timedelta(seconds=seconds, **kw))
import astropy.io.ascii
import astropy.io.ascii.connect as _aconn
import astropy.io.ascii.ui as _aui
REMAP = {'/home/t.yoo/parsec_av0.txt': '/blue/adamginsburg/t.yoo/w51_nircam/analysis/parsec_av0.txt'}
_aread = astropy.io.ascii.read


def _read_remapped(table, *a, **k):
    return _aread(REMAP.get(str(table), table) if isinstance(table, (str, os.PathLike)) else table, *a, **k)


astropy.io.ascii.read = _aconn.read = _aui.read = _read_remapped
ns = {'__name__': 'lower_branch_ob_cmd'}
log = io.StringIO()
with mock.patch.object(plt, 'savefig'), mock.patch.object(plt, 'show'), redirect_stdout(log):
    exec(compile(src1, 'lower_branch_ob_cmd.ipynb cell 1', 'exec'), ns)
    exec(compile(src3[:src3.index(CUT)], 'lower_branch_ob_cmd.ipynb cell 3', 'exec'), ns)
print(log.getvalue(), file=sys.stderr)
assert ns['new']['O'].sum() == 67 and ns['new']['B'].sum() == 127     # still the slide-3 card's selection

v5, mag5, av5, fg5, bg5 = (ns[k] for k in ('v5', 'mag5', 'av5', 'fg5', 'bg5'))
sky = v5['skycoord_ref']
g = SkyCoord([r[1] for r in GTC] * u.deg, [r[2] for r in GTC] * u.deg)
ig, ij, sep, _ = search_around_sky(g, sky, 0.6 * u.arcsec)          # ig into GTC, ij into v5
print('# Taehwa Yoo v5 NIRCam sources within 0.6" of the GTC CMD-band candidates; export_yoo_v5_av_at_gtc.py; AV_FG = %g, BG_870 = %g'
      % (ns['AV_FG'], ns['BG_870']))
print('gtc_row,v5_row,sep_arcsec,f162m,f210m,av,foreground,background')
for a, b, s in sorted(zip(ig, ij, sep.arcsec)):
    print('%d,%d,%.3f,%.3f,%.3f,%.2f,%d,%d' % (GTC[a][0], b, s, mag5['f162m'][b], mag5['f210m'][b], av5[b], fg5[b], bg5[b]))
print('GTC candidates %d; with a v5 source within 0.6": %d' % (len(GTC), len(set(ig))), file=sys.stderr)
