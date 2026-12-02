"""Run ON HIPERGATOR (reads Taehwa Yoo's notebooks and data there; writes nothing on HPG, prints a CSV to stdout).

Exports, for the bonus slides after 34 of hfs_extreme_2026.html (make_ostar_candidate_maps.py), the O- and B-band sources of
Taehwa's v5 NIRCam catalog with his own selection code: the code cells of
/blue/adamginsburg/t.yoo/w51_nircam/analysis/plots_for_paper/lower_branch_ob_cmd.ipynb (cell 1, and cell 3 up to the
spectroscopic match), which made the CMD on slide 3 (yoo_inprep_cmd_v5_source.png panel b: final_catalog_v5_cfit_cut_lwq_forced,
lower branch, M_iso > 10 Msun; O 67, B 127).  2026-12-02.

His populations (paper_figures.ipynb cell 3): embedded = A_V (F162M vs F162M-F210M, CT06 to the 1 Myr PARSEC track) > 12 and
not on ATLASGAL 870 um < 1.5 Jy/beam (background); lower branch = F360M-F480M <= 0.15 + 0.25 (F162M-F210M), upper branch = redder
(IR excess at >~4 um).  Added here with the same cuts: 'untested' = embedded, but no F360M or no F480M, so the branch test cannot
be made (these are not on his CMD).  Mass: his iso_mass (paper rule) on F162M, F162M-F210M for every class.
O band: M >= M_OB (1 Myr track mass at the Martins+05 O9.5V luminosity, 20.2 Msun); B band: 10 Msun to M_OB.

Run (from the laptop, on a compute node; 2026-12-02 result: O band lower 67 / upper 42 / untested 10, B band 127 / 93 / 8):
  ssh hpg '/opt/slurm/bin/srun --account=adamginsburg --qos=adamginsburg --mem=24G --cpus-per-task=2 --time=00:25:00 \
      --chdir=/tmp /blue/adamginsburg/adamginsburg/miniconda3/envs/python312/bin/python -' \
      < hfs_2026_scripts/export_yoo_v5_ob_classes.py > hfs_2026_scripts/data/yoo_v5_ob_classes.csv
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

NBDIR = '/blue/adamginsburg/t.yoo/w51_nircam/analysis/plots_for_paper'
nb = json.load(open(f'{NBDIR}/lower_branch_ob_cmd.ipynb'))
src1 = ''.join(nb['cells'][1]['source'])
src3 = ''.join(nb['cells'][3]['source'])
assert "V5 = '/orange/adamginsburg/w51/TaehwaYoo/jwst_w51/catalogs/final_catalog_v5_cfit_cut_lwq_forced.fits'" in src1
CUT = '# spectroscopically classified'
assert src3.count(CUT) == 1 and 'lower5 = ' in src3[:src3.index(CUT)]
# paper_figures.ipynb sets astroquery.cache_conf.cache_timeout = None ("never expire"); the astroquery in the HPG python312 env
# then fails in timedelta(seconds=None): give None its intended meaning
import datetime
import astroquery.query
astroquery.query.timedelta = lambda seconds=None, **kw: (datetime.timedelta.max if seconds is None
                                                         else datetime.timedelta(seconds=seconds, **kw))
# his notebooks read /home/t.yoo/parsec_av0.txt, which other HPG users cannot read; use the copy in his analysis directory
# (the O 67 / B 127 assert below checks that the result still matches his CMD card)
import astropy.io.ascii
import astropy.io.ascii.connect as _aconn
import astropy.io.ascii.ui as _aui
REMAP = {'/home/t.yoo/parsec_av0.txt': '/blue/adamginsburg/t.yoo/w51_nircam/analysis/parsec_av0.txt'}
_aread = astropy.io.ascii.read


def _read_remapped(table, *a, **k):          # Table.read(..., format='ascii...') and ascii.read both come through here
    return _aread(REMAP.get(str(table), table) if isinstance(table, (str, os.PathLike)) else table, *a, **k)


astropy.io.ascii.read = _aconn.read = _aui.read = _read_remapped  # connect.io_read may import ui.read at call time
ns = {'__name__': 'lower_branch_ob_cmd'}
log = io.StringIO()
with mock.patch.object(plt, 'savefig'), mock.patch.object(plt, 'show'), redirect_stdout(log):
    exec(compile(src1, 'lower_branch_ob_cmd.ipynb cell 1', 'exec'), ns)
    exec(compile(src3[:src3.index(CUT)], 'lower_branch_ob_cmd.ipynb cell 3', 'exec'), ns)
print(log.getvalue(), file=sys.stderr)

v5, mag5, c5, av5, fg5, bg5, lower5 = (ns[k] for k in ('v5', 'mag5', 'c5', 'av5', 'fg5', 'bg5', 'lower5'))
flag5, iso_mass, M_MIN, M_OB = ns['flag5'], ns['iso_mass'], ns['M_MIN'], ns['M_OB']
col34 = mag5['f360m'] - mag5['f480m']
line = ns['BRANCH_INTERCEPT'] + ns['BRANCH_SLOPE'] * c5
emb = (av5 > ns['AV_FG']) & ~fg5 & ~bg5
upper5 = (col34 > line) & emb
untested5 = ~np.isfinite(col34) & emb
assert not (lower5 & upper5).any() and not (lower5 & untested5).any() and not (upper5 & untested5).any()
assert (lower5 == ((col34 <= line) & emb)).all()
M = np.full(len(v5), np.nan)
fin = np.isfinite(c5) & np.isfinite(mag5['f162m'])
M[fin] = iso_mass(c5[fin], mag5['f162m'][fin])
inO, inB = M >= M_OB, (M >= M_MIN) & (M < M_OB)
new = ns['new']
assert (lower5 & inO).sum() == new['O'].sum() and (lower5 & inB).sum() == new['B'].sum(), \
    ((lower5 & inO).sum(), new['O'].sum(), (lower5 & inB).sum(), new['B'].sum())
forced = np.any([flag5[b] == 'forced' for b in ('f162m', 'f210m', 'f360m', 'f480m')], axis=0)
sel = (lower5 | upper5 | untested5) & (inO | inB)
cls = np.where(lower5, 'lower', np.where(upper5, 'upper', 'untested'))
sky = v5['skycoord_ref']
print('# Taehwa Yoo v5 NIRCam catalog (final_catalog_v5_cfit_cut_lwq_forced), O/B-band sources by branch; '
      'export_yoo_v5_ob_classes.py, M_OB = %.2f, M_MIN = %g' % (M_OB, M_MIN))
print('row,ra,dec,f162m,f210m,f360m,f480m,av,mass,band,branch,forced')
for i in np.flatnonzero(sel):
    print('%d,%.7f,%.7f,%.3f,%.3f,%.3f,%.3f,%.1f,%.1f,%s,%s,%d' % (
        i, sky.ra.deg[i], sky.dec.deg[i], mag5['f162m'][i], mag5['f210m'][i], mag5['f360m'][i], mag5['f480m'][i],
        av5[i], M[i], 'O' if inO[i] else 'B', cls[i], forced[i]))
for b, m in [('O', inO), ('B', inB)]:
    print('%s band: lower %d, upper %d, untested %d' % (b, (m & lower5).sum(), (m & upper5).sum(), (m & untested5).sum()),
          file=sys.stderr)
