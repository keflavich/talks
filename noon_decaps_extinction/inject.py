import sys; sys.path.insert(0,'.')
import analyze, regress
from analyze import *
rng = np.random.default_rng(7)
_prep = analyze.prep
def prep_inj(cl, chi2max=10, D=None, frac=1.0):
    P = _prep(cl, chi2max, D)
    dtrue = P['d'] * np.exp(rng.normal(0, P['sig']))      # draw a "true" distance
    NH = P['nhi'] + 2*P['nh2']
    P['av'] = P['av'] + frac * AV_PER_NH * NH * (dtrue > P['D'])
    return P
for frac in [1.0, 0.3]:
    regress.prep = lambda cl, D=None, f=frac: prep_inj(cl, D=D, frac=f)
    print('--- injected', frac, 'x Bohlin (recovered value = injected + measured real signal)')
    for cl in ['C1', 'C2']: regress.run(cl, nshift=40)
