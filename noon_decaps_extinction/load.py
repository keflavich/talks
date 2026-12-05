import numpy as np, glob
def load(cl, d='/tmp/claude-0/s/147542632975/scratchpad/data'):
    arrs = []
    for f in sorted(glob.glob(f'{d}/{cl}_*.csv')):
        a = np.genfromtxt(f, delimiter=',', names=True)
        arrs.append(a)
    return np.concatenate(arrs)
