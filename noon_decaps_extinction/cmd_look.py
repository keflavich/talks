import numpy as np, glob, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
O='/tmp/claude-0/s/147542632975/scratchpad/obj/'
R = 1.217/0.959   # A_z / E(r-z), Schlafly & Finkbeiner 2011 DECam coefficients
fig, axes = plt.subplots(2, 3, figsize=(15, 10), dpi=110)
for row, cl in enumerate(['C1','C2']):
    s = np.concatenate([np.genfromtxt(f, delimiter=',', names=True) for f in sorted(glob.glob(O+cl+'_*.csv'))])
    np.save(cl+'_obj.npy', s)
    r, z, i, g = s['mean_mag_r'], s['mean_mag_z'], s['mean_mag_i'], s['mean_mag_g']
    good = np.isfinite(r)&np.isfinite(z)&(s['fracflux_avg_r']>0.6)&(s['fracflux_avg_z']>0.6)
    c = r - z; W = z - R*c
    print(cl, len(s), 'good', good.sum())
    for ax, (x, y, lab) in zip(axes[row], [(c, z, 'z'), (c, W, 'W = z - 1.27(r-z)'), (r-i, i-z, 'i-z')]):
        h = ax.hist2d(x[good], y[good], bins=300, range=[[0, 3.5] if lab!='i-z' else [0, 2], [12, 23] if lab!='i-z' else [0, 1.5]], cmap='Greys', norm=matplotlib.colors.LogNorm())
        if lab!='i-z': ax.invert_yaxis()
        ax.set_xlabel('r-z' if lab!='i-z' else 'r-i'); ax.set_ylabel(lab); ax.set_title(cl)
fig.tight_layout(); fig.savefig('cmd_look.png')
