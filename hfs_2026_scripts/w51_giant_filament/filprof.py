import sys,numpy as np; S=sys.argv[1]
from astropy import constants as c
z=dict(np.load(S+'/filfield.npz')); P=z['P']; sh=z['f360m'].shape
yy,xx=np.mgrid[:sh[0],:sh[1]]
best=np.full(sh,np.inf); sgn=np.zeros(sh); along=np.zeros(sh)
L0=0
for i in range(len(P)-1):
    a,b=P[i],P[i+1]; v=b-a; t=np.clip(((xx-a[0])*v[0]+(yy-a[1])*v[1])/(v@v),0,1)
    dx,dy=xx-a[0]-t*v[0],yy-a[1]-t*v[1]; dd=np.hypot(dx,dy); m=dd<best
    best[m]=dd[m]; sgn[m]=np.sign(v[0]*dy-v[1]*dx)[m]; along[m]=(L0+t*np.hypot(*v))[m]; L0+=np.hypot(*v)
off=best*sgn*0.125; along*=0.125
print('length arcsec',L0*0.125)
inner=(along>3)&(along<L0*0.125-3)
inner&=np.isfinite(z['b3'])&np.isfinite(z['n2hp'])
print('covered length', np.ptp(along[inner&(best*0.125<1)]))
bins=np.arange(-15,15.01,0.5); cen=0.5*(bins[1:]+bins[:-1])
prof={}
for k in ['f210m','f360m','f480m','n2hp','b3','scuba850','atlasgal']:
    a=z[k]; p=[np.nanmean(a[inner&(off>=lo)&(off<hi)]) for lo,hi in zip(bins[:-1],bins[1:])]; prof[k]=np.array(p)
    print(k, ' '.join(f'{v:.3g}' for v in prof[k][::4]))
np.savez(S+'/filprof.npz',cen=cen,off=off,along=along,inner=inner,**prof)
