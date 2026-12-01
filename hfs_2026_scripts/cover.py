import sys,warnings,numpy as np; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from astropy.coordinates import SkyCoord
pts=SkyCoord(['19h23m45.0s +14d30m20s','19h23m45.8s +14d29m55s','19h23m46.5s +14d29m30s'])
for f in open(sys.argv[1]).read().split('\n'):
    if not f: continue
    try:
        h=fits.getheader(f); w=WCS(h).celestial
        if not w.has_celestial: continue
        nx,ny=h['NAXIS1'],h['NAXIS2']
        x,y=w.world_to_pixel(pts)
        inside=((x>0)&(x<nx)&(y>0)&(y<ny)).sum()
        if inside==3:
            bm=h.get('BMAJ',np.nan)*3600; print(f"{bm:6.1f}\" {h.get('BUNIT','?'):10s} {h.get('NAXIS3',1):5d} {f}")
    except Exception as e: pass
