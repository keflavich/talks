import numpy as np, warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from astropy.wcs import WCS; from astropy.coordinates import SkyCoord
from astropy import units as u, constants as c
from reproject import reproject_interp
from astropy.stats import mad_std
W='/Users/adam/work/w51/'
files={'F360M':(W+'jwst/jw06151-o001_t003_nircam_clear-f360m_i2d.fits',1),
 'N2H+ m0 (12m)':('/Users/adam/work/alma-imf/n2hpm0/W51-E_B3_spw0_12M_spw0.JvM.image.pbcor.fits.n2hp.m0.fits',0),
 'B3 cont 12m':(W+'alma/FITS/W51-E_B3_uid___A001_X1296_X10b_continuum_merged_12M_robust2_selfcal7_reclean_deeper.image.tt0.pbcor.fits',0),
 '7m cont':(W+'alma/FITS/7m/w51-cont-tclean.image.pbcor.fits',0),
 'SCUBA 850':(W+'scuba/combined850.fits',0),
 'ATLASGAL':(W+'ATLASGAL.49.5.fits',0)}
cen=SkyCoord('19h23m45.77s +14d29m50.5s'); pix=0.1
nx,ny=1100,490   # standard orientation: x=RA(east left), y=Dec ; field 110" in Dec -> ny? set below
w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[cen.ra.deg,cen.dec.deg]
w.wcs.cdelt=[-pix/3600,pix/3600]; NX,NY=490,1100; w.wcs.crpix=[NX/2+.5,NY/2+.5]
pts=SkyCoord(['19h23m44.89s +14d30m10.2s','19h23m45.67s +14d29m50.4s','19h23m46.25s +14d29m33.4s'])
px,py=w.world_to_pixel(pts)
yy,xx=np.mgrid[:NY,:NX]
def segdist(x0,y0,x1,y1):
    vx,vy=x1-x0,y1-y0; t=np.clip(((xx-x0)*vx+(yy-y0)*vy)/(vx*vx+vy*vy),0,1); return np.hypot(xx-x0-t*vx,yy-y0-t*vy)
d=np.minimum(segdist(px[0],py[0],px[1],py[1]),segdist(px[1],py[1],px[2],py[2]))*pix
fil=d<1.5; bg=(d>6)&(d<12)
out={}
for k,(f,e) in files.items():
    h=fits.open(f)[e]; data=np.squeeze(h.data); ww=WCS(h.header).celestial
    arr,_=reproject_interp((data,ww),w,shape_out=(NY,NX)); out[k]=arr
    print(f"{k:14s} fil={np.nanmedian(arr[fil]):.3g} bg={np.nanmedian(arr[bg]):.3g} madstd(bg)={mad_std(arr[bg],ignore_nan=True):.3g} unit={h.header.get('BUNIT')} bmaj={h.header.get('BMAJ',0)*3600:.1f}")
np.savez(__import__('sys').argv[1],w=w.to_header_string(),fil=fil,bg=bg,px=px,py=py,**{k.replace(' ','_').replace('(','').replace(')','').replace('+','p'):v for k,v in out.items()})
