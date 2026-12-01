import warnings; warnings.filterwarnings('ignore')
import numpy as np, sys
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord
from reproject import reproject_interp
NX,NY=920,837; PCPX=2.0/NX
c=SkyCoord('19h23m40.384s','+14d31m03.35s')
w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=[c.ra.deg,c.dec.deg]; w.wcs.crpix=[(NX+1)/2,(NY+1)/2]
s=PCPX/5400*206264.806/3600; w.wcs.cdelt=[-s,s]
tiles=[]
for f in ['f560w','f770w','f1000w','f1280w','f2100w']:
    hd=fits.open(f'/Users/adam/work/w51/jwst/jw06151-o002_t001_miri_{f}_i2d.fits')['SCI']
    d,_=reproject_interp((hd.data,WCS(hd.header)),w,shape_out=(NY,NX)); d=np.flipud(d)
    nanfrac=np.isnan(d).mean(); 
    lo,hi=np.nanpercentile(d,1),np.nanpercentile(d,99.7)
    x=np.clip(np.arcsinh(np.clip((d-lo)/(hi-lo),0,None)/0.08)/np.arcsinh(1/0.08),0,1)
    rgb=np.stack([x*255]*3,-1); rgb[np.isnan(d)]=[255,0,0]   # NaN in red
    print(f,'nan frac',round(nanfrac,4),'min',np.nanmin(d),'p1',round(lo,1),'p99.7',round(hi,1),'max',np.nanmax(d))
    tiles.append(Image.fromarray(rgb.astype(np.uint8)).resize((460,419)))
W=Image.new('RGB',(5*465,419),'white')
for i,t in enumerate(tiles): W.paste(t,(i*465,0))
W.save('out/miri_raw_w51.jpg',quality=85)
