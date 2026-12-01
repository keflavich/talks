import warnings; warnings.filterwarnings('ignore')
import numpy as np, cv2
from PIL import Image
from astropy.io import fits
Image.MAX_IMAGE_PIXELS=None
png=np.asarray(Image.open('/Users/adam/work/w51/jwst/w51_RGB_480-410-405.png').convert('RGB'))[:,:,0].astype(np.float32)
d=fits.getdata('/Users/adam/work/w51/jwst/jw06151-o001_t003_nircam_clear-f480m_i2d.fits','SCI').astype(np.float32)
print(png.shape, d.shape)
d=np.nan_to_num(d); d=np.arcsinh(np.clip(d,0,None)/np.nanpercentile(d,90))
def cc(a,b):
    a=cv2.resize(a,(a.shape[1]//8,a.shape[0]//8)); b=cv2.resize(b,(b.shape[1]//8,b.shape[0]//8))
    a=(a-a.mean())/a.std(); b=(b-b.mean())/b.std(); return float((a*b).mean())
ny=min(png.shape[0],d.shape[0]); nx=min(png.shape[1],d.shape[1])
for name,arr in [('as-is',png),('flipud',np.flipud(png)),('fliplr',np.fliplr(png)),('rot180',png[::-1,::-1])]:
    print(name, round(cc(arr[:ny,:nx],d[:ny,:nx]),3))
