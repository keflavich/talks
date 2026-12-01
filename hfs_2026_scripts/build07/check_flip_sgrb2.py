import warnings; warnings.filterwarnings('ignore')
import numpy as np, pyavm
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from reproject import reproject_interp
Image.MAX_IMAGE_PIXELS=None
hd=fits.open('/Users/adam/work/sgrb2/jwst/jw05365-o002_t002_miri_f770w_i2d.fits')['SCI']
ref=np.nan_to_num(hd.data); wref=WCS(hd.header)
# downsample ref grid x2 for speed
from astropy.nddata import block_reduce
def score(a,b):
    m=np.isfinite(a)&np.isfinite(b)&(b>0)
    a=np.arcsinh(np.clip(a[m],0,None)); b=np.arcsinh(b[m]/np.percentile(b[m],90))
    return round(float(np.corrcoef(a,b)[0,1]),3), int(m.sum())
for f,ch in [('/Users/adam/work/sgrb2/jwst/SgrB2_RGB_2550-1280-770.png',2),('/Users/adam/work/sgrb2/jwst/SgrB2_RGB_480-410-360.png',0),('/Users/adam/work/sgrb2/jwst/SgrB2_RGB_210-187-182.png',0)]:
    im=Image.open(f); avm=pyavm.AVM.from_image(f)
    arr=np.asarray(im.convert('RGB'))[:,:,ch].astype(float)
    w=avm.to_wcs(target_shape=arr.shape[::-1]) if 'target_shape' in avm.to_wcs.__code__.co_varnames else avm.to_wcs()
    # subsample image x4 for speed: adjust WCS via slicing
    step=4
    for name,a in [('as-is',arr),('flipud',np.flipud(arr))]:
        sub=a[::step,::step]; ws=w[::step,::step]
        out,_=reproject_interp((sub,ws),wref,shape_out=ref.shape)
        print(f.split('/')[-1], name, score(out,ref))
