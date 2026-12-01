import warnings; warnings.filterwarnings('ignore')
import numpy as np, pyavm, sys
from PIL import Image
from astropy.io import fits
from astropy.wcs import WCS
from reproject import reproject_interp
Image.MAX_IMAGE_PIXELS=None
hd=fits.open('/Users/adam/work/sgrb2/jwst/jw05365-o002_t002_miri_f770w_i2d.fits')['SCI']
ref=np.nan_to_num(hd.data)[::2,::2]; wref=WCS(hd.header)[::2,::2]
def score(a,b):
    m=np.isfinite(a)&np.isfinite(b)&(b>0)
    if m.sum()<1000: return -9
    return round(float(np.corrcoef(a[m],np.arcsinh(b[m]/np.percentile(b[m],90)))[0,1]),3)
f=sys.argv[1]
avm=pyavm.AVM.from_image(f); S=avm.Spatial
arr=np.asarray(Image.open(f).convert('L')).astype(float)
step=4; res=[]; s=abs(S.Scale[0])
for th in sorted(set([round(x%360,3) for x in [S.Rotation, -S.Rotation, 180+S.Rotation, 180-S.Rotation]])):
  for sx in (1,-1):
    for flip in (0,1):
        w=WCS(naxis=2); w.wcs.ctype=['RA---TAN','DEC--TAN']; w.wcs.crval=S.ReferenceValue; w.wcs.crpix=S.ReferencePixel
        c,sn=np.cos(np.radians(th)),np.sin(np.radians(th)); dx=sx*s; dy=s
        w.wcs.cd=np.array([[dx*c,-dy*sn],[dx*sn,dy*c]])
        a=np.flipud(arr) if flip else arr
        out,_=reproject_interp((a[::step,::step],w[::step,::step]),wref,shape_out=ref.shape)
        res.append((score(out,ref),th,sx,flip))
for r in sorted(res,reverse=True)[:6]: print(r)
