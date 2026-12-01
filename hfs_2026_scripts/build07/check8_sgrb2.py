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
    a=a[m]; b=np.arcsinh(b[m]/np.percentile(b[m],90))
    return round(float(np.corrcoef(a,b)[0,1]),3), int(m.sum())
f=sys.argv[1]; ch=int(sys.argv[2])
avm=pyavm.AVM.from_image(f); S=avm.Spatial
arr=np.asarray(Image.open(f).convert('L')).astype(float)
print(f.split('/')[-1], arr.shape, 'AVM refdim', S.ReferenceDimension, 'refpix', S.ReferencePixel, 'scale', S.Scale, 'rot', S.Rotation)
w=avm.to_wcs()
step=4
ops={'as-is':lambda a:a,'flipud':np.flipud,'fliplr':np.fliplr,'rot180':lambda a:a[::-1,::-1]}
for name,op in ops.items():
    a=op(arr)
    out,_=reproject_interp((a[::step,::step],w[::step,::step]),wref,shape_out=ref.shape)
    print(' ',name, score(out,ref))
