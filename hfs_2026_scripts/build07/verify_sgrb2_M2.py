import numpy as np, cv2
from PIL import Image
Image.MAX_IMAGE_PIXELS=None
a=np.asarray(Image.open('/Users/adam/work/sgrb2/jwst/SgrB2_RGB_480-410-360.png').convert('RGB'))[:,:,0]
b=np.asarray(Image.open('/Users/adam/work/sgrb2/jwst/SgrB2_RGB_2550-770-480.png').convert('RGB'))[:,:,2]
M=np.array([[-2.0147, -0.017, 11439.5573], [0.017, -2.0147, 5077.7089]])   # a(x,y) -> b(X,Y)
# refine with ECC on downsampled images
ds=4
bs=cv2.resize(b,(b.shape[1]//ds,b.shape[0]//ds),interpolation=cv2.INTER_AREA).astype(np.float32)
Ms=M.copy(); Ms[:,2]/=ds; Ms[:,:2]/=ds   # a -> b/ds
wa=cv2.warpAffine(a.astype(np.float32),Ms,(bs.shape[1],bs.shape[0]))
m=(wa>0)&(bs>0)
print('r before ECC', round(np.corrcoef(wa[m],bs[m])[0,1],3), m.sum())
# ECC refine: find warp W such that bs(W(x)) ~ wa ... use findTransformECC on (template=bs, input=wa) with affine
warp=np.eye(2,3,dtype=np.float32)
try:
    cc,warp=cv2.findTransformECC(bs,wa,warp,cv2.MOTION_AFFINE,(cv2.TERM_CRITERIA_EPS|cv2.TERM_CRITERIA_COUNT,200,1e-6),None,5)
    print('ECC cc',round(cc,3),'warp',np.round(warp,4).tolist())
    wa2=cv2.warpAffine(wa,warp,(bs.shape[1],bs.shape[0]),flags=cv2.WARP_INVERSE_MAP)
    m=(wa2>0)&(bs>0); print('r after ECC', round(np.corrcoef(wa2[m],bs[m])[0,1],3))
    np.save('/private/tmp/claude-506/-Users-adam-Dropbox--Personal--talks-talks/a32158ed-b5a7-4413-b95d-b3bf590452c8/scratchpad/hfs/build07/ecc_warp.npy',warp)
except cv2.error as e: print('ECC failed',str(e)[:100])
