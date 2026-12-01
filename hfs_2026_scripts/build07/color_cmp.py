import numpy as np, cv2, sys
from PIL import Image
Image.MAX_IMAGE_PIXELS=None
ex=np.asarray(Image.open('/Users/adam/Dropbox (Personal)/talks/talks/assets/w51irs2_nircam.png').convert('RGB')).astype(float)
M=np.array([[-0.4961, 0.0041, 2796.0421], [-0.0041, -0.4961, 1323.401]])
for f in ['210-187-182','187-182-162','182-162-140','162-210-187','187-182-140','210-187-182_log','187-182-162_log','182-162-140_log','335-210-187']:
    p=np.asarray(Image.open(f'/Users/adam/work/w51/jwst/w51_RGB_{f}.png').convert('RGB'))
    w=cv2.warpAffine(p,M,(ex.shape[1],ex.shape[0]),flags=cv2.WARP_INVERSE_MAP|cv2.INTER_LINEAR).astype(float)
    cc=[np.corrcoef(ex[:,:,i].ravel(),w[:,:,j].ravel())[0,1] for i in range(3) for j in range(3)]
    cc=np.array(cc).reshape(3,3)
    print(f, 'diag', np.round(np.diag(cc),3), 'best perm', np.argmax(cc,axis=1), 'means ex',np.round(ex.mean((0,1))), 'png',np.round(w.mean((0,1))))
