import sys, glob, numpy as np, cv2
from PIL import Image
Image.MAX_IMAGE_PIXELS=None
tpl=np.asarray(Image.open(sys.argv[1]).convert('L'),dtype=np.float32)
ds=4
t=cv2.resize(tpl,(tpl.shape[1]//ds,tpl.shape[0]//ds),interpolation=cv2.INTER_AREA)
best=[]
for f in sys.argv[2:]:
    im=np.asarray(Image.open(f).convert('L'),dtype=np.float32)
    im=cv2.resize(im,(im.shape[1]//ds,im.shape[0]//ds),interpolation=cv2.INTER_AREA)
    for k in range(4):
        for flip in (0,1):
            tt=np.rot90(t,k); tt=np.fliplr(tt) if flip else tt
            if tt.shape[0]>im.shape[0] or tt.shape[1]>im.shape[1]: continue
            r=cv2.matchTemplate(im,np.ascontiguousarray(tt),cv2.TM_CCOEFF_NORMED)
            _,mx,_,loc=cv2.minMaxLoc(r)
            best.append((mx,f.split('/')[-1],k,flip,(loc[0]*ds,loc[1]*ds)))
best.sort(reverse=True)
for b in best[:8]: print(b)
