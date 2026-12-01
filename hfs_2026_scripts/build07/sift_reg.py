"""SIFT + RANSAC similarity between a moving image and a reference image (grayscale), testing flips.
usage: sift_reg.py moving.png ref.png [ref_downsample] [ref_channel or -1 for L] [mov_channel]
prints best orientation, inliers, and the 2x3 matrix mapping MOVING (flipped as stated) pixel coords -> REF full-res pixel coords."""
import sys, numpy as np, cv2
from PIL import Image
Image.MAX_IMAGE_PIXELS=None
def load(f,ch):
    im=Image.open(f).convert('RGB'); a=np.asarray(im)
    g=a[:,:,ch] if ch>=0 else np.asarray(im.convert('L'))
    return g
mov=load(sys.argv[1], int(sys.argv[5]) if len(sys.argv)>5 else -1)
ref=load(sys.argv[2], int(sys.argv[4]) if len(sys.argv)>4 else -1)
ds=float(sys.argv[3]) if len(sys.argv)>3 else 1.0
refs=cv2.resize(ref,(int(ref.shape[1]/ds),int(ref.shape[0]/ds)),interpolation=cv2.INTER_AREA)
sift=cv2.SIFT_create(nfeatures=20000)
clahe=cv2.createCLAHE(clipLimit=3.0,tileGridSize=(8,8))
kr,dr=sift.detectAndCompute(clahe.apply(refs),None)
bf=cv2.BFMatcher()
out=[]
for name,op in [('as-is',lambda a:a),('flipud',np.flipud),('fliplr',np.fliplr),('rot180',lambda a:a[::-1,::-1])]:
    m=np.ascontiguousarray(op(mov))
    km,dm=sift.detectAndCompute(clahe.apply(m),None)
    ms=bf.knnMatch(dm,dr,k=2); good=[a for a,b in ms if a.distance<0.75*b.distance]
    if len(good)<6: out.append((0,name,None)); continue
    src=np.float32([km[g.queryIdx].pt for g in good]); dst=np.float32([kr[g.trainIdx].pt for g in good])*ds
    M,inl=cv2.estimateAffinePartial2D(src,dst,method=cv2.RANSAC,ransacReprojThreshold=3*ds)
    n=int(inl.sum()) if inl is not None else 0
    out.append((n,name,M,len(good)))
out.sort(key=lambda r:-r[0])
for r in out:
    if r[2] is None: print(r[1],'too few'); continue
    M=r[2]; sc=np.hypot(M[0,0],M[1,0]); th=np.degrees(np.arctan2(M[1,0],M[0,0]))
    print(r[1],'inliers',r[0],'of',r[3],'scale',round(sc,4),'rot',round(th,3),'M',np.round(M,4).tolist())
