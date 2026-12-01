import sys,os
from PIL import Image, ImageDraw
Image.MAX_IMAGE_PIXELS=None
out=sys.argv[1]; fs=sys.argv[2:]; W,H=520,390; n=len(fs); cols=3; rows=(n+cols-1)//cols
im=Image.new('RGB',(cols*W,rows*(H+22)),'gray'); d=ImageDraw.Draw(im)
for i,f in enumerate(fs):
    x,y=(i%cols)*W,(i//cols)*(H+22)
    try:
        if f.endswith('.svg'):
            import subprocess; tmp=out+f'.{i}.png'; subprocess.run(['rsvg-convert','-w','1000','-o',tmp,f],check=True); f2=tmp
        else: f2=f
        t=Image.open(f2); t.seek(0); t=t.convert('RGB'); t.thumbnail((W,H)); im.paste(t,(x+(W-t.width)//2,y+22))
    except Exception as e: d.text((x+5,y+40),str(e)[:60],fill='red')
    d.text((x+4,y+4),os.path.basename(f)[:70],fill='white')
im.save(out,quality=80)
