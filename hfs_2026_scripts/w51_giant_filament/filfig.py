import sys,numpy as np, warnings; warnings.filterwarnings('ignore'); S=sys.argv[1]; out=sys.argv[2]
# usage: filfig.py DATADIR OUT.png [white|black]   (2026-11-28: white canvas is the default; 'black' = the original slide-17.1 look)
THEME=sys.argv[3] if len(sys.argv)>3 else 'white'; BG,FG={'white':('white','k'),'black':('black','w')}[THEME]
sys.path.insert(0,S); from filgrid import grid
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from astropy.coordinates import SkyCoord; import astropy.units as u
z=np.load(S+'/filfield.npz'); p=np.load(S+'/filprof.npz'); P=z['P']; w,sh=grid()
PIX=0.125
def st(a,lo,hi,s=1.0):
    v=np.clip((a-np.nanpercentile(a,lo))/(np.nanpercentile(a,hi)-np.nanpercentile(a,lo)),0,1); return np.arcsinh(v*s)/np.arcsinh(s)
rgb=np.dstack([st(z['f480m'],1,99.7,8),st(z['f360m'],1,99.7,8),st(z['f210m'],1,99.7,8)])
fig=plt.figure(figsize=(13.33,10),facecolor=BG)
axs=[fig.add_axes([0.01+0.495*(i%2),0.66-0.31*(i//2)+0.02,0.485,0.30]) for i in range(4)]
T=dict(color='w',fontsize=15,ha='left',va='top')
def deco(ax,title,sub,beam=None,axis=True):
    ax.set_xticks([]);ax.set_yticks([]); [s.set_color('0.4') for s in ax.spines.values()]
    ax.text(0.015,0.97,title,transform=ax.transAxes,bbox=dict(fc='k',ec='none',alpha=.65,pad=2),**T)
    ax.text(0.015,0.04,sub,transform=ax.transAxes,color='w',fontsize=11.5,va='bottom',bbox=dict(fc='k',ec='none',alpha=.65,pad=2))
    if beam: ax.add_patch(plt.Circle((sh[1]-12-beam/2/PIX, 12+beam/2/PIX),beam/2/PIX,fc='none',ec='w',lw=1.2))
    if axis:  # filament axis, drawn offset so it does not hide the emission
        ax.plot(P[:,0]-0,P[:,1]+28,ls=(0,(4,4)),color='w',lw=0.9,alpha=0.7)
    ax.set_xlim(0,sh[1]); ax.set_ylim(0,sh[0])
a=axs[0]; a.imshow(rgb,origin='lower'); deco(a,'JWST/NIRCam 4.8 / 3.6 / 2.1 µm','dark at 2–4.8 µm: τ ≳ 1, N(H$_2$) ≳ 3×10$^{22}$ cm$^{-2}$')
# scale bar 10" = 0.26 pc at 5.4 kpc
a.plot([sh[1]-30-80,sh[1]-30],[30,30],'w-',lw=2); a.text(sh[1]-70,40,'10″ = 0.26 pc',color='w',ha='center',va='bottom',fontsize=11,bbox=dict(fc='k',ec='none',alpha=.65,pad=1))
b3=z['b3']*1e3; s1=0.043
a=axs[1]; a.imshow(b3,origin='lower',cmap='gray',vmin=np.nanpercentile(b3,1),vmax=np.nanpercentile(b3,99.5)); a.set_facecolor('0.15')
deco(a,'ALMA 3 mm continuum (12m, 0.45″)','lane not detected (only compact sources); 1σ ≈ 2×10$^{23}$ cm$^{-2}$ (20 K)',0.45)
a=axs[2]; a.imshow(z['n2hp'],origin='lower',cmap='inferno',vmin=0,vmax=0.16); a.set_facecolor('0.15')
deco(a,'ALMA N$_2$H$^+$ 1–0 (12m, 0.5″)','detected along the dark lane',0.55)
a=axs[3]; a.imshow(z['scuba850'],origin='lower',cmap='gray',vmin=0,vmax=9)
deco(a,'SCUBA 850 µm (14″)','lane not separable from the clump and ridge at 14″',14)
# profile panel
ax=fig.add_axes([0.075,0.07,0.90,0.255],facecolor=BG)
cen=p['cen']
def contrast(pr):
    m=(np.abs(cen)>7)&np.isfinite(pr); c=np.polyfit(cen[m],pr[m],1); return pr/np.polyval(c,cen)-1
LC={'black':['0.8','#ff9f40','#5fc8ff','#d98cff'],'white':['0.15','#e06c00','#1a7fd6','#9b3fd0']}[THEME]
L=[('f360m','JWST 3.6 µm',LC[0]),('n2hp','N$_2$H$^+$',LC[1]),('b3','3 mm continuum (12m)',LC[2]),('scuba850','850 µm (14″)',LC[3])]
for k,lab,col in L:
    y=contrast(p[k]); ax.plot(cen,y,color=col,lw=2.2,label=lab)
ax.axhline(0,color='0.45',lw=0.8); ax.axvspan(-1,1,color='0.3' if THEME=='black' else '0.75',alpha=0.4,lw=0)
ax.set_xlim(-15,15); ax.set_ylim(-1.0,2.3)
ax.set_xlabel('offset from the dark lane [″]   (averaged along the 45″ ≈ 1.2 pc inside the ALMA field)',color=FG,fontsize=13)
ax.set_ylabel('contrast vs. surroundings',color=FG,fontsize=13)
ax.tick_params(colors=FG,labelsize=11); [s.set_color('0.5' if THEME=='black' else '0.3') for s in ax.spines.values()]
lg=ax.legend(loc='upper left',fontsize=12,frameon=False,ncol=2); [t.set_color(FG) for t in lg.get_texts()]
sc=p['scuba850']; print('scuba on',np.nanmean(sc[abs(cen)<1]),'far',np.nanmean(sc[abs(cen)>10]))
fig.savefig(out,dpi=100,facecolor=BG)
print('saved',out)
