"""c404.py: figures of the CONUS404 test from c404/score_*.npz: c404_wind.png (error by hour), c404_costs.png (what each change costs), c404_rain.png (12-h rain maps)."""
import os,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.colors import LinearSegmentedColormap,BoundaryNorm
INK,GR,GRID='#191919','#666666','#e6e6e6'; C={'Davies':('Tuned Davies','#257de0'),'plain_wall':('Plain wall','#f47230'),'wind_aware':('Wind-aware NSCBC','#6a4ce2')}
S={k:np.load('c404/score_%s.npz'%k) for k in ('d_all_h1','j_all_h1','d_all_h3','j_all_h3','g_h1','g_h3') if os.path.exists('c404/score_%s.npz'%k)}
def E(k,n,c=0): L=list(S[k]['labels']); return S[k]['E'][L.index(n),:,c] if n in L else np.full(12,np.nan)
def clean(a):
    for s in ('top','right','left'): a.spines[s].set_visible(False)
    a.spines['bottom'].set_color('#bbbbbb'); a.tick_params(length=0,colors=GR)
h=np.arange(1,13); T=(('d_all_h1','December storm, hourly data'),('d_all_h3','December storm, 3-hourly data'),('g_h1','Gulf, slow weather, hourly data'),('j_all_h1','January storm, hourly data'),('j_all_h3','January storm, 3-hourly data'))
f,ax=plt.subplots(2,3,figsize=(14,8),sharey=True,gridspec_kw=dict(wspace=.07,hspace=.3)); ax=ax.ravel()
for a,(k,t) in zip(ax,T):
    if '3-hourly' in t: y=np.where(h%3,E(k,'file h3'),np.nan); a.plot(h,y,ls='',marker='x',ms=6,mew=1.6,color='#8a8a8a',label='3-hourly files alone, no model')
    for n,(l,c) in C.items(): a.plot(h,E(k,n),color=c,lw=2,marker='o',ms=6,mec='w',mew=1.1,label=l)
    a.set_title(t,loc='left',fontsize=12,color=INK); a.grid(axis='y',color=GRID,lw=.8); a.set_axisbelow(True); a.set_ylim(0,3.2); a.set_xticks(range(0,13,3)); a.set_xlim(.5,12.5); a.set_xlabel('hours into the forecast',color=GR); clean(a)
for a in (ax[0],ax[3]): a.set_ylabel('wind error, m/s (lower is better)',color=GR)
H,L=ax[1].get_legend_handles_labels(); o=[1,2,3,0]; ax[5].axis('off'); ax[5].legend([H[i] for i in o],[L[i] for i in o],loc='center left',frameon=False,fontsize=12,labelcolor=INK,title='Compared with CONUS404,\nmiddle 44 x 44 cells',title_fontsize=11,alignment='left')
f.savefig('figs/c404_wind.png',dpi=150,bbox_inches='tight',facecolor='w'); plt.close(f)
m=lambda k,n:np.nanmean(E(k,n)) if k in S else np.nan; R=(('Davies: relax density too','full_Davies','h1'),('Davies: relax at inflow only','inflow_only','h1'),('No zone: plain wall','plain_wall','h1'),('No zone: wind-aware NSCBC','wind_aware','h1'),('Larger domain, 96 x 96','larger_box','h1'),('Data every 3 h, not every hour','Davies','h3'))
W=(('d_all_h1','d_all_h3','December','#257de0'),('j_all_h1','j_all_h3','January','#f47230'),('g_h1','g_h3','Gulf','#00b894'))
f,a=plt.subplots(figsize=(9.5,5.2)); print('change in mean wind error from tuned Davies, hourly, m/s')
for r,(t,n,d) in enumerate(R):
    # over the hours both runs have
    v=[np.nanmean(E(k,n)-E(k1,'Davies')) if k in S and k1 in S and n in list(S[k]['labels']) else np.nan for k,k1 in ((k1 if d=='h1' else k3,k1) for k1,k3,_,_ in W)]; print('  %-34s'%t,' '.join('%s %+.3f'%(w[2],x) for w,x in zip(W,v)))
    for q,(x,w) in enumerate(zip(v,W)):
        if np.isfinite(x): y=r+(q-1)*.26; a.barh(y,x,.22,color=w[3],label=w[2] if r==0 else None); a.text(max(x,0)+.008,y,'%+.2f'%x if abs(x)>=.005 else '0.00',va='center',fontsize=9,color=INK)
a.set_yticks(range(len(R)),[t for t,*_ in R],color=INK,fontsize=11); a.invert_yaxis(); a.axvline(0,color='#bbbbbb',lw=1); a.grid(axis='x',color=GRID,lw=.8); a.set_axisbelow(True); clean(a); a.set_xlim(-.04,.72); a.set_xlabel('added wind error, m/s, mean of 12 hours, against tuned Davies with hourly data',color=GR); a.legend(frameon=False,loc='upper right',labelcolor=INK)
f.savefig('figs/c404_costs.png',dpi=150,bbox_inches='tight',facecolor='w'); plt.close(f)
cm=LinearSegmentedColormap.from_list('b',['#ffffff','#cfe3fa','#8fbef0','#4c97e6','#1f62b4','#0d3566']); f,ax=plt.subplots(3,4,figsize=(12.5,9.6),gridspec_kw=dict(wspace=.05,hspace=.1))
for r,(k,t,lv) in enumerate((('d_all_h1','December',(0,1,2.5,5,7.5,10,15,20)),('j_all_h1','January',(0,2.5,5,10,20,30,40,60)),('g_h1','Gulf',(0,1,2.5,5,10,15,20,40)))):
    q=S.get(k); N=BoundaryNorm(lv,cm.N,extend='max')
    for c,(n,l) in enumerate((('CONUS404','CONUS404 (the answer)'),*[(n,v[0]) for n,v in C.items()])):
        a=ax[r,c]; a.set_xticks([]); a.set_yticks([]); [s.set_color('#cccccc') for s in a.spines.values()]
        if r==0: a.set_title(l,fontsize=12,color=INK)
        if c==0: a.set_ylabel(t+', 12 h',fontsize=12,color=INK)
        if q is None or n not in list(q['rain_labels']): a.text(.5,.5,'not run yet',ha='center',transform=a.transAxes,color=GR); continue
        z=q['rain'][list(q['rain_labels']).index(n)]; im=a.pcolormesh(z.T,cmap=cm,norm=N); a.set_aspect('equal'); a.text(.03,.04,'mean %.1f mm'%z[10:-10,10:-10].mean(),transform=a.transAxes,fontsize=9.5,color=INK,bbox=dict(fc='w',ec='none',alpha=.85,pad=2))
    if q is not None: b=f.colorbar(im,ax=ax[r,:],pad=.015,fraction=.03); b.set_label('mm',color=GR); b.outline.set_visible(False); b.ax.tick_params(length=0,colors=GR)
f.savefig('figs/c404_rain.png',dpi=140,bbox_inches='tight',facecolor='w')
