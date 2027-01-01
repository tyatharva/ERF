"""paper.py: the paper's figures from c404/final.npz (c404/final.py): figs/paper_map.png (the ten domains), paper_costs.png (what each choice costs, case by case, both references), paper_interval.png (error against data interval, both references), paper_files.png (cost of sparse data against the error of the files alone)."""
import sys,os,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from scipy import stats as st; sys.path.insert(0,'c404'); from cases import CASES
q=np.load('c404/final.npz'); W=dict(zip(q['keys'],q['wind'])); BY=dict(zip(q['keys'],q['byhour'])); NM=dict(q['names']); C=list(NM); g=lambda c,s:W.get('%s %s'%(c,s),np.nan); INK,GR,GRID='#222222','#666666','#e6e6e6'; WALL=(('davies','Gentle zone','#257de0'),('wall','Specified','#f47230'),('slow','Characteristic','#6a4ce2'))
def clean(a): [a.spines[s].set_visible(False) for s in ('top','right')]; [a.spines[s].set_color('#bbbbbb') for s in ('left','bottom')]; a.tick_params(colors=GR,length=0); a.set_axisbelow(True)
def save(f,n): f.savefig('figs/paper_%s.png'%n,dpi=170,bbox_inches='tight',facecolor='w'); plt.close(f)
# map
I=os.path.expanduser('~/ERF/c404_invariant/'); lm=np.load(I+'LANDMASK.npy')[::3,::3]; f,a=plt.subplots(figsize=(8.6,6.4)); a.pcolormesh(np.arange(lm.shape[1])*3,np.arange(lm.shape[0])*3,np.where(lm>.5,1.,0.),cmap=matplotlib.colors.ListedColormap(['#eef4fa','#dcdcd6']),rasterized=True); seen={}
for c in C:
    _,J,Ic,_,_=CASES[c]; k=(J,Ic); seen.setdefault(k,[]).append(NM[c])
for (J,Ic),n in seen.items():
    a.add_patch(plt.Rectangle((Ic-32,J-32),64,64,fill=False,ec='#c0392b',lw=1.8)); right=Ic<1000; low=(J,Ic)==(147,782); a.text(Ic if low else Ic+(42 if right else -42),J-40 if low else J,'\n'.join(n),va='top' if low else 'center',ha='center' if low else 'left' if right else 'right',fontsize=9,color=INK,bbox=dict(fc='w',ec='none',alpha=.8,pad=1.5))
a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([]); [s.set_color('#bbbbbb') for s in a.spines.values()]; save(f,'map')
# costs
R=(('Strong instead of gentle zone','strong_h1','davies_h1'),('Specified scheme instead\nof the gentle zone','wall_h1','davies_h1'),('Characteristic scheme instead\nof the gentle zone','slow_h1','davies_h1'),('Blending instead of moving\nthe hourly data','davies_f1','davies_h1'),('Data every 3 h instead of\nevery hour','davies_h3','davies_h1'),('The same with more\naccurate velocities','davies_v3','davies_h1'),('Data every 3 h instead of every\nhour, both with the strong zone','strong_h3','strong_h1'))
t=np.load('c404/truth.npz'); TW={k:v[:,0].mean() for k,v in zip(t['keys'],t['byhour'])}; gt=lambda c,s:TW.get('%s %s'%(c,s),np.nan)
v3=np.load('c404/v3.npz'); [D.__setitem__('%s davies_v3'%c,x) for D,k in ((W,'CONUS404'),(TW,'ERF')) for c,x in zip(v3['cases'],v3[k])]
f,ax=plt.subplots(1,2,figsize=(12.6,7.),sharey=True,gridspec_kw=dict(wspace=.06,width_ratios=(1.,1.35)))
for a,G,ttl in ((ax[0],g,'CONUS404 drives and scores'),(ax[1],gt,'ERF drives and scores')):
    for r,(t_,x,y) in enumerate(R):
        v=np.array([G(c,x)-G(c,y) for c in C]); ev=np.array([c[0]=='e' for c in C]); k=np.isfinite(v); jit=np.linspace(-.16,.16,len(C))
        if not k.any(): a.text(.02,r,'not run',va='center',fontsize=9.5,color=GR); continue
        for m,fc,lab in ((ev,'#257de0','evaluation cases'),(~ev,'w','main cases')): a.scatter(v[m&k],r+jit[m&k],s=42,fc=fc,ec='#257de0',lw=1.4,zorder=3,label=lab if r==0 else None)
        M=v[k].mean(); e=st.t.ppf(.975,k.sum()-1)*v[k].std(ddof=1)/k.sum()**.5; a.plot([M-e,M+e],[r+.3]*2,color=INK,lw=2,solid_capstyle='round',label='mean and 95% confidence interval' if r==0 else None); a.scatter([M],[r+.3],s=34,color=INK,zorder=4); a.text(max(M+e,np.nanmax(v) if r<4 or r==5 or (r==4 and a is ax[0]) else M+e)+.02,r+.3,'%+.2f'%M,va='center',fontsize=10,color=INK,zorder=5)
    a.axvline(0,color='#999999',lw=1); a.grid(axis='x',color=GRID); clean(a); a.set_title(ttl,loc='left',color=INK,fontsize=12); a.set_xlabel('added wind error, m/s',color=GR)
ax[0].set_yticks(range(len(R)),[x[0] for x in R]); ax[0].set_ylim(len(R)-.45,-.5); ax[0].tick_params(axis='y',labelsize=11,labelcolor=INK); ax[1].tick_params(axis='y',left=False,labelleft=False)
ax[0].set_xlim(-.22,.95); ax[1].set_xlim(-.22,1.42); ax[1].legend(frameon=False,loc='upper right',labelcolor=INK,fontsize=9.5); save(f,'costs')
# interval: above against CONUS404, below with ERF as the source of the driving data and of the reference (c404/truth.npz)
N=(1,2,3,6); f,ax=plt.subplots(2,3,figsize=(11.5,7.2),sharex=True,sharey='col',gridspec_kw=dict(wspace=.2,hspace=.14)); t=np.load('c404/truth.npz'); TW={k:v[:,0].mean() for k,v in zip(t['keys'],t['byhour'])}
ALL=(('davies','Gentle zone','#257de0'),('strong','Strong zone','#0f9d77'))+WALL[1:]
for k,c in enumerate('djg'):
    for a,G in ((ax[0,k],lambda s:g(c,s)),(ax[1,k],lambda s:TW.get('%s %s'%(c,s),np.nan))):
        for m,l,col in ALL: v=[(n,G('%s_h%d'%(m,n))) for n in N]; v=[x for x in v if np.isfinite(x[1])]; a.plot(*zip(*v),'-o',color=col,lw=2,ms=7,mec='w',mew=1.2,label=l)
        v=[(n,G('davies_f%d'%n)) for n in (1,3)]
        if np.isfinite(v[0][1]): a.plot(*zip(*v),'--o',color='#257de0',mfc='w',lw=1.5,ms=6,label='Gentle zone, blended fields')
        a.set_xticks(N); a.set_ylim(0,None); a.grid(axis='y',color=GRID); clean(a)
    ax[0,k].set_title(NM[c],color=INK,fontsize=12,loc='left'); ax[1,k].set_xlabel('data interval, h',color=GR)
for a,l in zip(ax[:,0],('CONUS404 drives and scores','ERF drives and scores')): a.set_ylabel('wind error, m/s\n'+l,color=GR)
h,l=ax[0,0].get_legend_handles_labels(); f.legend(h,l,loc='upper center',ncol=5,frameon=False,bbox_to_anchor=(.5,.965),labelcolor=INK); save(f,'interval')
# files
f,a=plt.subplots(figsize=(7.4,5.4)); X=[];Y=[]; seen=set(); COL={'d':'#257de0','j':'#f47230','g':'#0f9d77'}; OFF={('d','h2'):(6,-11),('d','h3'):(6,-11),('g','f3'):(-10,7),('g','h6'):(7,-9),('j','h2'):(-8,7),('j','f3'):(7,-11),('d','h6'):(-8,8),('d','h2'):(-5,-13),('e6','h3'):(-8,-8),('e2','h3'):(-4,7),('e4','h3'):(8,1),('e1','h3'):(8,-9),('g','h6'):(8,2),('g','h3'):(-8,-9),('e3','h3'):(8,-9),('j','f3'):(8,2),('e7','h3'):(0,-16),('d','h3'):(8,-9)}
for c in C:
    t=np.load('c404/final/truth_%s.npz'%c); col=COL.get(c,'#6a4ce2')
    for s,mk in (('h2','o'),('h3','o'),('h6','o'),('f3','s')):
        if s not in t.files or not np.isfinite(g(c,'davies_'+s)): continue
        x=np.sqrt((t[s]**2).mean()); y=np.sqrt(max(g(c,'davies_'+s)**2-g(c,'davies_h1')**2,0)); X.append(x); Y.append(y); l=NM[c] if c in COL else 'evaluation cases'; a.scatter(x,y,marker=mk,s=50,fc=col if mk=='o' else 'w',ec=col,lw=1.5,zorder=3,label=l if mk=='o' and l not in seen else None); seen.add(l) if mk=='o' else None
        o=OFF.get((c,s),(7,-3)); a.annotate('%s h'%s[1] if c in COL else NM[c],(x,y),xytext=o,textcoords='offset points',ha='right' if o[0]<0 else 'left',fontsize=8,color=GR)
X,Y=np.array(X),np.array(Y); b=(X*Y).sum()/(X*X).sum(); x=np.array([0,X.max()*1.05]); a.plot(x,b*x,color=INK,lw=1.2,label='through zero, slope %.2f'%b); a.scatter([],[],marker='s',s=50,fc='w',ec=GR,lw=1.5,label='blended fields'); a.set_xlim(0,None); a.set_ylim(0,None); a.grid(color=GRID); clean(a); a.set_xlabel('error of the filled fields alone, m/s (no model run)',color=GR); a.set_ylabel('error that sparse data add to the forecast, m/s',color=GR); a.legend(frameon=False,loc='upper left',labelcolor=INK,fontsize=9.5); save(f,'files'); print('slope %.2f, correlation %.3f, rms off the line %.3f, points %d'%(b,np.corrcoef(X,Y)[0,1],np.sqrt(((Y-b*X)**2).mean()),len(X)))
