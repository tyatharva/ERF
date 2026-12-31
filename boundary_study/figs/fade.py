"""fade.py: figs/fade.png, wind error by hour of each wall method against the known answer (middle 28 x 28 cells, below 10 km, as b3/score2.py)."""
import glob,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50); import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
C={'Tuned Davies':'#257de0','Plain wall':'#f47230','Old NSCBC (gravity-wave)':'#00b894','New NSCBC (wind-aware)':'#6a4ce2'}
T=[('December, hourly data, moved','run_b3_big',3600,[1800*k for k in range(1,7)],('run_b3m_davies_tuned','run_b3m_flather','run_b3m_nscbc_hybrid','run_wm_a_mv')),
   ('December, hourly data, blended','run_b3_big',3600,[1800*k for k in range(1,7)],('run_b3h_davies_tuned','run_b3h_wall_only','run_b3h_nscbc_hybrid','run_wm_a_hr')),
   ('January, hourly data, blended','run_s2_big',3600,[3600*k for k in range(1,12)],('run_s2_davies_tuned_48','run_ring_flather','run_s2_nscbc_hybrid_48','run_s2_wm_48'))]
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def at(a):
    R,t=a; P=sorted(glob.glob(R+'/plt?????')); p=min(P,key=lambda p:abs(time(p)-t))
    if abs(time(p)-t)>30: return None
    d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); q=[np.asarray(g[('boxlib',v)]).astype('f4') for v in ('x_velocity','y_velocity')]; z=np.asarray(g[('boxlib','z_phys')])[0,0] if ('boxlib','z_phys') in d.field_list else None
    return [x[42:70,41:69] if x.shape[0]==128 else x[10:38,10:38] for x in q],z
if __name__=='__main__':
    J=sorted({(b,t+o) for _,b,o,tt,_ in T for t in tt}|{(r,t) for *_,tt,rr in T for r in rr for t in tt})
    with Pool(12) as P: D=dict(zip(J,P.map(at,J,chunksize=1)))
    f,ax=plt.subplots(1,3,figsize=(15,4.6),sharey=True,gridspec_kw=dict(width_ratios=(1,1,1.5),wspace=.06))
    for a,(n,b,o,tt,rr) in zip(ax,T):
        print(n)
        for (m,c),r in zip(C.items(),rr):
            y=[]; x=[]
            for t in tt:
                p,q=D[r,t],D[b,t+o]
                if p is None or q is None: continue
                K=q[1]<1e4; y.append(np.sqrt(sum(((u-v)[...,K]**2).mean() for u,v in zip(p[0],q[0])))); x.append(t/3600)
            a.plot(x,y,color=c,lw=2,marker='o',ms=6,mec='w',mew=1.2,label=m); print('  %-26s'%m,' '.join('%.2f'%v for v in y))
        a.set_title(n,fontsize=12,loc='left',color='#191919'); a.set_xlabel('hours into the forecast',color='#666'); a.grid(axis='y',color='#e6e6e6',lw=.8); a.set_axisbelow(True); a.set_ylim(0,3.1); a.set_xlim(0,tt[-1]/3600+.2); a.tick_params(length=0,colors='#666')
        for s in ('top','right','left'): a.spines[s].set_visible(False)
        a.spines['bottom'].set_color('#bbb')
    ax[0].set_ylabel('wind error, m/s (lower is better)',color='#666'); h,l=ax[0].get_legend_handles_labels(); f.legend(h,l,ncol=4,loc='upper center',frameon=False,fontsize=11,bbox_to_anchor=(.5,1.04)); f.savefig('figs/fade.png',dpi=150,bbox_inches='tight',facecolor='w'); print('wrote figs/fade.png')
