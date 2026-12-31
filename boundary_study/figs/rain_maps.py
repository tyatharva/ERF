"""rain_maps.py <figure>...: rain maps in the look of August's final_fig.py (turbo, one bar, bare panels).
  known_dec, known_jan: small box against the known answer (the big run it was cut from).  august: August's runs before and after the buoyancy fix.  radar96: 96 cells, every fix, against radar."""
import sys,glob,os,numpy as np,yt; yt.set_log_level(50)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
H=os.path.expanduser('~/ERF/')
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def rain(R,h,h0=0,box=None):
    P=glob.glob(R+'/plt?????'); o=[]
    for q in (h0,h):
        p=min(P,key=lambda p:abs(time(p)-3600*q)); assert abs(time(p)-3600*q)<60,(R,q,time(p)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); n='precip_accum' if ('boxlib','precip_accum') in d.field_list else 'rain_accum'
        a=np.asarray(g[('boxlib',n)])[...,0].astype('f8'); assert np.isfinite(a).all()
        if box is not None: i,j=[int(round((b-float(e))/3e3)) for b,e in zip(box,d.domain_left_edge[:2])]; a=a[i:i+48,j:j+48]
        o.append(a)
    return np.maximum(o[1]-o[0],0)
def fig(name,panels,ncol,vmax,label,ref=None,crop=10,note=None):
    n=len(panels); nr=-(-n//ncol); w=3.9; f,ax=plt.subplots(nr,ncol,figsize=(w*ncol,(w+.62)*nr+1.0),squeeze=False); T=dict(panels).get(ref)
    for a in ax.flat[n:]: a.axis('off')
    for a,(t,r) in zip(ax.flat,panels):
        im=a.pcolormesh(r.T,cmap='turbo',vmin=0,vmax=vmax); a.set_aspect('equal'); a.set_xticks([]); a.set_yticks([]); a.set_title(t,fontsize=14,pad=22)
        s=np.s_[crop:-crop,crop:-crop]; m=r[s]; sub='mean %.1f mm'%m.mean() if T is None or t==ref else 'match %.2f, amount %.2f x'%(np.corrcoef(m.ravel(),T[s].ravel())[0,1],m.mean()/T[s].mean())
        a.text(.5,1.025,sub,transform=a.transAxes,ha='center',fontsize=10.5,color='#444'); print('%-10s %-34s %s  max %.0f'%(name,t.replace('\n',' '),sub,r.max()))
        if crop: k=r.shape[0]; a.plot([crop,k-crop,k-crop,crop,crop],[crop,crop,k-crop,k-crop,crop],color='w',lw=.8,ls=':')
    H_=(w+.62)*nr+1.0; f.subplots_adjust(left=.02,right=.98,top=1-.62/H_,bottom=1.0/H_,wspace=.05,hspace=.62/w)
    c=f.colorbar(im,cax=f.add_axes([.25,.62/H_,.5,.16/H_]),orientation='horizontal',extend='max'); c.set_label(label,fontsize=12); c.ax.tick_params(labelsize=10); f.savefig('figs/%s.png'%name,dpi=150); print('wrote figs/%s.png'%name)
for w in sys.argv[1:]:
    if w=='known_dec':
        b=(-345e3,-45e3); fig(w,[('Known answer',rain('run_b3_big',4,1,b)),('Davies, hourly faded',rain('run_b3h_davies_tuned',3)),('NSCBC, hourly faded',rain('run_b3h_nscbc_hybrid',3)),('Plain wall 9.4 s, moved',rain('run_b3m_flather',3)),('Davies, moved',rain('run_b3m_dfl',3)),('NSCBC, moved',rain('run_b3m_nscbc_hybrid',3))],3,20,'3-hour accumulated precipitation (mm)','Known answer')
    if w=='known_jan':
        b=(-345e3,-45e3); fig(w,[('Known answer',rain('run_s2_big',12,1,b)),('Davies, hourly faded',rain('run_s2_davies_tuned_48',11)),('NSCBC, hourly faded',rain('run_s2_nscbc_hybrid_48',11)),('Plain wall, old setting',rain('run_s2_wall_only_48',11)),('Davies, moved',rain('run_s2mv_dfl_48',11)),('Plain wall 9.4 s, moved',rain('run_s2mv_fl_48',11))],3,40,'11-hour accumulated precipitation (mm)','Known answer')
    if w=='august':
        L=np.load; fig(w,[('Davies, as in August',rain(H+'run_M_davies',3)),('NSCBC, as in August',rain(H+'run_M_nscbc',3)),('Radar (MRMS)',L(H+'refs/ocean_mrms_h0_h3.npy')),('Davies, buoyancy fixed',rain('aug/run_davies',3)),('NSCBC, buoyancy fixed',rain('aug/run_nscbc',3)),('Nested WRF',L(H+'refs/ocean_d02_h0_h3.npy'))],3,20,'3-hour accumulated precipitation (mm)','Radar (MRMS)')
    if w=='radar96':
        L=np.load; c4=sum(L('c404rain/h%d_h%d.npy'%(h,h+1)) for h in range(3))
        fig(w,[('Tuned Davies',rain('run_96_davies_fl',3)),('Plain wall',rain('run_96_wall_fl',3)),('Old NSCBC (gravity-wave)',rain('run_96_hybrid',3)),('New NSCBC (wind-aware)',rain('run_96_wm',3)),('CONUS404, our driving data',c4),('Nested WRF',L(H+'refs/ocean_d02_h0_h3.npy')),('HRRR',L(H+'refs/ocean_hrrr_h0_h3.npy')),('Radar (MRMS)',L(H+'refs/ocean_mrms_h0_h3.npy'))],4,20,'3-hour accumulated precipitation (mm)','Radar (MRMS)')
