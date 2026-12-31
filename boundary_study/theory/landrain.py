"""Truth over the Channel Islands: rain and wind change in the small box between 01:00 and 04:00, by surface, and how strongly the domain's walls blow (watch item: 4.8 m/s of w near the west wall in the trial)."""
import glob,numpy as np,yt; yt.set_log_level(50); R='run_landb3_big'
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def L(h): d=yt.load(min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-3600*h))); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); F={v:np.asarray(g[('boxlib',v)]).astype('f8') for v in ('precip_accum','z_phys','x_velocity','y_velocity','z_velocity')}; return F.__getitem__
A,B=L(1),L(4); r=(B('precip_accum')-A('precip_accum'))[...,0]; s=np.s_[91:139,21:69]; Z=A('z_phys')[...,0]; print('rain 01-04 in the small box: mean %.2f, max %.1f mm; over ground above 100 m %.2f'%(r[s].mean(),r[s].max(),r[s][Z[s]>100].mean())); print('wind change 01-04 in the box, rms %.1f m/s'%np.sqrt(((B('x_velocity')-A('x_velocity'))[s]**2+(B('y_velocity')-A('y_velocity'))[s]**2).mean()))
i=np.arange(192)[:,None]; j=np.arange(96)[None]; D=np.minimum(np.minimum(i,191-i),np.minimum(j,95-j))
for h in (1,2,3,4): w=np.abs(L(h)('z_velocity')).max(2); print('%d h max |w| by cells from wall 0-4 %.1f, 5-19 %.1f, 20+ %.1f, small box %.1f m/s'%(h,w[D<5].max(),w[(D>=5)&(D<20)].max(),w[D>=20].max(),w[s].max()))
