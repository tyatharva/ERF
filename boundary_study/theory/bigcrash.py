"""bigcrash.py: the Gulf's 96 x 96 tuned Davies stopped at 40,046 s: turbulence energy not finite at cell (47, 94, 0), second row from the north wall.  State around it at 10 and 11 h, and the same place on earth in the driving file."""
import glob,numpy as np,yt; yt.set_log_level(50); R='run_c4_g_davies_h1_big'
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
for h in (9,10,11):
    p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-3600*h)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8'); u,v,w,t,q,qr,z,P=[A(k) for k in ('x_velocity','y_velocity','z_velocity','theta','qv','qrain','z_phys','pressure')]; zz=z[48,48]; V=np.hypot(u,v)
    k=np.unravel_index(np.abs(w).argmax(),w.shape); m=np.unravel_index(V[...,:12].argmax(),V[...,:12].shape); print('%.2f h (%.0f s): largest |w| %.1f at %s, %.0f m | strongest wind below %.0f m %.1f at %s'%(time(p)/3600,time(p),w[k],tuple(map(int,k)),zz[k[2]],zz[11],V[m],tuple(map(int,m))))
    s=np.s_[44:51]; 
    for n,f,c in (('u, lowest',u[...,0],1),('v, lowest',v[...,0],1),('theta, lowest',t[...,0],1),('qv g/kg, lowest',q[...,0],1e3),('rain water g/kg, lowest',qr[...,0],1e3),('largest |w| in column',np.abs(w).max(-1),1),('pressure hPa, lowest',P[...,0]/100,1)): print('   %-24s cells 44-50, rows 95 94 93 91 88: '%n+' | '.join(' '.join('%7.2f'%(c*x) for x in f[s,j]) for j in (95,94,93)))
    r=[np.abs(w[:,j]).max() for j in range(88,96)]; print('   largest |w| by row 88-95:',' '.join('%.1f'%x for x in r),'| box, 10+ cells in: %.1f'%np.abs(w[10:-10,10:-10]).max())
