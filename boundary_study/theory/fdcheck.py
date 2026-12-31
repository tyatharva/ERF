"""fdcheck.py: the runs of tools/check_fd.sh. Option off: FD against CB. On, at 1 h: error against CONUS404, mean pressure at 12 m and in the wall cells, largest |w| there and in the corners."""
import sys; sys.argv=['x','d']; exec(open('c404/score.py').read().split("if __name__=='__main__':")[0]); import yt; yt.set_log_level(50)
def rd(p): d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return lambda v,d=d:np.asarray(g[('boxlib',v)]).astype('f8')
last=lambda n:sorted(glob.glob('t/fd_%s/plt?????'%n))[-1]
for m in ('dav','wind'):
    x,y=rd(last(m+'_CB')),rd(last(m+'_FD')); print('%-5s FD against CB at %g s, option off: rms %s, pressure %.4f Pa'%(m,time(last(m+'_FD')),' '.join('%s %.6f'%(v,np.sqrt(((x(v)-y(v))**2).mean())) for v in V),np.sqrt(((x('pressure')-y('pressure'))**2).mean())))
T,z=frame('d','hours',1); print('\n%-34s %5s | %-23s | %-23s | %8s %8s | %s'%('1 h, December, hourly','s','middle: wind theta qv','outer 10: wind theta qv','p mean','p rim','largest |w|: box, rim 5 cells, corners'))
for n,R in (('tuned Davies, with outlet','run_c4_d_davies_h1'),('neither density nor outlet','t/fd_bare'),('full Davies','t/fd_full'),('full Davies with outlet','t/fd_full_outlet'),('full Davies, 240 s','t/fd_full_240s'),('wind-aware','run_c4_d_wind_h1')):
    p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-3600)); a=rd(p); e=err([a(v) for v in V],T,z); w=np.abs(a('z_velocity')); P=a('pressure')[...,0]/100; m=np.ones(P.shape,bool); m[5:-5,5:-5]=False
    c=max(w[s].max() for s in (np.s_[:5,:5],np.s_[-5:,:5],np.s_[:5,-5:],np.s_[-5:,-5:])); print('%-34s %5.0f | %7.3f %7.3f %7.3f | %7.3f %7.3f %7.3f | %8.2f %8.2f | %.1f %.1f %.1f'%(n,time(p),*e[:6],P.mean(),P[m].mean(),w.max(),w[m].max(),c))
