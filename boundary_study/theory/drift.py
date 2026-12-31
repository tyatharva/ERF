"""drift.py TRUTH T0 LABEL=RUN...: where a long run goes wrong: domain-mean u, v, p, theta error by height and hour, and domain-mean rho error."""
import sys,glob,numpy as np,yt; yt.set_log_level(50); from multiprocessing import Pool
V=('x_velocity','y_velocity','theta','pressure','density','z_phys')
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def at(a):
    R,t=a; p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-t)); 
    if abs(time(p)-t)>5: return None
    d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return np.array([float(x) for x in d.domain_left_edge[:2]]),{v:np.asarray(g[('boxlib',v)]).astype('f8') for v in V}
if __name__=='__main__':
    B,t0=sys.argv[1],int(sys.argv[2]); H=(1,3,5,6,7,8,9,10,11); J=[a.split('=') for a in sys.argv[3:]]
    with Pool(8) as P: T=dict(zip(H,P.map(at,[(B,t0+3600*h) for h in H]))); M=iter(P.map(at,[(R,3600*h) for _,R in J for h in H]))
    for n,_ in J:
        print(n)
        for h in H:
            m=next(M)
            if m is None or T[h] is None: continue
            x,m=m; o,t=T[h]; i,j=[int(round(v)) for v in (x-o)/3e3]; nx,ny=m['theta'].shape[:2]; z=m['z_phys'][0,0]; e={v:m[v]-t[v][i:i+nx,j:j+ny] for v in V}
            k=[int(np.abs(z-q).argmin()) for q in (100,1500,3000,5500,9000,12000,15000)]
            print(' %2dh'%h,'u',' '.join('%6.1f'%e['x_velocity'][...,q].mean() for q in k),'| v',' '.join('%6.1f'%e['y_velocity'][...,q].mean() for q in k),'| psfc %+.2f hPa'%(e['pressure'][...,0].mean()/100),'| dp/dx,dy across %+.1f %+.1f hPa'%tuple((np.take(e['pressure'][...,k[2]],range(-14,-10),a).mean()-np.take(e['pressure'][...,k[2]],range(10,14),a).mean())/100 for a in (0,1)))
