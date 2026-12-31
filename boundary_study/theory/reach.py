"""reach.py <truth> <t0> LABEL=RUN...: how much of a small box's error could a radiating wall touch at all?  Error against the known answer (u, v, p'/rho), 10+ cells in, split into the vertical modes of the column.
A mode of speed c carries signals by itself; error in modes slower than the wind (about 12-20 m/s here) is weather that the wind brings in or takes out, and no outflow condition acts on it.
The share in fast modes is therefore a ceiling on what a radiating wall can remove (part of it is not waves either); the last column is the error left if all of it went."""
import sys,glob,numpy as np,yt; from scipy.linalg import eigh; from multiprocessing import Pool; yt.set_log_level(50)
V=('x_velocity','y_velocity','pressure','density','theta','qv')
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def at(a):
    R,t=a; p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-t)); assert abs(time(p)-t)<5,(R,t); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return np.array([float(x) for x in d.domain_left_edge[:2]]),{v:np.asarray(g[('boxlib',v)]).astype('f8') for v in V}
def modes(m):
    p,th=m['pressure'].mean((0,1)),m['theta'].mean((0,1)); al=1/(m['density']*(1+m['qv'])).mean((0,1)); n=len(p); dp=-np.diff(p); S=np.maximum((al[1:]+al[:-1])/(th[1:]+th[:-1])*np.diff(th)/dp,1e-9); K=np.zeros((n,n)); W=.5*(np.r_[p[0],p[:-1]]-np.r_[p[1:],p[-1]])
    for k in range(n-1): q=1/(S[k]*dp[k]); K[k,k]+=q; K[k+1,k+1]+=q; K[k,k+1]-=q; K[k+1,k]-=q
    K[0,0]+=1/al[0]; ev,E=eigh(K,np.diag(W)); return 1/np.sqrt(ev),E,W
if __name__=='__main__':
    B,t0=sys.argv[1],int(sys.argv[2]); H=[int(h) for h in sys.argv[3].split(',')]; J=[a.split('=') for a in sys.argv[4:]]
    with Pool(6) as P: T=dict(zip(H,P.map(at,[(B,t0+3600*h) for h in H]))); M=iter(P.map(at,[(R,3600*h) for _,R in J for h in H]))
    print('%-22s hour | error m/s | share of its energy: mode 0 | fast (over 20 m/s) | slow | error left without the fast part'%'run')
    for n,R in J:
        for h in H:
            x,m=next(M); o,t=T[h]; i,j=[int(round(v)) for v in (x-o)/3e3]; nx,ny=m['theta'].shape[:2]; t={v:t[v][i:i+nx,j:j+ny] for v in V}; c,E,W=modes(t); s=np.s_[10:-10,10:-10]
            pr=lambda q:(q[s]*W)@E; U,Y,F=pr(m['x_velocity']-t['x_velocity']),pr(m['y_velocity']-t['y_velocity']),pr((m['pressure']-t['pressure'])/(t['density']*(1+t['qv'])))
            f=1/c; pe=((F*f)**2).mean((0,1)); ke=(U**2+Y**2).mean((0,1)); e=ke+pe; fast=c>20; w=e[fast].sum()/e.sum(); rm=np.sqrt(ke.sum()/W.sum())
            print('%-22s %3d  | %5.2f     | %3.0f%% | %3.0f%% | %3.0f%% | %.2f m/s'%(n,h,rm,100*e[0]/e.sum(),100*e[fast].sum()/e.sum(),100*e[~fast].sum()/e.sum(),rm*np.sqrt(1-w)))
    print('mode speeds:',np.round(c[:8],0),' fast modes:',int(fast.sum()))
