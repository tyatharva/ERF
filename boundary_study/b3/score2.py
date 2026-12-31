"""score2.py [t0=3600] [hours=1,2,3] [inner=28] [z=1] <truth run> LABEL=RUN...: b3/score.py for any truth and any small box on its cells, terrain included (levels follow the ground in both; heights
above the ground of the lowest cell).  rms error of wind and theta (below 10 km), qv (below 5 km) in % of the truth's change since the start; wind also in m/s; rain since the start.
Last column: cells of the whole box with less than 1 m/s of wind error (rms over 0-10 km), out of all."""
import sys,glob,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50)
V=('x_velocity','y_velocity','theta','qv','precip_accum','z_phys'); opt={'t0':'3600','hours':'1,2,3','inner':'28'}; A=[]
for a in sys.argv[1:]:
    k,_,v=a.partition('='); 
    if k in opt: opt[k]=v
    else: A.append(a)
t0=int(opt['t0']); H=tuple(int(h) for h in opt['hours'].split(',')); IN=int(opt['inner']); B=A[0]; J=[a.split('=') for a in A[1:]]
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def load(p): d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return np.array([float(v) for v in d.domain_left_edge[:2]]),{n:np.asarray(g[('boxlib',n)]).astype('f4') for n in V}
def at(R,t):
    p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-t)); assert abs(time(p)-t)<5,(R,t,time(p)); return load(p)
def truth(h): return at(B,t0+3600*h)
def one(a):
    (n,R),h=a
    try: return at(R,3600*h)
    except (AssertionError,ValueError): return None
if __name__=='__main__':
    with Pool(8) as P: T=dict(zip((0,)+H,P.map(truth,(0,)+H))); M=P.map(one,[(j,h) for j in J for h in H],chunksize=1)
    o=T[0][0]; M=iter(M); print('%-18s %4s | %-22s | %-30s | %-27s | %s'%('run','hour','all but 10: wind th qv','middle %d: wind th qv %%, m/s'%IN,'rain bias corr rms (truth)','good cells'))
    for n,R in J:
        for h in H:
            m=next(M)
            if m is None: print('%-18s %4d did not get there'%(n,h)); continue
            x,m=m; i,j=[int(round(float(v))) for v in (x-o)/3e3]; nx,ny=m['theta'].shape[:2]; c=lambda t,q:T[t][1][q][i:i+nx,j:j+ny]; z=c(0,'z_phys'); dz=np.abs(z-m['z_phys']).max(); K,K5=z<1e4,z<5e3; out=[]
            if h==H[0] and dz>1: print('   heights differ by up to %.0f m'%dz)
            E={q:(m[q]-c(h,q)).astype('f8') for q in V[:5]}; D={q:(c(h,q)-c(0,q)).astype('f8') for q in V[:5]}
            for ex,ey in ((10,10),((nx-IN)//2,(ny-IN)//2)):
                s=np.s_[ex:nx-ex,ey:ny-ey]; r=lambda F,v,k:np.sqrt(sum((F[q][s][k[s]]**2).mean() for q in v))
                if nx-2*ex<4: out.append((np.nan,)*4); continue
                out.append([100*r(E,v,k)/r(D,v,k) for v,k in ((V[:2],K),(V[2:3],K),(V[3:4],K5))]+[r(E,V[:2],K)])
            f=m['precip_accum'][s][...,0].astype('f8'); t=D['precip_accum'][s][...,0]; w=np.sqrt(((E['x_velocity']**2+E['y_velocity']**2)*K).sum(2)/K.sum(2))
            print('%-18s %4d | %6.1f %6.1f %6.1f   | %6.1f %6.1f %6.1f %6.2f    | %.2f %+.3f %.2f (%.2f)     | %d of %d'%(n,h,*out[0][:3],*out[1],f.mean()/t.mean(),np.corrcoef(f.ravel(),t.ravel())[0,1],np.sqrt(((f-t)**2).mean()),t.mean(),(w<1).sum(),w.size))
