"""score.py <big run> LABEL=RUN...: small domains against the truth on the same cells, by hour.  rms error of wind and theta (0-10 km), qv (0-5 km), as a
share of the truth's own change since the start; rain since the start: bias, correlation, rms error.  Inner: the middle 28 x 28 cells, the same in every domain."""
import sys,glob,numpy as np,yt; yt.set_log_level(50)
V=('x_velocity','y_velocity','z_velocity','theta','qv','precip_accum','density','z_phys')
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def load(p):
    d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return [round(float(v)) for v in d.domain_left_edge[:2]],{n:np.asarray(g[('boxlib',n)]).astype('f8') for n in V}
def at(R,t):
    p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-t)); assert abs(time(p)-t)<5,(R,t,time(p)); return p
B=sys.argv[1]; H=(1,2,3); T={h:load(at(B,3600+h*3600))[1] for h in (0,)+H}; z=T[0]['z_phys'][5,5]; K=z<1e4; K5=z<5e3
print('%-16s %4s | %-32s | %-32s | %s'%('run','hour','all but 10 cells: wind theta qv %','middle 28x28: wind theta qv %','rain, middle: bias corr rms mm (truth mean)'))
for a in sys.argv[2:]:
    n,R=a.split('=')
    try: at(R,3*3600)
    except AssertionError: print('%-16s did not reach 3 h'%n); continue
    for h in H:
        x0,m=load(at(R,h*3600)); N=m['theta'].shape[0]; i0,j0=(x0[0]+441000)//3000,(x0[1]+138000)//3000; c=lambda q,e:q[i0+e:i0+N-e,j0+e:j0+N-e]; o=[]
        for e in (10,(N-28)//2):
            f=lambda v,k:np.sqrt(sum(((m[q][e:N-e,e:N-e]-c(T[h][q],e))[...,k]**2).mean() for q in v)/sum(((c(T[h][q],e)-c(T[0][q],e))[...,k]**2).mean() for q in v))*100; o.append('%8.0f %8.0f %8.0f'%(f(('x_velocity','y_velocity'),K),f(('theta',),K),f(('qv',),K5)))
        e=(N-28)//2; r=m['precip_accum'][e:N-e,e:N-e,0]; t=(c(T[h]['precip_accum'],e)-c(T[0]['precip_accum'],e))[...,0]; print('%-16s %4d | %-32s | %-32s | %.2f %+.3f %.2f (%.2f)'%(n,h,*o,r.mean()/t.mean(),np.corrcoef(r.ravel(),t.ravel())[0,1],np.sqrt(((r-t)**2).mean()),t.mean()))
