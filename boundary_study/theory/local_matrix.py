"""Carolina summer, western boundary, the characteristic scheme's repeat with output every 10 min: what the outgoing-wave matrix makes of the departures of single columns when it is built (a) from the mean column of the boundary, as in the runs, (b) from the driving data of the same column.
Departures: outward wind, slope of the geopotential from potential temperature (-alpha theta'/theta), surface pressure left out (small).  Lowest level."""
import sys,glob,inspect,numpy as np,yt; yt.set_log_level(50); sys.path[:0]=['c404','score','theory']; sys.argv2=(sys.argv+['0'])[1]; sys.argv=sys.argv[:1]; import score as S, slowwaves as W
src=inspect.getsource(W.speeds).replace('return np.linalg.eigvals(A)','return A,sc').replace('def speeds','def matrix'); exec(src,W.__dict__)
def P(p,tv,al,u):
    A,sc=W.matrix(p,tv,al,u); e,V=np.linalg.eig(A); return ((V*(e.real>0))@np.linalg.inv(V)).real/sc[:,None]*sc[None,:]
def cols(h): (r,u,v,th,q),z=W.read('e6',h); return [f[0] for f in (r,u,th,q)]
sm=lambda u:np.r_[u[:1],.25*u[:-2]+.5*u[1:-1]+.25*u[2:],u[-1:]]
D={h:cols(h) for h in (2,3)}; e=461.505/287
def state(t): w=min(max(t-2,0),1); r,u,th,q=[(1-w)*a+w*b for a,b in zip(D[2],D[3])]; p=1e5*(r*287*th*(1+e*q)/1e5)**(1004.5/717.5); return r,u,th,q,p,th*(1+e*q)/(1+q),1/(r*(1+q))
print('time, row | departure of the wind inside, outward m/s | at the boundary: mean column, own column | driving wind inward there, boundary mean')
I=int(sys.argv2) if hasattr(sys,'argv2') else 0
for f in sorted(glob.glob('run_dg_e6_wind_A/plt?????'),key=S.time):
    t=S.time(f)/3600
    if not 2.1<t<2.9: continue
    d=yt.load(f); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); X=[np.asarray(g[('boxlib',v)])[I].astype('f8') for v in ('x_velocity','theta','qv')]; r,u,th,q,p,tv,al=state(t); n=64
    PM=P(p.mean(0),tv.mean(0),al.mean(0),sm(sm(-u.mean(0)))); du=-(X[0]-u); tm=X[1]*(1+e*X[2])/(1+X[2]); dt=tm-tv; j0=int(np.abs(du[:,0]).argmax())
    for j in (52,54,56):
        s=np.zeros(2*n); a=-al[j]*dt[j]/tv[j]; s[:n-1]=.5*(a[1:]+a[:-1]); s[n:]=du[j]; PL=P(p[j],tv[j],al[j],sm(sm(-u[j]))); print('%.2f h, row %2d | %6.1f | %6.1f, %6.1f | %.1f, %.2f'%(t,j,du[j,0],(PM@s)[n],(PL@s)[n],u[j,0],u.mean(0)[0]))
