"""Predict the frame at hour n from hours n-1 and n+1 (a 2 h gap), over the small domain: linear in time, against moving
both frames along with the wind (the mean wind of each level) and with the best single displacement."""
import numpy as np
from scipy.ndimage import map_coordinates
F='frames11/3d/ERF_IC_2020_12_28_0%d_00.bin'
def frame(p):
    h=np.fromfile(p,'<i4',4); a=np.fromfile(p,'<f4',offset=16).astype('f8'); nx,ny,nz,nd=map(int,h); n=nx*ny
    x,y,z=np.split(a[2*n:2*n+nx+ny+nz],[nx,nx+ny]); return x,y,z,a[2*n+nx+ny+nz:].reshape(nd,nz,ny,nx)
G=[frame(F%h) for h in range(5)]; x,y,z,_=G[0]; dx,dy=x[1]-x[0],y[1]-y[0]; print('frame spacing %.0f m x %.0f m'%(dx,dy))
bx=(x>=-417e3)&(x<=-129e3); by=(y>=-117e3)&(y<=171e3); J,I=np.meshgrid(np.where(by)[0],np.where(bx)[0],indexing='ij')
def shift(f,sx,sy): return map_coordinates(f,[J+sy/dy,I+sx/dx],order=1,cval=np.nan)
N={1:'u',2:'v',4:'theta',5:'qv',9:'qs'}; print('%-7s %-6s %9s %9s %9s %9s | wind m/s, best m/s, share of points usable'%('z','field','rms(t)','linear','wind','best'))
for zt in (1000,3000,5500,9000):
    k=np.abs(z-zt).argmin(); R={c:[] for c in N}
    for n in (1,2,3):
        a,b,t=G[n-1][3],G[n+1][3],G[n][3]; U,V=[np.mean([g[c][k][np.ix_(by,bx)].mean() for g in (a,b)]) for c in (1,2)]; T=3600.
        for c in N:
            q=t[c][k][J,I]; A=lambda u,v:.5*(shift(a[c][k],-u*T,-v*T)+shift(b[c][k],u*T,v*T)); lin=A(0,0); w=A(U,V); best=(9e9,)
            for u in np.linspace(-5,60,14):
                for v in np.linspace(-20,40,13):
                    e=A(u,v); ok=np.isfinite(e)
                    if ok.mean()>.5: best=min(best,(np.sqrt(np.mean((e-q)[ok]**2))/np.sqrt(np.mean((lin-q)[ok]**2)),u,v))
            ok=np.isfinite(w); r=lambda e:np.sqrt(np.mean((e-q)[ok]**2)); R[c].append((q[ok].std(),r(lin),r(w),best[0]*r(lin),np.hypot(U,V),np.hypot(*best[1:]),ok.mean()))
    for c in N: m=np.mean(R[c],0); s=1e3 if c in (5,9) else 1; print('%-7.0f %-6s %9.3f %9.3f %9.3f %9.3f | %5.1f %5.1f %4.0f%%'%(z[k],N[c],*(m[:4]*s),*m[4:6],100*m[6]))
