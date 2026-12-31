"""As time_interp.py, but the displacement is ONE vector for the whole column, found from the two outer frames alone
(the one that makes them agree best at mid-time), so the hour being predicted is not used."""
import numpy as np
exec(open('theory/time_interp.py').read().split("N={1:")[0])
N={1:'u',2:'v',4:'theta',5:'qv',9:'qs'}; L=[np.abs(z-t).argmin() for t in (1000,3000,5500,9000)]; T=3600.; out={}
for n in (1,2,3):
    a,b,t=G[n-1][3],G[n+1][3],G[n][3]; best=(9e9,)
    sd={(c,k):t[c][k].std() for c in (1,2,4,5) for k in L[:3]}   # scales only
    for u in np.arange(-6,42.1,3):
        for v in np.arange(-15,30.1,3):
            e=[]; 
            for (c,k),s in sd.items():
                q=shift(a[c][k],-u*T,-v*T)-shift(b[c][k],u*T,v*T); ok=np.isfinite(q); e.append(np.mean(q[ok]**2)/s**2 if ok.mean()>.5 else 9e9)
            m=np.mean(e)
            if m<best[0]: best=(m,u,v)
    _,u,v=best; print('hour %d: the pattern moves at u %.0f, v %.0f m/s (from hours %d and %d)'%(n,u,v,n-1,n+1))
    for k in L:
        for c in N:
            q=t[c][k][J,I]; lin=.5*(a[c][k][J,I]+b[c][k][J,I]); m=.5*(shift(a[c][k],-u*T,-v*T)+shift(b[c][k],u*T,v*T)); ok=np.isfinite(m)
            r=lambda e:np.sqrt(np.mean((e-q)[ok]**2)); out.setdefault((k,c),[]).append((r(lin),r(m)))
print('%-7s'%'z'+''.join('%22s'%N[c] for c in N)+'   linear -> moved')
for k in L: print('%-7.0f'%z[k]+''.join('%22s'%('%.3f -> %.3f (%+.0f%%)'%(*(np.mean(out[k,c],0)*(1e3 if c in (5,9) else 1)),100*(np.mean(out[k,c],0)[1]/np.mean(out[k,c],0)[0]-1))) for c in N))
