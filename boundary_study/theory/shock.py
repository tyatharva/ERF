"""Does the starting rebalance change the pressure differently from column to column?  Even changes are harmless; uneven ones push the air.
dp = model pressure at start - pressure of the driving data.  The wind it would drive in 10 min is grad(dp)/rho x 600 s."""
import numpy as np
exec(open('theory/top.py').read().split("K=[np.abs")[0].split('"""',2)[2])
d=yt.load('run_B1_wall_only/plt00000'); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); f=lambda n:np.asarray(g[('boxlib',n)]).astype('f8')
p,rho,th,qv,ph=f('pressure'),f('density'),f('theta'),f('qv'),f('pres_hse')
I=lambda c:RI((fr[0][2],fr[0][1],fr[0][0]),fr[0][3][c])(Q).transpose(2,1,0)
rf,tf,qf=I(0),I(4),I(5); pf=1e5*(287*rf*tf*(1+qf*461.505/287)/1e5)**1.4
dp=p-pf; B=np.s_[3:93,3:93]
def hyd(p,r,q):   # how far from hydrostatic balance, as a share of gravity
    return (np.diff(p,axis=2)/np.diff(z)+9.81*.5*((r*(1+q))[...,1:]+(r*(1+q))[...,:-1]))/(9.81*.5*(r[...,1:]+r[...,:-1]))
hf,hm=hyd(pf,rf,qf),hyd(p,rho,qv)
print('%7s | %9s %9s | %-22s | %-26s | %s'%('z','mean dp','uneven dp','its push, m/s in 10min','share of its size: driving p','out of balance, % of g: driving mean, rms; model mean, rms | density change mean %, uneven %'))
for zt in (100,1000,3000,5500,8000,10000,12000,14000,16000,18000):
    k=min(np.abs(z-zt).argmin(),94); e=dp[...,k]; gx,gy=np.gradient(e,3000.); push=np.sqrt(((gx**2+gy**2)/rf[...,k]**2)[B].mean())*600; r=100*(rho/rf-1)[...,k][B]
    print('%7.0f | %9.1f %9.1f | %22.2f | %26.2f | %6.2f %5.2f; %6.3f %5.3f | %+.2f %.2f'%(z[k],e[B].mean(),e[B].std(),push,e[B].std()/pf[...,k][B].std(),100*hf[...,k][B].mean(),100*hf[...,k][B].std(),100*hm[...,k][B].mean(),100*hm[...,k][B].std(),r.mean(),r.std()))
