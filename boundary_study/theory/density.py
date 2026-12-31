"""Is the density in the driving files dry or moist?  The pressure it gives must balance the weight of the air, layer by layer."""
import numpy as np
exec(open('theory/centre_error.py').read().split("def run(")[0].split('"""',2)[2])
x,y,z,D=frame(F%0); r,th,q=D[0],D[4],D[5]; qc=D[6:11].sum(0); R=287.; e=461.505/287; sl=np.s_[:,20:-20,20:-20]
def test(p,rt): # rt: total density
    L=np.log(p); T=p/rt; lay=np.diff(L,axis=0)+9.81*np.diff(z)[:,None,None]/(.5*(T[1:]+T[:-1])); return (lay*.5*(p[1:]+p[:-1]))[sl]
pd=1e5*(R*r*th*(1+e*q)/1e5)**1.4; pm=1e5*(R*r*th*(1+e*q)/(1+q)/1e5)**1.4
A=test(pd,r*(1+q)); B=test(pm,r); g=np.gradient; 
print('layer error in Pa: read as DRY density (mean, uneven) | read as MOIST density (mean, uneven)')
for k in list(range(0,28,2))+[32,36,40]:
    if k<len(z)-1: print('%6.0f-%5.0f m | %+7.1f %6.1f | %+7.1f %6.1f'%(z[k],z[k+1],A[k].mean(),A[k].std(),B[k].mean(),B[k].std()))
print('summed from 58 m to 3 km: dry %+.0f (uneven %.0f), moist %+.0f (uneven %.0f) Pa'%(*[f(X[1:28].sum(0)) for X in (A,) for f in (np.mean,np.std)],*[f(X[1:28].sum(0)) for X in (B,) for f in (np.mean,np.std)]))
print('surface pressure, hPa: dry %.1f, moist %.1f; at 58 m: dry %.1f, moist %.1f'%tuple(P[k][20:-20,20:-20].mean()/100 for k in (0,1) for P in (pd,pm)))
print('levels 0 and 58 m identical? rho %.2e theta %.2e (largest difference)'%(np.abs(r[1]-r[0]).max(),np.abs(th[1]-th[0]).max()))
