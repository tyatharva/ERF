"""density.py on the ocean domain only (no terrain below the levels), and what the wrong reading does to pressure, temperature and saturation."""
import numpy as np
exec(open('theory/centre_error.py').read().split("def run(")[0].split('"""',2)[2])
R=287.; e=461.505/287
for h in (0,2):
    x,y,z,D=frame(F%h); s=np.ix_(range(len(z)),(y>=-117e3)&(y<=171e3),(x>=-417e3)&(x<=-129e3)); r,th,q=[D[c][s] for c in (0,4,5)]
    def lay(p,rt): T=p/rt; return (np.diff(np.log(p),axis=0)+9.81*np.diff(z)[:,None,None]/(.5*(T[1:]+T[:-1])))*.5*(p[1:]+p[:-1])
    P={'dry':1e5*(R*r*th*(1+e*q)/1e5)**1.4,'moist':1e5*(R*r*th*(1+e*q)/(1+q)/1e5)**1.4}; L={'dry':lay(P['dry'],r*(1+q)),'moist':lay(P['moist'],r)}
    print('hour',h); 
    for n in P:
        a=L[n]; print('  read as %-5s: rms layer error 58 m-3 km %.1f Pa, 3-9 km %.1f Pa | summed 58 m-3 km: mean %+.0f, uneven %.0f Pa | p at 58 m %.1f hPa'%(n,np.sqrt((a[1:27]**2).mean()),np.sqrt((a[27:40]**2).mean()),a[1:27].sum(0).mean(),a[1:27].sum(0).std(),P[n][1].mean()/100))
    k=[1,11,20,27,33]; T={n:th*(P[n]/1e5)**(R/1004.5) for n in P}; es=lambda T:611.2*np.exp(17.67*(T-273.15)/(T-29.65)); rh={n:q/(.622*es(T[n])/(P[n]-es(T[n]))) for n in P}
    for j in k: print('  z %5.0f m: T dry-moist %+.2f K; relative humidity read dry %.1f%%, moist %.1f%%'%(z[j],(T['dry']-T['moist'])[j].mean(),100*rh['dry'][j].mean(),100*rh['moist'][j].mean()))
