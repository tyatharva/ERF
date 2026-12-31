"""Ways to improve C, on 48 cells: heating (heating.py) and moving weather and waves (slice.py), rms error over the middle 28 cells against a 1200-cell domain, 1 2 3 h.
modalX: modes faster than X m/s leave at their own speed, the rest are copied outward at outflow and follow the driving data at inflow.  +wN: a relaxation zone of N cells,
180 s.  lag: the rest reach the wall one cell later, at the speed of the wind.  slowdrv: the rest follow the driving data at outflow too."""
import sys; sys.argv=['x']; src=open('theory/heating.py').read().split("\nS=['davies_aug'")[0]; exec(src.replace("exec(src)","exec(MOD(src))",1).replace("import sys;","""
def MOD(s):
    def r(a,b):
        global _; nonlocal s; assert s.count(a)==1,a; s=s.replace(a,b)
    r("w,tau={'davies_aug':(10,7.5),'davies_wrf':(5,180.)}.get(sch,(0,1.));","sch,*opt=sch.split('+'); w,tau={'davies_aug':(10,7.5),'davies_wrf':(5,180.)}.get(sch,(0,1.)); zs=[o[1:].split('_') for o in opt if o[0]=='w']; w,tau=(int(zs[0][0]),float(zs[0][1]) if len(zs[0])>1 else 180.) if zs else (w,tau); lag=[None,None]; LAG='lag' in opt; SD='slowdrv' in opt; HEAT='nosrc' not in opt;")
    r("else: x=sg*(M[0]@fi)+np.where(ou,M[1]@ui,0)","else:\\n                k_=0 if wl==0 else 1; us=M[1]@ui\\n                if LAG: us=us if lag[k_] is None else lag[k_]\\n                x=sg*(M[0]@fi)+(0 if SD else np.where(ou,us,0))")
    r("psi,ps,u=s; psi=psi/(1+dt*r)","psi,ps,u=s\\n        if LAG:\\n            for k_,c_ in ((0,1),(1,-2)): v_=M[1]@u[:,c_]; lag[k_]=v_ if lag[k_] is None else lag[k_]+dt*np.abs(U)/dx*(v_-lag[k_])\\n        psi=psi/(1+dt*r)")
    r("+SRC(psi.shape[1])","+HEAT*SRC(psi.shape[1])")
    return s
import sys;""",1))
S=['wall_only+w%d_%d'%(w,t) for w in (3,5,8,10) for t in (30,90,180,600)]+['modal12+w%d_%d'%(w,t) for w in (2,3,5) for t in (60,180,600)]
if __name__=='__main__':
    T=3*3600.; K=[('heat',0)]+[(k,sd) for k in ('waves','weather') for sd in (0,1)]; st=lambda k,sd,N:zero(N) if k=='heat' else start(N,sd,k); J=[(s,k,sd) for k,sd in K for s in ['ref']+S]; nm=lambda s,k:s if k=='heat' else s+'+nosrc'
    with Pool(24) as P: R=dict(zip(J,P.map(run,[(nm('wall_only' if s=='ref' else s,k),1200 if s=='ref' else 48,T,st(k,sd,1200 if s=='ref' else 48)) for s,k,sd in J],chunksize=1)))
    mid=lambda q,N:(q[0][:,N//2-14:N//2+14],q[1][:,N//2-14:N//2+14],.5*(q[2][:,1:]+q[2][:,:-1])[:,N//2-14:N//2+14]); nrm=lambda q:np.sqrt((W[:,None]*q[2]**2).sum()+(q[0]**2/Sg[:,None]*-dph[:,None]).sum()+rho[0]*(al[0]**2*q[1]**2).sum())
    print('error, %% of the truth (heating) or of the start (waves, weather); hours 1 2 3\n%-18s %-20s %-20s %-20s mean'%('','heating','waves','weather'))
    for s in S:
        o=[]
        for k in ('heat','waves','weather'):
            for h in (2,4,6):
                e=[]
                for sd in ([0] if k=='heat' else [0,1]): t=R['ref',k,sd]; q=R[s,k,sd]; e.append(np.nan if q is None else 100*nrm(tuple(a-b for a,b in zip(mid(q[h],48),mid(t[h],1200))))/nrm(mid(t[h if k=='heat' else 0],1200)))
                o.append(np.sqrt(np.mean(np.square(e))))
        print('%-18s '%s+' '.join(' '.join('%6.1f'%v for v in o[i:i+3]) for i in (0,3,6))+'  %6.1f'%np.mean(o))
