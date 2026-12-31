"""Why August's columns are out of balance: is the model at rest in its OWN vertical force balance (p - p0 against buoyancy type 2 about the base state it built) while the real one is broken?
Base state as erf_enforce_hse left it: r0 = density at the start, qv0 = qv at the start, p0 = pres_hse, th0 = dry equation of state of p0 and r0.  Column means 10 cells in."""
import glob,os,numpy as np,yt; yt.set_log_level(50); H=os.path.expanduser('~/'); g_=9.81
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
for n,R in {'Aug Davies':H+'ERF/run_M_davies','Aug NSCBC':H+'ERF/run_M_nscbc','new Davies':'run_A6_davies_aug'}.items():
    P=sorted(glob.glob(R+'/plt?????'),key=time); S=None
    for h in range(4):
        d=yt.load(min(P,key=lambda q:abs(time(q)-3600*h))); G=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(G[('boxlib',v)]).astype('f8')[10:-10,10:-10]
        z=A('z_phys')[40,40]; r,p,p0,t,q=A('density'),A('pressure'),A('pres_hse'),A('theta'),A('qv'); qt=sum(A(v) for v in ('qc','qrain','qi','qsnow','qgraup')); m=lambda a:a.mean((0,1)); dz=np.diff(z); f=lambda a:.5*(a[...,1:]+a[...,:-1])
        if S is None: S=(r,q,1e5/(287*r)*(p0/1e5)**(1/1.4)); r0,q0,th0=S; k=[np.abs(z-c).argmin() for c in (15,1500,5000,9000,14000)]; print(n,'| start: base theta minus real theta at 0 1.5 5 9 14 km: '+' '.join('%+.2f'%m(th0-t)[i] for i in k)+' K; p0 minus p '+' '.join('%+.1f'%(m(p0-p)[i]/100) for i in k)+' hPa')
        T0=th0*(p0/1e5)**(287/1004.5); T=p/(287*r*(1+1.608*q)); Q=.61*(q-q0)-qt+(T-T0)/T0
        b2=(f(r0)*g_*f(Q)*dz).sum(-1).mean()/100; dp=((p-p0)[...,-1]-(p-p0)[...,0]).mean()/100; W=-(g_*(f(r*(1+q+qt))*dz)).sum(-1).mean()/100; DP=(p[...,-1]-p[...,0]).mean()/100
        print('  %d h | what the model balances: p-p0 top minus bottom %+.1f, its buoyancy %+.1f hPa, left over %+.1f | the real balance: pressure %+.1f, weight %+.1f, left over %+.1f | base state: %+.1f against its weight %+.1f'%(h,dp,b2,b2-dp,DP,W,W-DP,(p0[...,-1]-p0[...,0]).mean()/100,-(g_*(f(r0)*dz)).sum(-1).mean()/100))
