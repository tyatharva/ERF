"""slice.py with weather and waves arriving from outside, and driving data that are the truth (1200 cells) stored every hour or every 5 min and
interpolated linearly in time, as a real forecast gets them.  Score: rms error against the truth, % of the truth's own rms, hours 1-6."""
import sys; sys.argv=['x']
exec(open('theory/slice.py').read().split("S=['davies_aug'")[0]); N=48; G=2
def init(seed):
    NB=1200; rg=np.random.default_rng(seed); x=(np.arange(NB)-NB/2+.5)*dx; xf=(np.arange(NB+1)-NB/2)*dx; psi=np.zeros((n-1,NB)); ps=np.zeros((1,NB)); u=np.zeros((n,NB+1)); ph=.5*(p[1:]+p[:-1])
    for i in range(160):
        x0,L=rg.uniform(-1.6e6,1.6e6),rg.uniform(12e3,40e3); g=lambda y:np.exp(-((y-x0)/L)**2); a,b=rg.normal(size=2)
        if i%2: m=rg.integers(1,5); s=rg.choice([-1,1]); e=E[:,m]/np.abs(E[:,m]).max(); f=np.outer(e*c[m]*a,g(x)); u+=s*np.outer(e*a,g(xf)); ps+=f[:1]/al[0]; psi+=np.diff(f,axis=0)/dph[:,None]
        else: z0,H=rg.uniform(5e4,9.5e4),rg.uniform(5e3,1.5e4); psi+=np.outer(-(.5*(al[1:]+al[:-1]))/300*a*np.exp(-((ph-z0)/H)**2),g(x)); u+=np.outer(b*np.exp(-((p-z0)/H)**2),g(xf))
    return psi,ps,u
HRS=4; dt=.35*dx/(c[0]+U.max()); PER=int(np.ceil(300/dt)); dt=300/PER; NT=HRS*12*PER; out=U[:,None]>0
phi=lambda psi,ps: al[0]*ps+np.concatenate([np.zeros((1,psi.shape[1])),np.cumsum(psi*dph[:,None],0)])
def step(s,D,wall,r,rf):                                            # D(frac): driving state with G ghost cells a side, at a fraction of the step
    def rhs(s,D):
        psi,ps,u=s; f=phi(psi,ps); u=wall(f,u,D); om=-np.cumsum((np.diff(u,axis=1)/dx*W[:,None])[::-1],0)[::-1]; oh=om[1:]
        def adv(a,vel,d):
            v=vel[:,None]; lo=np.where(v>0,d[:,:G],np.repeat(a[:,:1],2,1)); hi=np.where(v>0,np.repeat(a[:,-1:],2,1),d[:,-G:]); return v*ddx(a,vel,lo,hi)
        du=-adv(u,U,D[2]); du[:,1:-1]-=np.diff(f,axis=1)/dx; ow=.5*(oh[:,1:]+oh[:,:-1])*Up[:,None]; q=np.zeros_like(du[:,1:-1]); q[1:]+=.5*ow; q[:-1]+=.5*ow; du[:,1:-1]-=q; du[:,0]=du[:,-1]=0
        return -adv(psi,Uh,D[0])-Sg[:,None]*oh,-adv(ps,U[:1],D[1])+om[:1],du
    t=s
    for co,fr in ((1/3,0),(1/2,1/3),(1.,1/2)): k=rhs(t,D(fr)); t=tuple(a+co*dt*b for a,b in zip(s,k))
    d=D(1.); psi,ps=[(a+dt*r*b[:,G:-G])/(1+dt*r) for a,b in zip(t[:2],d[:2])]; u=(t[2]+dt*rf*d[2][:,G:-G])/(1+dt*rf); return psi,ps,wall(phi(psi,ps),u,d)
def truth(seed):
    s=init(seed); NB=1200; Z=[np.zeros((a.shape[0],a.shape[1]+4)) for a in s]; r=np.zeros(NB); rf=np.zeros(NB+1); o=NB//2-24; keep=[]
    def wall(f,u,D): u=u.copy(); u[:,0]=u[:,-1]=0; return u
    cutg=lambda s:(s[0][:,o-G:o+N+G].copy(),s[1][:,o-G:o+N+G].copy(),s[2][:,o-G:o+N+1+G].copy())
    for it in range(NT+1):
        if it%PER==0: keep.append(cutg(s))
        s=step(s,lambda f:Z,wall,r,rf)
    return keep                                                     # every 5 min
def small(a):
    sch,every,K=a; name,_,relax=sch.partition('+'); w,tau={'davies_aug':(10,7.5),'davies_wrf':(5,180.)}.get(name,(0,1.)); w,tau=(lambda q:(int(q[0]),float(q[1])))(relax[1:].split('_')) if relax else (w,tau)
    r=np.zeros(N); 
    for i in range(w): r[i]=r[N-1-i]=((w-i)/w)**2/tau
    rf=np.maximum(np.r_[r,0],np.r_[0,r]); M=modal(float(name[5:])) if name.startswith('modal') else None; P=PER*every
    def Dr(t): i=min(int(t//P),(len(K)-1)//every-1); b=t/P-i; return tuple((1-b)*x+b*y for x,y in zip(K[i*every],K[(i+1)*every]))
    def wall(f,u,D):
        u=u.copy(); fd=phi(D[0],D[1])[:,G:-G]; e=f-fd; d=D[2][:,G:-G]
        for wl,nx,h,sg,ou in ((0,1,1.5*e[:,0]-.5*e[:,1],-1,U<0),(-1,-2,1.5*e[:,-1]-.5*e[:,-2],1,U>0)):
            ui=u[:,nx]-d[:,nx]
            x=0 if name in ('davies_aug','davies_wrf','wall_only') else np.where(ou,ui,0) if name=='open' else np.where(ou,.5*(ui+sg*h/ca),0) if name=='nscbc_sound' else sg*(M[0]@h)+np.where(ou,M[1]@ui,0)
            u[:,wl]=d[:,wl]+x
        return u
    s=(K[0][0][:,G:-G],K[0][1][:,G:-G],K[0][2][:,G:-G]); res=[]
    for it in range(NT+1):
        if it and it%(12*PER)==0: res.append(s)
        s=step(s,lambda f:Dr(it+f),wall,r,rf)
        if not np.isfinite(s[2]).all(): return None
    return res
ctr=lambda s:(s[0],s[1],.5*(s[2][:,1:]+s[2][:,:-1])); reg={'in':np.r_[10:38],'edge':np.r_[0:10,38:48]}; pick=lambda s,q:tuple(a[:,q] for a in s)
S=['davies_aug','wall_only+w5_90','davies_wrf','wall_only','nscbc_sound','modal20','modal5','modal12+w3_600','modal12+w5_180']
if __name__=='__main__':
    seeds=range(3)
    with Pool(24) as P:
        T=P.map(truth,seeds); J=[(s,e,sd) for e in (12,1) for s in S for sd in seeds]; R=dict(zip(J,P.map(small,[(s,e,T[sd]) for s,e,sd in J],chunksize=1)))
    tr=lambda sd,h:ctr(tuple(a[:,G:-G] for a in T[sd][12*h]))
    for e in (12,1):
        print('driving data every %d min | 10+ cells from walls, hours 1..4, mean | outer 10 cells, mean'%(5*e))
        for s in S:
            f=lambda q,h:np.sqrt(sum(norm(pick(tuple(a-b for a,b in zip(ctr(R[s,e,sd][h-1]),tr(sd,h))),reg[q]))**2 for sd in seeds)/sum(norm(pick(tr(sd,h),reg[q]))**2 for sd in seeds))*100
            print('  %-13s'%s,'blew up' if any(R[s,e,sd] is None for sd in seeds) else ' | '.join([' '.join('%5.1f'%f('in',h) for h in range(1,5))+'  %5.1f'%np.mean([f('in',h) for h in range(1,5)]),'%5.1f'%np.mean([f('edge',h) for h in range(1,5)])]))
