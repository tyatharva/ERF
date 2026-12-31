"""Known-answer test of boundary schemes in a linear hydrostatic x-z slice (3 km cells, the case's own column of theta and west wind, with
its shear).  Departures from the driving data (which here is right: departure zero) start inside a 96-cell domain and must leave.  Truth: the
same start in a domain 1200 cells wide, from whose walls the fastest wave (289 m/s) cannot return in 3 h.  Score: rms error inside (10 cells or more from the walls), as a share of the start's rms;
then the same over the outer 10 cells of each side."""
import numpy as np,yt,sys; from multiprocessing import Pool; from scipy.linalg import eigh; yt.set_log_level(50)
d=yt.load('run_B1_wall_only/plt00000'); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); V=lambda n:np.asarray(g[('boxlib',n)]).astype('f8').mean((0,1))
p,th,rho,U=V('pressure'),V('theta'),V('density'),V('x_velocity'); al=1/rho; n=len(p); dx=3e3; ca=340.
dph=np.diff(p); Sg=np.maximum(-(.5*(al[1:]+al[:-1])/(.5*(th[1:]+th[:-1])))*np.diff(th)/dph,1e-9)
W=np.empty(n); W[1:-1]=.5*(p[:-2]-p[2:]); W[0]=.5*(p[0]-p[1]); W[-1]=.5*(p[-2]-p[-1]); Up=np.diff(U)/dph; Uh=.5*(U[1:]+U[:-1])
K=np.zeros((n,n))
for k in range(n-1): q=1/(Sg[k]*-dph[k]); K[k,k]+=q; K[k+1,k+1]+=q; K[k,k+1]-=q; K[k+1,k]-=q
K[0,0]+=rho[0]; ev,E=eigh(K,np.diag(W)); c=1/np.sqrt(ev)          # E' W E = 1
def modal(cut):                                                    # wall wind = +-A f + B u for modes faster than cut
    m=c>cut; P=E[:,m]@(E[:,m].T*W); return E[:,m]@(E[:,m].T*W/c[m][:,None]),np.eye(n)-P,int(m.sum())
def ddx(f,u,lo,hi):                                                # upwind-biased 3rd order; lo, hi: two ghost cells a side
    F=np.concatenate([lo,f,hi],1); m2,m1,c0,p1,p2=[F[:,i:i+f.shape[1]] for i in range(5)]; u=u[:,None]
    return np.where(u>0,(m2-6*m1+3*c0+2*p1),(-p2+6*p1-3*c0-2*m1))/(6*dx)
def run(a):
    sch,N,T,start=a; psi,ps,u=[x.copy() for x in start]; dt=.35*dx/(c[0]+U.max()); nt=int(np.ceil(T/dt)); dt=T/nt; Z=np.zeros
    w,tau={'davies_aug':(10,7.5),'davies_wrf':(5,180.)}.get(sch,(0,1.)); r=Z(N); 
    for i in range(w): r[i]=r[N-1-i]=((w-i)/w)**2/tau
    rf=np.maximum(np.r_[r,0],np.r_[0,r]) if w else Z(N+1); M=modal(float(sch[5:])) if sch.startswith('modal') else None; out=U[:,None]>0
    def phi(psi,ps): return al[0]*ps+np.concatenate([Z((1,psi.shape[1])),np.cumsum(psi*dph[:,None],0)])
    def wall(f,u):
        u=u.copy()
        for wl,ui,fi,sg,ou in ((0,u[:,1],1.5*f[:,0]-.5*f[:,1],-1,U<0),(-1,u[:,-2],1.5*f[:,-1]-.5*f[:,-2],1,U>0)):
            if sch in ('davies_aug','davies_wrf','wall_only'): x=0*ui
            elif sch=='open': x=np.where(ou,ui,0)
            elif sch=='nscbc_sound': x=np.where(ou,.5*(ui+sg*fi/ca),0)           # sound-wave characteristic at outflow, driving wind at inflow
            elif sch=='sound_all': x=sg*fi/ca
            else: x=sg*(M[0]@fi)+np.where(ou,M[1]@ui,0)
            u[:,wl]=x
        return u
    def rhs(psi,ps,u):
        f=phi(psi,ps); u=wall(f,u); om=np.cumsum((np.diff(u,axis=1)/dx*W[:,None])[::-1],0)[::-1]    # downward mass flux gathered from the top
        om=-om; oh=om[1:]; gh=lambda a:(Z((a.shape[0],2)),Z((a.shape[0],2)))
        def adv(a,vel):
            lo=np.where(vel[:,None]>0,0,np.repeat(a[:,:1],2,1)); hi=np.where(vel[:,None]>0,np.repeat(a[:,-1:],2,1),0); return vel[:,None]*ddx(a,vel,lo,hi)
        dpsi=-adv(psi,Uh)-Sg[:,None]*oh; dps=-adv(ps,U[:1])+om[:1]; du=-adv(u,U); du[:,1:-1]-=np.diff(f,axis=1)/dx
        ow=.5*(oh[:,1:]+oh[:,:-1])*Up[:,None]; s=Z((n,N-1)); s[1:]+=.5*ow; s[:-1]+=.5*ow; du[:,1:-1]-=s; du[:,0]=du[:,-1]=0
        return dpsi,dps,du
    res=[]; keep=[int(round(nt*q)) for q in np.linspace(0,1,7)]; 
    for it in range(nt+1):
        if it in keep: res.append((psi.copy(),ps.copy(),u.copy()))
        s0=(psi,ps,u); s=s0
        for co in (1/3,1/2,1.): k=rhs(*s); s=tuple(a+co*dt*b for a,b in zip(s0,k))
        psi,ps,u=s; psi=psi/(1+dt*r); ps=ps/(1+dt*r); u=wall(phi(psi,ps),u/(1+dt*rf))
        if not np.isfinite(u).all() or np.abs(u).max()>1e3: return None
    return res
def start(N,seed,kind):                                            # blobs inside the middle 60 cells; 'waves': modes 0-4 going either way; 'weather': theta and wind blobs
    rg=np.random.default_rng(seed); x=(np.arange(N)-N/2+.5)*dx; xf=(np.arange(N+1)-N/2)*dx; psi=np.zeros((n-1,N)); ps=np.zeros((1,N)); u=np.zeros((n,N+1))
    for _ in range(6):
        x0,L=rg.uniform(-60e3,60e3),rg.uniform(12e3,30e3); G=lambda y:np.exp(-((y-x0)/L)**2)
        if kind=='waves': m=rg.integers(0,5); s=rg.choice([-1,1]); a=rg.normal(); e=E[:,m]/np.abs(E[:,m]).max(); f=np.outer(e*c[m]*a,G(x)); u+=s*np.outer(e*a,G(xf)); ps+=f[:1]/al[0]; psi+=np.diff(f,axis=0)/dph[:,None]
        else: z0,H=rg.uniform(5e4,9.5e4),rg.uniform(5e3,1.5e4); a=rg.normal(); ph=.5*(p[1:]+p[:-1]); psi+=np.outer(-(.5*(al[1:]+al[:-1]))/300*a*np.exp(-((ph-z0)/H)**2),G(x)); u+=np.outer(rg.normal()*np.exp(-((p-z0)/H)**2),G(xf))
    return psi,ps,u
def norm(s): return np.sqrt((W[:,None]*(s[2]**2)).sum()+(s[0]**2/Sg[:,None]*-dph[:,None]).sum()+rho[0]*(al[0]*s[1]**2*al[0]).sum())
cut=lambda s,a,b:(s[0][:,a:b],s[1][:,a:b],.5*(s[2][:,a:b]+s[2][:,a+1:b+1]))
S=['davies_aug','davies_wrf','wall_only','open','nscbc_sound','sound_all','modal100','modal50','modal30','modal20','modal12']
if __name__=='__main__':
    T=3*3600.; NB=1200; seeds=range(3); print('wave speeds',np.round(c[:8]),'| west wind min %.0f, mass mean %.0f, max %.0f m/s'%(U.min(),(U*W).sum()/W.sum(),U.max()))
    J=[(s,k,sd) for k in ('waves','weather') for sd in seeds for s in ['ref']+S]
    def full(j): pass
    A=[(('wall_only',NB,T,start(NB,sd,k)) if s=='ref' else (s,96,T,start(96,sd,k))) for s,k,sd in J]
    with Pool(8) as P: R=dict(zip(J,P.map(run,A,chunksize=1)))
    for k in ('waves','weather'):
        print(k,'- error inside, % of the start, at 0.5 1 1.5 2 2.5 3 h (truth: what is still inside)'); o=NB//2-48; tr=[]
        for s,(lo,hi) in [(s,z) for z in ((10,86),(0,96)) for s in ['truth']+S]:
            if s=='truth': print('   -- '+('10 or more cells from the walls' if lo else 'outer 10 cells of each side'))
            e=[]; outer=lambda q:q if lo else tuple(np.concatenate([a[:,:10],a[:,86:]],1) for a in q)
            for sd in seeds:
                ref=[outer(cut(q,o+lo,o+hi)) for q in R['ref',k,sd]]; n0=norm(cut(R['ref',k,sd][0],o,o+96))
                if s=='truth': e.append([norm(q)/n0 for q in ref[1:]]); continue
                r=R[s,k,sd]; e.append([np.nan]*6 if r is None else [norm(tuple(a-b for a,b in zip(outer(cut(q,lo,hi)),t)))/n0 for q,t in zip(r[1:],ref[1:])])
            print('  %-12s'%s,' '.join('%6.1f'%(100*v) for v in np.sqrt(np.mean(np.square(e),0))))
