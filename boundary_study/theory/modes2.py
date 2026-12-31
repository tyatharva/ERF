"""1. Vertical modes of the case's own column (hydrostatic, compressible, lid at the model top): their wave speeds.
2. How much of an outgoing wave of each mode comes back from each lateral boundary scheme (one-dimensional linear waves, 3 km cells).
3. Which modes the model's departure from the driving data is made of."""
import numpy as np,yt; from scipy.linalg import eigh; yt.set_log_level(50)
d=yt.load('run_B1_wall_only/plt00000'); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); V=lambda n:np.asarray(g[('boxlib',n)]).astype('f8').mean((0,1))
p,th,rho=V('pressure'),V('theta'),V('density'); U=V('x_velocity'); al=1/rho; n=len(p); dp=-np.diff(p)
Sg=np.maximum(-(.5*(al[1:]+al[:-1])/(.5*(th[1:]+th[:-1])))*np.diff(th)/np.diff(p),1e-9)      # S=-(alpha/theta) dtheta/dp
K=np.zeros((n,n)); 
for k in range(n-1):
    q=1/(Sg[k]*dp[k]); K[k,k]+=q; K[k+1,k+1]+=q; K[k,k+1]-=q; K[k+1,k]-=q
K[0,0]+=rho[0]; W=np.empty(n); W[1:-1]=.5*(p[:-2]-p[2:]); W[0]=.5*dp[0]; W[-1]=.5*dp[-1]
ev,E=eigh(K,np.diag(W)); c=1/np.sqrt(ev); print('wave speed of modes 0-9 (m/s):',np.round(c[:10],1)); print('mean west wind by height: ',np.round(U[[5,20,40,60]],1),'m/s; sound speed near 340')
def reflect(cn,scheme,U0=0.,lam=60e3,dx=3e3,N=400,ca=340.):
    xc=(np.arange(N)+.5)*dx; xf=np.arange(N+1)*dx; x0=(N-70)*dx; s=lam/4; G=lambda x:np.exp(-((x-x0)/s)**2)*np.cos(2*np.pi*(x-x0)/lam)
    f=cn*G(xc); u=G(xf); dt=.4*dx/(cn+U0+1); T=(70*dx*2.0)/(cn+U0) if U0<cn else 0
    w,tau={'davies_aug':(10,7.5),'davies_wrf':(5,180.)}.get(scheme,(0,1.)); Kc=np.zeros(N); Kf=np.zeros(N+1)
    for i in range(w): Kc[N-1-i]=((w-i)/w)**2/tau; Kf[N-1-i]=((w-i)/w)**2/tau
    def bc(f,u):
        u=u.copy(); fi,ui=f[-1],u[-2]
        if scheme in ('davies_aug','davies_wrf','wall_only'): u[-1]=0
        elif scheme=='open': u[-1]=ui
        elif scheme=='nscbc_char': jo,ji=ui+fi/ca,.75*(ui-fi/ca); u[-1]=.5*(jo+ji)
        elif scheme=='nscbc_paper':
            a4=((3*fi-4*f[-2]+f[-3])+ca*(3*ui-4*u[-3]+u[-4]))/(2*dx); L=288e3; a1=.25*ca/L*fi/(U0-ca); u[-1]=ui+dx*.5*(a4-a1)/ca
        elif scheme=='acoustic': u[-1]=.5*(ui+fi/ca)
        elif scheme=='modal': u[-1]=.5*(ui+fi/cn)
        elif scheme=='modal2': u[-1]=(1.5*fi-.5*f[-2])/cn
        elif scheme=='modal20%': u[-1]=(1.5*fi-.5*f[-2])/(1.2*cn)
        elif scheme=='one_speed': u[-1]=(1.5*fi-.5*f[-2])/35.
        elif scheme=='acoustic2': u[-1]=(1.5*fi-.5*f[-2])/ca
        return u
    def rhs(f,u):
        u=bc(f,u); df=np.zeros_like(f); du=np.zeros_like(u); df=-cn**2*np.diff(u)/dx-U0*np.diff(np.concatenate([[f[0]],f]))/dx
        du[1:-1]=-np.diff(f)/dx; du[1:]-=U0*np.diff(u)/dx; return df,du
    m0=np.sum((f+cn*.5*(u[1:]+u[:-1]))**2); t=0
    while t<T:
        a,b=rhs(f,u); f1,u1=f+dt*a,u+dt*b; a,b=rhs(f1,u1); f2,u2=.75*f+.25*(f1+dt*a),.75*u+.25*(u1+dt*b); a,b=rhs(f2,u2); f,u=f/3+2/3*(f2+dt*a),u/3+2/3*(u2+dt*b)
        f=f/(1+dt*Kc); u=bc(f,u/(1+dt*Kf)); t+=dt
        if not np.isfinite(f).all() or np.abs(f).max()>50*cn: return np.nan
    return np.sqrt(np.sum((f-cn*.5*(u[1:]+u[:-1]))**2)/m0)
Sc=['davies_aug','davies_wrf','wall_only','nscbc_char','nscbc_paper','acoustic2','one_speed','modal2','modal20%']
print('amplitude that comes back (1 = all of it), no mean wind'); print('%-22s'%'mode, speed, wave'+''.join('%12s'%s for s in Sc))
for m in range(5):
    for lam in (30e3,100e3): print('%-22s'%('%d  %5.0f m/s %4.0f km'%(m,c[m],lam/1e3))+''.join('%12.2f'%reflect(c[m],s,lam=lam) for s in Sc))
print('theory for a pure sound-wave condition, (c-cn)/(c+cn):',np.round((340-c[:5])/(340+c[:5]),2))
print('with a 15 m/s wind blowing out through the wall'); print('%-22s'%''+''.join('%12s'%x for x in Sc))
for m in range(5):
    print('%-22s'%('%d  %5.0f m/s  100 km'%(m,c[m]))+''.join('%12.2f'%reflect(c[m],x,U0=15.,lam=100e3) for x in Sc))
for U in (5.,15.,25.): print('wind %2.0f m/s: modes 0-%d can send signals upwind; the other %d only blow through'%(U,(c>U).sum()-1,(c<=U).sum()))
print('Davies zone: how many times over a feature carried by a 15 m/s wind is damped (e-folds): August %.0f, WRF-like %.1f'%(sum(((10-i)/10)**2 for i in range(10))/7.5*3000/15,sum(((5-i)/5)**2 for i in range(5))/180*3000/15))
for N in (48,96,192): print('%d cells: share of area in a 10-cell zone %.0f%%, 5-cell %.0f%%; time for weather to cross at 15 m/s %.1f h'%(N,100*(1-((N-20)/N)**2),100*(1-((N-10)/N)**2),N*3000/15/3600))
