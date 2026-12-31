"""slice_u.py: slice_shear.py, changing the normal wind at the wall only, theta and pressure ghost values as before; and the split by the matrix sign function. would McDonald's (2009) cure help our gravity-wave NSCBC?  slice.py's linear x-z slice with the case's own column.  Our nscbc_modal takes the modes of a column AT REST and lets those faster than 20 m/s out.
Here the walls take the full system d/dt s + A d/dx s = 0, s = (psi, ps, u): the part of the interior state that travels OUT (eigenvalues of A of the right sign) is kept, the part coming in is the driving data's (zero).
  proj_mean: A with one mean wind (his 'no shear').  proj_shear: A with the wind of every level and its shear.  modal20, davies_* , nscbc_sound, wall_only: as before; davies_90: 5 cells, 90 s."""
import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,numpy as np; N_=int(sys.argv[1]) if len(sys.argv)>1 else 96; T=float(sys.argv[2])*3600 if len(sys.argv)>2 else 3*3600.
src=open('theory/slice.py').read(); exec(src.split("S=['davies_aug'")[0].split('"""',2)[2])
def matrix(U_):                                                    # A of the slice, column by column, from the same operators as rhs
    m=2*n; A=np.zeros((m,m)); Uh_=.5*(U_[1:]+U_[:-1]); Up_=np.diff(U_)/dph
    for j in range(m):
        e=np.zeros(m); e[j]=1; psi,ps,u=e[:n-1],e[n-1:n],e[n:]; om=-np.cumsum((u*W)[::-1])[::-1]; oh=om[1:]; f=al[0]*ps+np.r_[0,np.cumsum(psi*dph)]; s=np.zeros(n); s[1:]+=.5*oh*Up_; s[:-1]+=.5*oh*Up_
        A[:n-1,j]=Uh_*psi+Sg*oh; A[n-1,j]=(U_[0]*ps-om[0])[0]; A[n:,j]=U_*u+f+s
    return A
def projectors(U_):
    A=matrix(U_); sc=np.r_[np.sqrt(-dph/Sg),np.sqrt(rho[0])*al[0],np.sqrt(W)]; B=A*sc[:,None]/sc[None]; l,Q=np.linalg.eig(B); Qi=np.linalg.inv(Q); P=((Q*(l.real>0))@Qi).real; back=lambda P:P/sc[:,None]*sc[None]
    return back(P),back(np.eye(2*n)-P),l,np.linalg.norm(P,2)
def signproj(U_):   # the same split without eigenvectors: P = (1+sign(A))/2, sign by Newton's iteration X <- (gX + 1/(gX))/2; what a model could do with nothing but matrix inversion
    A=matrix(U_); sc=np.r_[np.sqrt(-dph/Sg),np.sqrt(rho[0])*al[0],np.sqrt(W)]; X=A*sc[:,None]/sc[None]; X=X/np.linalg.norm(X,2); it=0
    for it in range(60):
        Xi=np.linalg.inv(X); g=np.sqrt(np.linalg.norm(Xi)/np.linalg.norm(X)) if it<12 else 1.; Y=.5*(g*X+Xi/g); e=np.linalg.norm(Y-X)/np.linalg.norm(Y); X=Y
        if e<1e-12: break
    P=.5*(np.eye(2*n)+X); b=lambda P:P/sc[:,None]*sc[None]; return b(P),b(np.eye(2*n)-P),np.array([1.]),float(it+1)
um=(U*W).sum()/W.sum(); PR={'proj_shear':projectors(U),'shear_u_only':projectors(U),'by_sign':signproj(U)}; print('sign function against eigenvectors: largest difference %.1e, %d iterations'%(np.abs(PR['by_sign'][0]-PR['proj_shear'][0]).max(),PR['by_sign'][3]))
body=src[src.index('def run(a):'):src.index('def start(N')]
body=body.replace("{'davies_aug':(10,7.5),'davies_wrf':(5,180.)}","{'davies_aug':(10,7.5),'davies_wrf':(5,180.),'davies_90':(5,90.)}").replace("if sch in ('davies_aug','davies_wrf','wall_only')","if sch in ('davies_aug','davies_wrf','davies_90','wall_only')")
body=body.replace("    def rhs(psi,ps,u):\n        f=phi(psi,ps); u=wall(f,u);","    def rhs(psi,ps,u):\n        f=phi(psi,ps); g0=None\n        if sch in PR:\n            u,g0=pwall(psi,ps,u)\n            if sch=='shear_u_only': g0=None\n        else: u=wall(f,u)\n       ")
body=body.replace("def adv(a,vel):\n","def adv(a,vel,G=None):\n            if G is not None: return vel[:,None]*ddx(a,vel,np.repeat(G[0],2,1),np.repeat(G[1],2,1))\n")
body=body.replace("dpsi=-adv(psi,Uh)-Sg[:,None]*oh; dps=-adv(ps,U[:1])+om[:1]; du=-adv(u,U)","dpsi=-adv(psi,Uh,g0 and g0[0])-Sg[:,None]*oh; dps=-adv(ps,U[:1],g0 and g0[1])+om[:1]; du=-adv(u,U,g0 and g0[2])")
body=body.replace("u=wall(phi(psi,ps),u/(1+dt*rf))","u=u/(1+dt*rf); u=pwall(psi,ps,u)[0] if sch in PR else wall(phi(psi,ps),u)")
body=body.replace("    def rhs(psi,ps,u):","""    def pwall(psi,ps,u):
        Pp,Pm=PR[sch][:2]; u=u.copy(); L=Pm@np.r_[psi[:,0],ps[:,0],u[:,1]]; R=Pp@np.r_[psi[:,-1],ps[:,-1],u[:,-2]]; u[:,0]=L[n:]; u[:,-1]=R[n:]; c=lambda v:v[:,None]
        return u,((c(L[:n-1]),c(R[:n-1])),(c(L[n-1:n]),c(R[n-1:n])),(c(L[n:]),c(R[n:])))
    def rhs(psi,ps,u):""",1)
exec(body); S=['davies_90','modal20']+list(PR)
if __name__=='__main__':
    for k,v in PR.items(): l=v[2]; print('%-11s speeds %s ... %s m/s | going out east %d, west %d | largest growth %.1e per s at 100 km | size of projector %.0f'%(k,np.round(np.sort(l.real)[::-1][:5]),np.round(np.sort(l.real)[:4]),(l.real>0).sum(),(l.real<=0).sum(),np.abs(l.imag).max()*2*np.pi/1e5,v[3]))
    NB=1200; seeds=range(4); J=[(s,k,sd) for k in ('waves','weather') for sd in seeds for s in ['ref']+S]; A=[(('wall_only',NB,T,start(NB,sd,k)) if s=='ref' else (s,N_,T,start(N_,sd,k))) for s,k,sd in J]; o=NB//2-N_//2
    with Pool(14) as P: R=dict(zip(J,P.map(run,A,chunksize=1)))
    print('%d cells, %g h. Error inside (10+ cells from the walls), %% of the start, at six equal times | mean | outer 10 cells, mean'%(N_,T/3600))
    for k in ('waves','weather'):
        print(k)
        for s in S:
            e=[]; e2=[]
            for sd in seeds:
                ref,r=R['ref',k,sd],R[s,k,sd]; n0=norm(cut(ref[0],o,o+N_)); d=lambda a,b:[np.nan]*6 if r is None else [norm(tuple(p_-q_ for p_,q_ in zip(cut(x_,a,b),cut(y_,o+a,o+b))))/n0 for x_,y_ in zip(r[1:],ref[1:])]
                e.append(d(10,N_-10)); e2.append(np.sqrt(np.square(d(0,10))+np.square(d(N_-10,N_))))
            m=np.sqrt(np.mean(np.square(e),0)); print('  %-12s'%s,' '.join('%6.1f'%(100*v) for v in m),'| %5.1f | %5.1f'%(100*m.mean(),100*np.sqrt(np.mean(np.square(e2)))))
