"""reflect.py: how much of an outgoing wave stays in the domain?  The linear equations of Appendix A on a staggered grid of 64 cells across the boundary (slope and surface pressure at the cells, wind at the faces; winds of the mean column advect upwind), one packet of one wave (Gaussian, sigma 4 cells, 28 cells before the boundary), run until it would have left.  Amplitude left over amplitude sent, with the specified scheme and its outlet, the characteristic scheme, the gentle and the strong zone.  All 40 boundaries at 6 h."""
from charlib import *; from multiprocessing import Pool
N,n,SG,CE=64,64,4.,320.
def run(A,sc,U,w,vec,cs,scheme,dx,P):
    Us,Uv=U; G=A[:n,n:]; H=A[n:,:n]; Sh=A[n:,n:]-np.diag(Uv); x=np.arange(N)+.5; f=np.arange(1,N); g=lambda x:np.exp(-((x-36)/SG)**2/2); X=g(x)[:,None]*vec[:n]; V=g(f)[:,None]*vec[n:]; e0=(X**2).sum()+(V**2).sum(); zone={'gentle':(5,90.),'strong':(10,7.5)}.get(scheme); dt=2. if scheme=='strong' else 4.; W=w.sum()
    if zone: K=lambda r:np.clip(1-r/zone[0],0,1)**2/zone[1]; kx,kv=K(N-x-.5)[:,None],K(N-f)[:,None]
    def rhs(X,V):
        if scheme=='characteristic': y=P@np.r_[X[-1],V[-1]]; gx,vb=y[:n],y[n:]
        else: gx,vb=np.zeros(n),CE*X[-1,n-1]/sc[n-1]/W*sc[n:]     # outlet: same outward wind at all heights, c times the excess of mass
        XX=np.vstack([0*X[:1],X,gx]); VV=np.vstack([0*V[:1],V,vb]); dV=np.diff(VV,axis=0)/dx
        dX=-(np.maximum(Us,0)*(XX[1:-1]-XX[:-2])/dx+np.minimum(Us,0)*(XX[2:]-XX[1:-1])/dx+dV@G.T); dU=-(np.maximum(Uv,0)*dV[:-1]+np.minimum(Uv,0)*dV[1:]+np.diff(X,axis=0)/dx@H.T+.5*(dV[1:]+dV[:-1])@Sh.T)
        return (dX-kx*X,dU-kv*V) if zone else (dX,dU)
    for _ in range(int((N-36+3.5*SG)*dx/cs/dt)):
        a,b=rhs(X,V); a,b=rhs(X+dt/3*a,V+dt/3*b); a,b=rhs(X+dt/2*a,V+dt/2*b); X=X+dt*a; V=V+dt*b
    return np.sqrt(((X**2).sum()+(V**2).sum())/e0)
def one(a):
    c,w,k=a; F,z=read(c,360); A,sc,Us,wt=matrix(*(col:=column(F,w))); P,e,V=project(A,.5); i=np.argsort(-e)[k]; U=(np.r_[Us],col[3]); return a,e[i],[run(A,sc,U,wt,V[:,i],e[i],s,CASES[c][3],P) for s in S]
S=('specified','characteristic','gentle','strong')
if __name__=='__main__':
    with Pool(10) as P: X=P.map(one,[(c,w,k) for c in C10 for w in range(4) for k in (0,1,2,4)],chunksize=2)
    np.savez('t/reflect.npz',k=np.array([x[0][2] for x in X]),speed=np.array([x[1] for x in X]),left=np.array([x[2] for x in X]),case=np.array([x[0][0] for x in X]),side=np.array([x[0][1] for x in X]))
    print('%-22s %-14s'%('wave','speed m/s')+''.join('%-24s'%s for s in S)+'   mean (least to most) of 40 boundaries')
    for k,nme in ((0,'external'),(1,'first internal'),(2,'second internal'),(4,'fourth internal')):
        v=np.array([x[2] for x in X if x[0][2]==k]); s=np.array([x[1] for x in X if x[0][2]==k]); print('%-22s %4.0f to %-7.0f'%(nme,s.min(),s.max())+''.join('%-24s'%('%.2f (%.2f to %.2f)'%(v[:,i].mean(),v[:,i].min(),v[:,i].max())) for i in range(4)))
