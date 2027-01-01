"""charlib.py: the matrix A of Appendix A for the mean column of a boundary (as theory/slowwaves.py and ERF_ModalNSCBC.cpp), the projection P = (1 + sign(A - c)) / 2 through the eigenvectors, and the fields of a driving file."""
import os
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'): os.environ[v]='1'
import sys,numpy as np; sys.path[:0]=['c404','theory']; from cases import CASES; E=461.505/287; C10=['d','j','g']+['e%d'%k for k in range(1,8)]; SIDE=('west','east','south','north')
def read(c,t,sub='h1'):   # minutes
    d=CASES[c][0]; a=np.fromfile('c404/%s/%s/ERF_IC_%s_%02d_%02d.bin'%(d,sub,d,t//60,t%60),'<f4'); nx,ny,nz,nd=map(int,a[:4].view('<i4')); o=4+2*nx*ny+nx+ny+nz; z=a[o-nz:o].astype('f8')[1:65]; f=a[o:].reshape(nd,nz,ny,nx); return [f[k,1:65,30:94,32:96].transpose(2,1,0).astype('f8') for k in (0,1,2,4,5)],z
def column(F,w):          # p, virtual theta, specific volume, outward wind (smoothed twice) of the mean column
    r,u,v,th,q=F; f,sg=((u,-1),(u,1),(v,-1),(v,1))[w]; m=(lambda x:x[0],lambda x:x[-1],lambda x:x[:,0],lambda x:x[:,-1])[w]; R,T,Q,U=m(r),m(th),m(q),sg*m(f); p=(1e5*(R*287*T*(1+E*Q)/1e5)**(1004.5/717.5)).mean(0); un=U.mean(0)
    for _ in range(2): un[1:-1]=.25*un[:-2]+.5*un[1:-1]+.25*un[2:]
    return p,(T*(1+E*Q)/(1+Q)).mean(0),1/(R*(1+Q)).mean(0),un
def matrix(p,th,al,u):    # scaled so that waves have comparable size: A_scaled = S A / S, S = sc
    n=len(p); m=2*n; w=np.array([.5*(p[max(k-1,0)]-p[min(k+1,n-1)]) for k in range(n)]); dp=np.diff(p); s=np.maximum(-(al[:-1]+al[1:])/(th[:-1]+th[1:])*np.diff(th)/dp,1e-9); uh=.5*(u[1:]+u[:-1]); up=np.diff(u)/dp; sc=np.r_[np.sqrt(-dp/s),np.sqrt(al[0]),np.sqrt(w)]; A=np.zeros((m,m))
    for c in range(m):
        x=np.zeros(m); x[c]=1/sc[c]; om=np.r_[-np.cumsum((x[n:]*w)[::-1])[::-1],0]; f=np.r_[al[0]*x[n-1],al[0]*x[n-1]+np.cumsum(x[:n-1]*dp)]; y=np.zeros(m); y[:n-1]=uh*x[:n-1]+s*om[1:n]; y[n-1]=u[0]*x[n-1]-om[0]; y[n:]=u*x[n:]+f; y[n+1:]+=.5*om[1:n]*up; y[n:m-1]+=.5*om[1:n]*up; A[:,c]=y*sc
    return A,sc,np.r_[uh,u[0]],w
def project(A,cs):
    e,V=np.linalg.eig(A); return ((V*(e.real>cs))@np.linalg.inv(V)).real,e.real,V.real
