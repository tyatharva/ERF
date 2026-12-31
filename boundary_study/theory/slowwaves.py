"""slowwaves.py: characteristic wall: the speeds of the 128 waves at each wall, from the mean column of the driving data (A as in ERF_ModalNSCBC.cpp), hours 0 to 12, all cases.
Per wall: mean over the hours of the number of waves slower than 0.5 m/s, whose direction a small change of the wind turns; and the share of the wall's cells below 2 km where the wind has the other sign than the wall's mean column at that height."""
import os; os.environ["OPENBLAS_NUM_THREADS"]=os.environ["OMP_NUM_THREADS"]=os.environ["MKL_NUM_THREADS"]="1"
import sys,numpy as np; from multiprocessing import Pool; sys.path.insert(0,'c404'); from cases import CASES
def read(c,h):
    d=CASES[c][0]; a=np.fromfile('c404/%s/hours/ERF_IC_%s_%02d_00.bin'%(d,d,h),'<f4'); nx,ny,nz,nd=map(int,a[:4].view('<i4')); o=4+2*nx*ny+nx+ny+nz; z=a[o-nz:o].astype('f8')[1:65]; f=a[o:].reshape(nd,nz,ny,nx); return [f[k,1:65,30:94,32:96].transpose(2,1,0).astype('f8') for k in (0,1,2,4,5)],z
def speeds(p,th,al,u):
    n=len(p); m=2*n; w=np.array([.5*(p[max(k-1,0)]-p[min(k+1,n-1)]) for k in range(n)]); dp=np.diff(p); s=np.maximum(-(al[:-1]+al[1:])/(th[:-1]+th[1:])*np.diff(th)/dp,1e-9); uh=.5*(u[1:]+u[:-1]); up=np.diff(u)/dp; sc=np.r_[np.sqrt(-dp/s),np.sqrt(al[0]),np.sqrt(w)]; A=np.zeros((m,m))
    for c in range(m):
        x=np.zeros(m); x[c]=1/sc[c]; om=np.r_[-np.cumsum((x[n:]*w)[::-1])[::-1],0]; f=np.r_[al[0]*x[n-1],al[0]*x[n-1]+np.cumsum(x[:n-1]*dp)]; y=np.zeros(m); y[:n-1]=uh*x[:n-1]+s*om[1:n]; y[n-1]=u[0]*x[n-1]-om[0]; y[n:]=u*x[n:]+f; y[n+1:]+=.5*om[1:n]*up; y[n:m-1]+=.5*om[1:n]*up; A[:,c]=y*sc
    return np.linalg.eigvals(A)
def one(a):
    c,h=a; (r,u,v,th,q),z=read(c,h); o=[]; low=z<2000
    for f,sg,m in ((u,-1,lambda x:x[0]),(u,1,lambda x:x[-1]),(v,-1,lambda x:x[:,0]),(v,1,lambda x:x[:,-1])):
        R,T,Q,U=m(r),m(th),m(q),sg*m(f); p=1e5*(R*287*T*(1+q.dtype.type(461.505/287)*Q)/1e5)**(1004.5/717.5); un=U.mean(0)
        for _ in range(2): un[1:-1]=.25*un[:-2]+.5*un[1:-1]+.25*un[2:]
        tv=(T*(1+461.505/287*Q)/(1+Q)).mean(0); e=speeds(p.mean(0),tv,1/(R*(1+Q)).mean(0),un); o.append(((np.abs(e.real)<.5).sum(),(e.real>0).sum(),(np.sign(U[:,low])!=np.sign(un[low])).mean(),un[low].mean()))
    return c,h,o
if __name__=='__main__':
    C=[c for c in CASES if c in 'djg' or os.path.exists('t/%s_ready'%c)]; J=[(c,h) for c in C for h in range(13)]
    with Pool(10) as P: X=P.map(one,J)
    print('%-5s'%'case'+''.join('%-34s'%w for w in ('west','east','south','north'))+'slow waves (hours 0-3) | leaving, least-most | % of low cells against the mean | mean wind out')
    for c in C:
        a=np.array([o for k,h,o in X if k==c]); print('%-5s'%c+''.join('%-34s'%('%4.1f (%4.1f) %3.0f-%3.0f %4.0f%% %6.1f'%(a[:,w,0].mean(),a[:4,w,0].mean(),a[:,w,1].min(),a[:,w,1].max(),100*a[:,w,2].mean(),a[:,w,3].mean())) for w in range(4)))
