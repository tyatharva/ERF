"""complexwaves.py: are any wave speeds at the walls complex (McDonald 2009: strong shear), and more so at the wall that failed?  Same matrix, walls and hours as slowwaves.py.
Per wall: hours 0-3 mean and largest over 13 hours of the number of complex speeds (|imaginary part| > 0.05 m/s), and the largest imaginary part, m/s."""
import os; os.environ["OPENBLAS_NUM_THREADS"]=os.environ["OMP_NUM_THREADS"]=os.environ["MKL_NUM_THREADS"]="1"
import sys,numpy as np; from multiprocessing import Pool; sys.path[:0]=['c404','theory']; from cases import CASES; from slowwaves import read,speeds
def one(a):
    c,h=a; (r,u,v,th,q),z=read(c,h); o=[]
    for f,sg,m in ((u,-1,lambda x:x[0]),(u,1,lambda x:x[-1]),(v,-1,lambda x:x[:,0]),(v,1,lambda x:x[:,-1])):
        R,T,Q,U=m(r),m(th),m(q),sg*m(f); p=1e5*(R*287*T*(1+461.505/287*Q)/1e5)**(1004.5/717.5); un=U.mean(0)
        for _ in range(2): un[1:-1]=.25*un[:-2]+.5*un[1:-1]+.25*un[2:]
        e=speeds(p.mean(0),(T*(1+461.505/287*Q)/(1+Q)).mean(0),1/(R*(1+Q)).mean(0),un); i=np.abs(e.imag); o.append(((np.abs(e.real)<.5).sum(),(i>.05).sum(),i.max(),(i[np.abs(e.real)<.5].max() if (np.abs(e.real)<.5).any() else 0)))
    return c,h,o
if __name__=='__main__':
    C=[c for c in CASES if c in 'djg' or os.path.exists('t/%s_ready'%c)]; J=[(c,h) for c in C for h in range(13)]
    with Pool(12) as P: X=P.map(one,J)
    R=[]
    for c in C:
        a=np.array([o for k,h,o in X if k==c],float)
        for w,n in enumerate(('west','east','south','north')): R.append((a[:4,w,1].mean(),c,n,a[:4,w,0].mean(),a[:,w,1].max(),a[:4,w,2].max(),a[:,w,2].max(),a[:4,w,3].max()))
    print('case wall   slow(0-3h)  complex(0-3h)  complex(most)  largest imag 0-3h  0-12h  imag of slow ones 0-3h')
    for r in sorted(R,reverse=True): print('%-4s %-6s %6.1f %12.1f %12.0f %16.2f %10.2f %12.2f%s'%(r[1],r[2],r[3],r[0],r[4],r[5],r[6],r[7],'   <- failed' if r[1:3]==('e6','west') else ''))
