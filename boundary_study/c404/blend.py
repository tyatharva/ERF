"""blend.py <day>: f1, f3 = the driving files of build.py's h1, h3 (every hour; hours 0 3 6 9 12), but blended in time at each point in place of moved: the same code with velocity 0.  Surface files are the same ones (sfc, linear in time already)."""
import sys,os,shutil,numpy as np; from multiprocessing import Pool
sys.path.insert(0,'c404'); sys.argv=['x',sys.argv[1],'blend']; import build as b; N=b.N
def gap(a):
    h,n=a; e=b.tools(); A,C=e['frame'](N('hours',h)),e['frame'](N('hours',h+n))
    for m in range(0,60*n,5):
        raw=A[0].copy()
        if m: raw[A[1]:]=e['between'](A,C,m/(60*n),3600.*n,0,0).ravel()
        raw.tofile(N('f%d'%n,h+m//60,m%60))
if __name__=='__main__':
    for d in ('f1','f3'): os.makedirs(b.B+d,exist_ok=False)
    with Pool(8) as P: P.map(gap,[(h,3) for h in (0,3,6,9)]+[(h,1) for h in range(12)],chunksize=1)
    for d in ('f1','f3'): [shutil.copy(N('hours',12),N(d,12,m)) for m in (0,5)]
    r=lambda d,h,m:np.fromfile(N(d,h,m),'<f4'); o=4+2*b.nx*b.ny+b.nx+b.ny+b.nz
    for n in (1,3):
        f,q='f%d'%n,'h%d'%n; same=all(np.array_equal(r(f,h,0),r(q,h,0)) for h in range(0,13,n)); mid=(r('hours',6,0).astype('f8')+r('hours',6+n,0))[o:]/2; t=r(f,6+n//2,30)[o:]
        print(b.day,f,len(os.listdir(b.B+f)),'files | on the hour as',q+':',same,'| halfway against the mean of the two hours, largest relative gap %.1e'%(np.abs(t-mid)/(np.abs(mid)+1e-6)).max(),'| moved file differs:',not np.array_equal(r(f,6+n//2,30),r(q,6+n//2,30)))
