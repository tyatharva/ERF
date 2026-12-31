"""fill3.py: January known-answer test with driving data every THREE hours (McDonald 2003's case).  From the truth's own files at 01, 04, 07, 10 UTC: storm2/h3_faded, h3_moved (one velocity per 3 h), h3_coarse (faded, and averaged over
11 x 11 cells = 33 km first, as from a global model), a file every 5 min.  The start file stays the truth's.  The truth's files at the hours between (02 03 05 06 08 09) were not used and give the error at the small box's walls."""
import sys,os,shutil,numpy as np; from multiprocessing import Pool; from scipy.ndimage import uniform_filter
sys.argv=['x','storm2/hours','x','x','1','0','5']; exec(open('tools/move_frames.py').read().split("if __name__=='__main__':")[0]); N=lambda d,m:'storm2/%s/ERF_IC_2021_01_28_%02d_%02d.bin'%(d,m//60,m%60); T=10800.
def smooth(A): f=np.stack([[uniform_filter(k.astype('f8'),11,mode='nearest') for k in q] for q in A[5]]).astype('f4'); return A[:5]+(f,)
def gap(h):
    A,B=frame(N('hours',60*h)),frame(N('hours',60*h+180)); u,v,r=velocity(A,B,T); a,b=smooth(A),smooth(B); o=[]; x,y,z=A[2:5]; ix=[np.abs(x-c).argmin() for c in (-345e3,-201e3)]; iy=[np.abs(y-c).argmin() for c in (-45e3,99e3)]; K=z<1e4
    for m in range(0,180,5):
        s=m/180
        for d,P,Q,U,V in (('h3_faded',A,B,0,0),('h3_moved',A,B,u,v),('h3_coarse',a,b,0,0)):
            f=between(P,Q,s,T,U,V) if m else P[5]; raw=A[0].copy(); raw[A[1]:]=f.ravel(); raw.tofile(N(d,60*h+m))
            if m in (60,120): t=frame(N('hours',60*h+m))[5]; e=(f-t)[:,K]; o.append((d,[[(e[q][:,iy[0]:iy[1],i]**2).mean() for i in ix]+[(e[q][:,j,ix[0]:ix[1]]**2).mean() for j in iy] for q in (1,2,4,5)]))
    return h,u,v,r,o
if __name__=='__main__':
    for d in ('h3_faded','h3_moved','h3_coarse'): os.makedirs('storm2/'+d,exist_ok=False)
    with Pool(3) as P: R=P.map(gap,(1,4,7))
    for d in ('h3_faded','h3_moved','h3_coarse'):
        f=smooth(frame(N('hours',600)))[5] if d=='h3_coarse' else frame(N('hours',600))[5]; A=frame(N('hours',600)); raw=A[0].copy(); raw[A[1]:]=f.ravel()
        for m in (600,605): raw.tofile(N(d,m))
        E=np.sqrt(np.mean([e for r in R for n,e in r[4] if n==d],0)); print('%-10s %d files | error at the walls, hidden hours, W E S N: u %s | v %s m/s | theta %s K | qv %s g/kg'%(d,len(os.listdir('storm2/'+d)),*[' '.join('%.2f'%(s*v) for v in E[q]) for q,s in ((0,1),(1,1),(2,1),(3,1e3))]))
    print('moves at',[(r[1],r[2],round(float(r[3]),2)) for r in R]); a,b=[np.fromfile(N(d,60),'<f4') for d in ('h3_faded','hours')]; print('on the hour the same:',np.array_equal(a,b),'| header',a[:4].view('<i4'))
