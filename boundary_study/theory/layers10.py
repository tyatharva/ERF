"""layers10.py: the wind error by layer (below 0.5 km, 0.5 to 3 km, 3 to 10 km), scored cells, mean of hours 1 to 12: interval against the range of the four schemes, ten cases against CONUS404 and the cases of the same-model test.  c404/layers10.npz"""
import sys,os,numpy as np; from multiprocessing import Pool; from scipy import stats as st; sys.path[:0]=['c404','score']
L=((0,500),(500,3000),(3000,10000),(0,10000)); ALL=('davies_h1','strong_h1','wall_h1','slow_h1','davies_h3','strong_h3')
def one(a):
    import score as S
    ref,c,s,h=a; R=('run_m_%s_%s' if ref=='CONUS404' else 'run_tr_%s_%s')%(c,s); R='run_c4_%s_%s'%(c,s) if ref=='CONUS404' and not os.path.isdir(R) else R; x=S.run((R,h)) if os.path.isdir(R) else None
    if x is None: return a,None
    f,z=S.frame(c,'hours',h); t=f if ref=='CONUS404' else S.run(('run_tr_%s_truth'%c,h))[0]; d=((x[0][0]-t[0])[S.mid]**2+(x[0][1]-t[1])[S.mid]**2); dz=np.gradient(z); o=[]
    for lo,hi in L: K=dz*(z>=lo)*(z<hi); o.append(np.sqrt((d*K/K.sum()).sum(-1).mean()))
    return a,o
def T(x): x=np.array(x); k=len(x); h=st.t.ppf(.975,k-1)*x.std(ddof=1)/k**.5; return '%+.2f (%+.2f to %+.2f) p %.4f, more in %d of %d'%(x.mean(),x.mean()-h,x.mean()+h,2*st.t.sf(abs(x.mean())*k**.5/x.std(ddof=1),k-1),(x>0).sum(),k)
if __name__=='__main__':
    C=['d','j','g']+['e%d'%k for k in range(1,8)]
    with Pool(8) as P: X=dict(P.map(one,[(r,c,s,h) for r in ('CONUS404','ERF') for c in C for s in ALL for h in range(1,13)],chunksize=4))
    out={}
    for r in ('CONUS404','ERF'):
        cs=[c for c in C if all(X[r,c,s,h] is not None for s in ALL for h in range(1,13))]; E=np.array([[[X[r,c,s,h] for h in range(1,13)] for s in ALL] for c in cs]).mean(2); out[r]=E; out[r+'_cases']=np.array(cs); print('\n%s drives and scores: %s'%(r,cs))
        for k,(lo,hi) in enumerate(L):
            I=E[:,4,k]-E[:,0,k]; G=np.ptp(E[:,:4,k],axis=1); I5=E[:,5,k]-E[:,1,k]; print('  %5d to %5d m: interval %.2f, range %.2f, difference %s | strong zone\'s interval less range %s'%(lo,hi,I.mean(),G.mean(),T(I-G) if len(cs)>2 else I-G,T(I5-G) if len(cs)>2 else I5-G)); print('       shares %.2f %.2f; by case'%((I/E[:,0,k]).mean(),(G/E[:,0,k]).mean()),dict(zip(cs,(I-G).round(2).tolist())))
    np.savez('c404/layers10.npz',**out)
