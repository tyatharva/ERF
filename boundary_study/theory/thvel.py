"""thvel.py: the same-model test when the 3-hourly fields are moved with the velocities of the hourly data (run_tr_<case>_davies_v3; EXPERIMENTS.md, "7. The same with ERF as the source and the reference"), and its bound: the largest possible hidden error of hourly filling, half of the growth of the squared error from 1 to 3 h against CONUS404 with the same way of filling, is added to the hourly runs."""
import sys,numpy as np; from multiprocessing import Pool; from scipy import stats as st; sys.path[:0]=['theory','c404','score']; from hvel import T,C; from truth import err
def old(c):
    import score as S
    x=[S.run(('run_m_%s_davies_v3'%c,h)) for h in range(1,13)]; return c,np.mean([S.err(x[h-1][0],*S.frame(c,'hours',h))[0] for h in range(1,13)])
if __name__=='__main__':
    q=np.load('c404/truth.npz'); X=dict(zip(q['keys'],q['byhour'])); f=np.load('c404/final.npz'); W=dict(zip(f['keys'],f['byhour'])); SC=('davies_h1','strong_h1','wall_h1','slow_h1'); m=lambda D,c,s:D['%s %s'%(c,s)][:,0].mean(); N=C[3:]
    with Pool(8) as P: E=dict(P.map(err,[(c,'davies_v3',h) for c in C for h in range(1,13)],chunksize=2)); O=dict(P.map(old,C,chunksize=1))
    V={c:np.mean([E[c,'davies_v3',h][0] for h in range(1,13)]) for c in C}; R={c:np.ptp([m(X,c,s) for s in SC]) for c in C}; A={c:m(X,c,SC[0]) for c in C}
    np.savez('c404/v3.npz',cases=C,CONUS404=[O[c] for c in C],ERF=[V[c] for c in C])
    for c in C: print(c,'hourly %.3f, 3-hourly found %.3f, hourly velocity %.3f, range %.3f | CONUS404, hourly velocity %.3f'%(A[c],m(X,c,'davies_h3'),V[c],R[c],O[c]))
    T('interval, hourly velocities',[V[c]-A[c] for c in C]); T('  share',[V[c]/A[c]-1 for c in C]); T('  less range',[V[c]-A[c]-R[c] for c in C]); T('    seven new',[V[c]-A[c]-R[c] for c in N]); T('less the velocities found',[V[c]-m(X,c,'davies_h3') for c in C]); sq=lambda a,b:np.sqrt(a*a-b*b); T('in squares, less range',[sq(V[c],A[c])-sq(max(m(X,c,s) for s in SC),min(m(X,c,s) for s in SC)) for c in C]); print('ratio of means %.2f'%(np.mean([V[c]-A[c] for c in C])/np.mean([R[c] for c in C])))
    for n,g in (('growth with the hourly velocities (v3)',lambda c:O[c]**2),('growth with the velocities found (h3)',lambda c:m(W,c,'davies_h3')**2)):
        B={c:np.sqrt(A[c]**2+(g(c)-m(W,c,SC[0])**2)/2) for c in C}; print('bound from the',n); T('  interval',[V[c]-B[c] for c in C]); T('  less range',[V[c]-B[c]-R[c] for c in C])
    print('hidden share of the growth (half in the bound), hourly velocities: interval less range')
    for w in np.arange(.5,1.01,.05): B={c:np.sqrt(A[c]**2+w*(O[c]**2-m(W,c,SC[0])**2)) for c in C}; x=np.array([V[c]-B[c]-R[c] for c in C]); print('  %.2f mean %+.3f p %.4f positive %d of 10'%(w,x.mean(),st.ttest_1samp(x,0)[1],(x>0).sum()))
    from layers10 import one,L; E=np.load('c404/layers10.npz')['ERF']
    with Pool(8) as P: Y=dict(P.map(one,[('ERF',c,'davies_v3',h) for c in C for h in range(1,13)],chunksize=2))
    Y=np.array([[Y['ERF',c,'davies_v3',h] for h in range(1,13)] for c in C]).mean(1)
    for k,(lo,hi) in enumerate(L): T('%d to %d m, less range'%(lo,hi),Y[:,k]-E[:,0,k]-np.ptp(E[:,:4,k],axis=1))
