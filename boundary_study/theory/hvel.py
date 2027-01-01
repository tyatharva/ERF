"""hvel.py: the primary test when the 3-hourly fields are moved with the velocities of the hourly data (run_m_<case>_davies_v3; EXPERIMENTS.md, "6. 3-hourly fields moved with the velocities of the hourly data"): interval of the gentle zone and the interval less the range of the four schemes, against CONUS404; by layer; the estimate from the errors of the files checked."""
import sys,numpy as np; from multiprocessing import Pool; from scipy import stats as st; sys.path[:0]=['c404','score','theory']
L=((0,500),(500,3000),(3000,10000),(0,10000)); C=['d','j','g']+['e%d'%k for k in range(1,8)]
def one(a):
    import score as S
    c,h=a; x=S.run(('run_m_%s_davies_v3'%c,h)); f,z=S.frame(c,'hours',h); d=(x[0][0]-f[0])[S.mid]**2+(x[0][1]-f[1])[S.mid]**2; dz=np.gradient(z); return a,S.err(x[0],f,z)[:3],[np.sqrt((d*(dz*(z>=lo)*(z<hi))/(dz*(z>=lo)*(z<hi)).sum()).sum(-1).mean()) for lo,hi in L]
def T(n,x): x=np.array(x); k=len(x); h=st.t.ppf(.975,k-1)*x.std(ddof=1)/k**.5; print('%-58s %+.4f (%+.4f to %+.4f) p %.4f positive %d of %d'%(n,x.mean(),x.mean()-h,x.mean()+h,st.ttest_1samp(x,0)[1],(x>0).sum(),k),x.round(2))
if __name__=='__main__':
    q=np.load('c404/final.npz'); W=dict(zip(q['keys'],q['byhour'])); m=lambda c,s:W['%s %s'%(c,s)][:,0].mean(); SC=('davies_h1','strong_h1','wall_h1','slow_h1')
    with Pool(8) as P: X={a:(e,l) for a,e,l in P.map(one,[(c,h) for c in C for h in range(1,13)],chunksize=2)}
    Q={c:np.mean([X[c,h][0] for h in range(1,13)],0) for c in C}; V={c:Q[c][0] for c in C}; R={c:np.ptp([m(c,s) for s in SC]) for c in C}; I={c:V[c]-m(c,SC[0]) for c in C}; N=C[3:]; sq=lambda a,b:np.sqrt(a*a-b*b)
    for c in C: print(c,'hourly %.3f, 3-hourly found %.3f, hourly velocity %.3f, range %.3f'%(m(c,SC[0]),m(c,'davies_h3'),V[c],R[c]))
    T('interval, hourly velocities',[I[c] for c in C]); T('  share',[I[c]/m(c,SC[0]) for c in C]); T('  less range',[I[c]-R[c] for c in C]); T('    seven new',[I[c]-R[c] for c in N]); T('  less range without the strong zone, seven new',[V[c]-max(m(c,'wall_h1'),m(c,'slow_h1')) for c in N]); T('  less range without the strong zone, all ten',[V[c]-max(m(c,'wall_h1'),m(c,'slow_h1')) for c in C]); T('less the velocities found',[V[c]-m(c,'davies_h3') for c in C]); T('in squares, less range',[sq(V[c],m(c,SC[0]))-sq(max(m(c,s) for s in SC),min(m(c,s) for s in SC)) for c in C])
    print('ratio of means %.2f'%(np.mean([I[c] for c in C])/np.mean([R[c] for c in C]))); E=np.load('c404/layers10.npz')['CONUS404']; Y=np.array([[X[c,h][1] for h in range(1,13)] for c in C]).mean(1)
    for k,(lo,hi) in enumerate(L): T('  %d to %d m, less range'%(lo,hi),Y[:,k]-E[:,0,k]-np.ptp(E[:,:4,k],axis=1))
    M=lambda c,s,k:W['%s %s'%(c,s)][:,k].mean()
    for k,n in ((1,'theta'),(2,'vapor')): T('  %s, interval less range, share of the gentle zone'%n,[(Q[c][k]-M(c,SC[0],k)-np.ptp([M(c,s,k) for s in SC]))/M(c,SC[0],k) for c in C])
    print('blended at both intervals, 3 h less 1 h:',{c:round(m(c,'davies_f3')-m(c,'davies_f1'),4) for c in 'djg'},'moved:',{c:round(m(c,'davies_h3')-m(c,'davies_h1'),4) for c in 'djg'})
    print('growth of the squared error, 1 to 3 h over 1 to 2 h: velocities found',{c:round((m(c,'davies_h3')**2-m(c,'davies_h1')**2)/(m(c,'davies_h2')**2-m(c,'davies_h1')**2),2) for c in 'djg'},'hourly velocities at 3 h',{c:round((V[c]**2-m(c,'davies_h1')**2)/(m(c,'davies_h2')**2-m(c,'davies_h1')**2),2) for c in 'djg'})
