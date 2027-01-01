"""Numbers asked for by the first review round, from c404/final.npz (c404/final.py): interval against the range of the schemes for wind, temperature and vapour; complete cases only; 3-hourly runs at the hours when their files are exact and between; the files' error against the hourly run's; rain amounts; 2-hourly data."""
import numpy as np; from scipy import stats as st
q=np.load('c404/final.npz'); K=list(q['keys']); W=dict(zip(K,q['byhour'])); NM=dict(q['names']); C=list(NM); SC=('davies','strong','wall','wind')
has=lambda c,s:'%s %s'%(c,s) in W; m=lambda c,s,v,H=slice(None):W['%s %s'%(c,s)][H,v].mean() if has(c,s) else np.nan
def T(n,x):
    x=np.array(x); x=x[np.isfinite(x)]; k=len(x); h=st.t.ppf(.975,k-1)*x.std(ddof=1)/k**.5; print('  %-58s %+.3f (%+.3f to %+.3f) p %.4f n %d, positive %d'%(n,x.mean(),x.mean()-h,x.mean()+h,2*st.t.sf(abs(x.mean())*k**.5/x.std(ddof=1),k-1),k,(x>0).sum()))
rng=lambda c,v:np.ptp([m(c,s+'_h1',v) for s in SC if has(c,s+'_h1')])
full=[c for c in C if all(has(c,s+'_h1') for s in SC)]; new=[c for c in C if c[0]=='e']
for v,n in ((0,'wind, m/s, middle'),(1,'temperature, K, middle'),(2,'vapour, g/kg, middle'),(3,'wind, outer ten cells')):
    print(n); D=lambda c:m(c,'davies_h1',v)
    T('interval, share of Davies hourly',[(m(c,'davies_h3',v)-D(c))/D(c) for c in C]); T('range of the four schemes, share',[rng(c,v)/D(c) for c in C]); T('interval less range, share',[(m(c,'davies_h3',v)-D(c)-rng(c,v))/D(c) for c in C])
    for t,cs in (('all ten',C),('nine complete',full),('seven new',new),('six complete new',[c for c in new if c in full])): T('interval less range, units, '+t,[m(c,'davies_h3',v)-D(c)-rng(c,v) for c in cs])
print('three-scheme range (no strong zone), wind: %.3f; four: %.3f; same nine cases'%(np.mean([np.ptp([m(c,s+'_h1',0) for s in ('davies','wall','wind')]) for c in full]),np.mean([rng(c,0) for c in full])))
ex=[2,5,8,11]; bt=[3,4,6,7,9,10]; ea=[0,1]
print('3-hourly, strong less gentle, wind'); [T(n,[m(c,'strong_h3',0,h)-m(c,'davies_h3',0,h) for c in C]) for n,h in (('hours 3 6 9 12 (files exact)',ex),('hours 4 5 7 8 10 11',bt),('hours 1 2',ea))]
print('interval, gentle zone, wind'); [T(n,[m(c,'davies_h3',0,h)-m(c,'davies_h1',0,h) for c in C]) for n,h in (('files exact',ex),('between',bt+ea))]
print('2-hourly against range, three main cases:',[(NM[c],round(m(c,'davies_h2',0)-m(c,'davies_h1',0),3),round(rng(c,0),3)) for c in 'djg'])
F={c:np.load('c404/final/truth_%s.npz'%c) for c in C}; f=[np.sqrt((F[c]['h3']**2).mean()) for c in C]; h=[m(c,'davies_h1',0) for c in C]; cost=[m(c,'davies_h3',0)-m(c,'davies_h1',0) for c in C]; add=[np.sqrt(max(m(c,'davies_h3',0)**2-m(c,'davies_h1',0)**2,0)) for c in C]; r=lambda a,b:np.corrcoef(a,b)[0,1]
print('files error 3-hourly, ten cases: r with hourly run %.2f, with cost in m/s %.2f, with cost in squares %.2f; wind speed with cost %.2f'%(r(f,h),r(f,cost),r(f,add),r([float(F[c]['wind']) for c in C],cost)))
R=dict(zip(q['rainkeys'],q['rain'])); print('rain amount over CONUS404: mean, mean absolute departure, cases')
for s in ('davies_h1','strong_h1','wall_h1','wind_h1','davies_h3','strong_h3'): a=[R['%s %s'%(c,s)][1] for c in C if '%s %s'%(c,s) in R]; print('  %-10s %.2f %.2f n %d'%(s,np.mean(a),np.mean(np.abs(np.array(a)-1)),len(a)))
