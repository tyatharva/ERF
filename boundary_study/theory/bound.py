"""bound.py: how much the same-model test can overstate the interval (the larger ERF run is itself driven by hourly moved fields): at most half of the growth of the squared error from 1 to 3 h against CONUS404 is added to the squared hourly error with ERF; first hours of the calm cases; 2-hourly data by linear growth of the squared error."""
import numpy as np; from scipy import stats as st
q=np.load('c404/truth.npz'); X=dict(zip(q['keys'],q['byhour'])); RN=dict(zip(q['keys'],q['rain'])); f=np.load('c404/final.npz'); W=dict(zip(f['keys'],f['byhour'])); C=[c for c,_ in f['names']]; N=C[3:]
m=lambda D,c,s,H=slice(None):D['%s %s'%(c,s)][H,0].mean(); S=('davies_h1','strong_h1','wall_h1','slow_h1')
def T(n,x): x=np.array(x); h=st.t.ppf(.975,len(x)-1)*x.std(ddof=1)/len(x)**.5; print('%-60s %+.4f (%+.3f,%+.3f) p %.4f pos %d/%d'%(n,x.mean(),x.mean()-h,x.mean()+h,st.ttest_1samp(x,0)[1],(x>0).sum(),len(x)),x.round(3))
sq=lambda a,b:np.sqrt(a*a-b*b)
T('interval in squares, ERF less CONUS404',[sq(m(X,c,'davies_h3'),m(X,c,S[0]))-sq(m(W,c,'davies_h3'),m(W,c,S[0])) for c in C]); T('zone removed, ERF less CONUS404',[sq(m(X,c,S[2]),m(X,c,S[0]))-sq(m(W,c,S[2]),m(W,c,S[0])) for c in C])
R=lambda D,c:np.ptp([m(D,c,s) for s in S])
for c in 'djg': A=m(W,c,S[0])**2; print(c,'growth to 3 h over growth to 2 h, squared',(m(W,c,'davies_h3')**2-A)/(m(W,c,'davies_h2')**2-A))
b=lambda c:np.sqrt(m(X,c,S[0])**2+(m(W,c,'davies_h3')**2-m(W,c,S[0])**2)/2); T('bound: interval with ERF',[m(X,c,'davies_h3')-b(c) for c in C]); T('bound less range',[m(X,c,'davies_h3')-b(c)-R(X,c) for c in C]); T('   seven',[m(X,c,'davies_h3')-b(c)-R(X,c) for c in N])
H=slice(0,4); print('calm, hours 1-4, interval less range',{c:round(float(m(X,c,'davies_h3',H)-m(X,c,S[0],H)-np.ptp([m(X,c,s,H) for s in S])),3) for c in ('g','e4','e6')})
H=slice(8,12); print('hours 9-12',{c:round(float(m(X,c,'davies_h3',H)-m(X,c,S[0],H)-np.ptp([m(X,c,s,H) for s in S])),3) for c in C})
a=np.array([[RN['%s %s'%(c,s)][0]/RN['%s %s'%(c,s)][1] for s in S] for c in C]); T('rain departure strong less gentle, seven',abs(a[3:,1]-1)-abs(a[3:,0]-1)); print(abs(a[3:]-1).mean(0)); print('rain strong/gentle-1',(a[:,1]/a[:,0]-1).round(3),np.median(a[:,1]/a[:,0]-1))
l=lambda D:[np.sqrt(m(D,c,S[0])**2+(m(D,c,'davies_h3')**2-m(D,c,S[0])**2)/2)-m(D,c,S[0]) for c in C]; T('2 h by linear growth, CONUS404',l(W)); T('  less range',np.array(l(W))-[R(W,c) for c in C]); T('2 h, ERF',l(X)); T('  less range',np.array(l(X))-[R(X,c) for c in C])
