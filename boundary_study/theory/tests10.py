"""tests10.py: the four tests of the ten-case same-model test fixed in EXPERIMENTS.md ("How the ten-case result will be worded"), with the Holm correction; the 90% interval of strong less gentle; outcomes of X1 to X5."""
import numpy as np; from scipy import stats as st
q=np.load('c404/truth.npz'); X=dict(zip(q['keys'],q['byhour'])); RN=dict(zip(q['keys'],q['rain'])); f=np.load('c404/final.npz'); W=dict(zip(f['keys'],f['byhour'])); C=[c for c,_ in f['names']]; N=[c for c in C if c[0]=='e']
m=lambda c,s,D=X:D['%s %s'%(c,s)][:,0].mean(); S=('davies_h1','strong_h1','wall_h1','slow_h1')
def ci(x,a=.95): x=np.array(x); h=st.t.ppf(.5+a/2,len(x)-1)*x.std(ddof=1)/len(x)**.5; return x.mean(),x.mean()-h,x.mean()+h,st.ttest_1samp(x,0)[1]
I=lambda c:m(c,'davies_h3')-m(c,'davies_h1'); R=lambda c:np.ptp([m(c,s) for s in S]); g=lambda c,s,D=X:m(c,s,D)-m(c,'davies_h1',D); assert len(C)==10 and len(N)==7
T={'(a) interval less range, seven new':[I(c)-R(c) for c in N],'(b) strong less gentle, ten':[g(c,'strong_h1') for c in C],'(c) that lead, ERF less CONUS404 reference':[g(c,'strong_h1')-g(c,'strong_h1',W) for c in C],'(d) specified less gentle':[g(c,'wall_h1') for c in C],'(d) characteristic less gentle':[g(c,'slow_h1') for c in C]}
p={n:ci(x)[3] for n,x in T.items()}; o=sorted(p,key=p.get); a=0; H={}
for k,n in enumerate(o): a=max(a,min(1,(len(o)-k)*p[n])); H[n]=a
for n,x in T.items(): print('%-46s %+.3f (%+.3f to %+.3f) p %.4f, Holm %.4f'%((n,)+ci(x)+(H[n],)))
print('strong less gentle, 90%% interval: %+.3f to %+.3f'%ci(T['(b) strong less gentle, ten'],.9)[1:3]); print('against CONUS404, strong less gentle %+.3f (%+.3f to %+.3f) p %.4f'%ci([g(c,'strong_h1',W) for c in C]))
r=lambda c,s:RN['%s %s'%(c,s)][0]; print('X1 plain',sum(I(c)>R(c) for c in N),'of 7; X2 %+.3f; X3 mean %+.3f, lowest %+.3f; X4'%(np.mean(T['(b) strong less gentle, ten']),np.mean(T['(d) characteristic less gentle']),min(T['(d) characteristic less gentle'])),sum(g(c,'wall_h1')>0 for c in N),'of 7; X5',sum(r(c,'strong_h1')<r(c,'davies_h1') for c in N),'of 7')
