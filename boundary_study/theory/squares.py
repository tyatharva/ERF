"""squares.py: interval against range with errors added in squares (Section 3.2), ten cases against CONUS404 and the same-model cases."""
import numpy as np; from scipy import stats as st
q=np.load('c404/final.npz'); W=dict(zip(q['keys'],q['byhour'])); C=[c for c,_ in q['names']]; NM=dict(q['names']); S=('davies','strong','wall','slow'); m=lambda c,s:W['%s %s'%(c,s)][:,0].mean()
I=[];R=[]
for c in C:
    e=[m(c,s+'_h1') for s in S]; i=np.sqrt(m(c,'davies_h3')**2-m(c,'davies_h1')**2); r=np.sqrt(max(e)**2-min(e)**2); I.append(i); R.append(r); print(NM[c],'interval %.2f range %.2f ratio %.2f'%(i,r,i/r))
I,R=np.array(I),np.array(R); d=I-R; h=st.t.ppf(.975,9)*d.std(ddof=1)/10**.5; print('mean %.2f %.2f ratio of means %.2f diff %.2f (%.2f to %.2f) p %.4f, more in %d'%(I.mean(),R.mean(),I.mean()/R.mean(),d.mean(),d.mean()-h,d.mean()+h,st.ttest_1samp(d,0)[1],(d>0).sum()))
q=np.load('c404/truth.npz'); X=dict(zip(q['keys'],q['byhour'])); 
for c in [c for c in C if "%s davies_h3"%c in X]:
    e=[X['%s %s_h1'%(c,s)][:,0].mean() for s in S]; i=np.sqrt(X['%s davies_h3'%c][:,0].mean()**2-e[0]**2); r=np.sqrt(max(e)**2-min(e)**2); print(c,'ERF: interval %.2f range %.2f ratio %.2f'%(i,r,i/r))

W4=[C.index(c) for c in ('d','j','e1','e2')]; O=[k for k in range(10) if k not in W4]; print('four cases near the western edge of CONUS404: ratio of means in squares %.2f, others %.2f'%(I[W4].mean()/R[W4].mean(),I[O].mean()/R[O].mean()))
D=np.array([m(c,'davies_h3')-m(c,'davies_h1') for c in C]); G=np.array([np.ptp([m(c,s+'_h1') for s in S]) for c in C]); print('plain: near the edge %.2f, others %.2f'%(D[W4].mean()/G[W4].mean(),D[O].mean()/G[O].mean()))
