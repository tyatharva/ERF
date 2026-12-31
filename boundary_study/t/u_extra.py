"""u_extra.py: strong zone, 3-hourly: ETS at each threshold is not needed again; here the shares by wind and the hours."""
import numpy as np; from scipy import stats as st
q=np.load('c404/final.npz'); K=list(q['keys']); H=dict(zip(K,q['byhour'])); W=dict(zip(K,q['wind'])); C=[c for c,_ in q['names']]; R=dict(zip(q['rainkeys'],q['rain'])); calm=('g','e4','e6')
g=lambda c,s:float(W[c+' '+s]); d=lambda f,cs:np.array([f(c) for c in cs]); fast=[c for c in C if c not in calm]
f3=lambda c:g(c,'strong_h3')-g(c,'davies_h3'); I=lambda c:g(c,'strong_h3')-g(c,'strong_h1')
print('strong-tuned 3h: fast %.3f calm %.3f; interval strong %%: ten %.0f new %.0f fast %.0f; new mean %.3f p %.4f'%(d(f3,fast).mean(),d(f3,calm).mean(),100*np.mean([I(c)/g(c,'strong_h1') for c in C]),100*np.mean([I(c)/g(c,'strong_h1') for c in C[3:]]),100*np.mean([I(c)/g(c,'strong_h1') for c in fast]),d(I,C[3:]).mean(),st.ttest_1samp(d(I,C[3:]),0).pvalue))
print('strong-tuned by hour, 3h, ten:',np.round(np.mean([np.array(H[c+' strong_h3'])[:,0]-np.array(H[c+' davies_h3'])[:,0] for c in C],0),3)); print('same, hourly:',np.round(np.mean([np.array(H[c+' strong_h1'])[:,0]-np.array(H[c+' davies_h1'])[:,0] for c in C],0),3))
r=np.array([R[c+' strong_h3'][1]/R[c+' davies_h3'][1] for c in C]); print('rain amount strong/tuned 3h',np.round(r,2),'less in',(r<.995).sum(),'mean %.2f'%r.mean()); a=lambda c,s:abs(R[c+' '+s][1]-1); print('nearer CONUS404: strong',[c for c in C if a(c,'strong_h3')<a(c,'davies_h3')])
print('ETS 2.5mm strong-tuned 3h',[round(float(R[c+' strong_h3'][2]-R[c+' davies_h3'][2]),2) for c in C])
