"""robust.py: do the paper's comparisons hold beyond the main score?  From c404/final.npz (all runs, by hour, six errors): wind, theta, vapour in the middle and in the outer 10 cells; first and second 6 hours; paired t test and Wilcoxon signed rank.  Differences in % of tuned Davies with hourly moved data."""
import numpy as np; from scipy import stats as st
q=np.load('c404/final.npz'); X=dict(zip(q['keys'],q['byhour'])); C=[c for c,_ in q['names']]; N=('wind, middle','theta, middle','vapour, middle','wind, outer','theta, outer','vapour, outer')
D=(('strong zone - Davies','strong_h1','davies_h1'),('plain wall - Davies','wall_h1','davies_h1'),('characteristic - Davies','wind_h1','davies_h1'),('characteristic - plain','wind_h1','wall_h1'),('3-hourly - hourly','davies_h3','davies_h1'),('blended - moved','davies_f1','davies_h1'))
def line(t,v): v=np.array([x for x in v if np.isfinite(x)]); print('  %-30s '%t+('%+6.1f%%  t p %.4f  rank p %.4f  positive in %d of %d'%(v.mean(),st.ttest_1samp(v,0).pvalue,st.wilcoxon(v).pvalue,(v>0).sum(),len(v)) if len(v)>2 else 'too few'))
for cs,n in (([c for c in C if c[0]=='e'],'EVALUATION CASES'),(C,'ALL CASES')):
    print(n)
    for t,a,b in D:
        ok=[c for c in cs if '%s %s'%(c,a) in X and '%s %s'%(c,b) in X and c+' davies_h1' in X]; e=lambda c,s,j,h=slice(None):X['%s %s'%(c,s)][h,j].mean(); print(' '+t)
        for j,m in enumerate(N): line(m,[100*(e(c,a,j)-e(c,b,j))/e(c,'davies_h1',j) for c in ok])
        for m,h in (('wind, middle, hours 1 to 6',slice(0,6)),('wind, middle, hours 7 to 12',slice(6,12))): line(m,[100*(e(c,a,0,h)-e(c,b,0,h))/e(c,'davies_h1',0,h) for c in ok])
