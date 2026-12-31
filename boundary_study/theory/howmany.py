"""howmany.py: how many weather cases?  Differences between paired runs in the three cases (wind error, middle, m/s), their t test, and the chance (power) that n new cases show a mean difference of the same size at 5%, two-sided."""
import numpy as np; from scipy import stats as st
D={'plain wall - Davies, hourly':(.066,.081,.086),'NSCBC - Davies, hourly':(.063,.086,.042),'cost of 3-hourly data (Davies)':(.283,.623,.225),'cost of 3-hourly data - choice of wall':(.283-.066,.623-.081,.225-.086),'blended - moved, hourly (2 storms)':(.167,.179)}
def power(d,n): c=st.t.ppf(.975,n-1); L=d*n**.5; return 1-st.nct.cdf(c,n-1,L)+st.nct.cdf(-c,n-1,L)
for k,v in D.items():
    v=np.array(v); n=len(v); d=v.mean()/v.std(ddof=1); p=2*st.t.sf(abs(d)*n**.5,n-1); print('%-40s mean %.3f, spread %.3f, p %.3f with %d | power with 4, 5, 6, 8, 10 new cases: %s'%(k,v.mean(),v.std(ddof=1),p,n,' '.join('%.0f%%'%(100*power(d,m)) for m in (4,5,6,8,10))))
