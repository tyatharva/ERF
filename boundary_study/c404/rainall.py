"""rainall.py: rain over 12 h, all cases together, against CONUS404's own, 44 x 44 middle cells: critical success index, equitable threat score and frequency bias from the counts of all cases added up; fractions skill score from the sums of all cases (1, 7 and 15 cells = 4, 28, 60 km).
Only cases that all six setups finished, so that the columns compare.  Then per threshold how many cases each setup beats tuned Davies in ETS."""
import os,sys,numpy as np; from scipy.ndimage import uniform_filter; mid=np.zeros((64,64),bool); mid[10:54,10:54]=True; q=np.load('c404/final.npz'); C=[c for c,_ in q['names']]
S=(('davies_h1','Gentle zone'),('strong_h1','Strong zone'),('wall_h1','Specified'),('slow_h1','Characteristic'),('davies_h3','Gentle zone, 3-hourly'),('davies_f1','Gentle zone, blended')); T=(1,2.5,5,10,25); N=(1,7,15)
def rain(c,s):
    for r in ('run_m_%s_%s'%(c,s),'run_c4_%s_%s'%(c,s)):
        f='c404/final/%s.npz'%r
        if os.path.exists(f): return np.load(f)['rain'][-1]
A={(c,s):rain(c,s) for c in C for s,_ in S}; K=[c for c in C if all(A[c,s] is not None for s,_ in S)]; O={c:np.load('c404/final/truth_%s.npz'%c)['rain'].sum(0) for c in K}; print('cases: %d (%s)\n'%(len(K),' '.join(K)))
def ets(f,o): a=(f&o).sum(); b=(f&~o).sum(); c=(~f&o).sum(); return a,b,c,f.size
def scores(L): a,b,c,n=L; r=(a+b)*(a+c)/n; return a/(a+b+c),(a-r)/(a+b+c-r),(a+b)/(a+c)
R=np.array
for m,i in (('Critical success index',0),('Equitable threat score',1),('Frequency bias',2)):
    print(m+'\n\n| Rain over 12 h, mm | '+' | '.join(n for _,n in S)+' |\n|---|'+'---|'*len(S))
    for t in T: print('| %g | '%t+' | '.join('%.2f'%scores(sum(R(ets(A[c,s][mid]>=t,O[c][mid]>=t)) for c in K))[i] for s,_ in S)+' |')
    print()
print('Fractions skill score\n\n| Rain, mm | Neighbourhood, km | '+' | '.join(n for _,n in S)+' |\n|---|---|'+'---|'*len(S))
for t in T:
    for n in N:
        o=[]
        for s,_ in S:
            u=d=0
            for c in K: p,z=[uniform_filter((x>=t).astype('f8'),n,mode='nearest')[mid] for x in (A[c,s],O[c])]; u+=((p-z)**2).sum(); d+=(p*p).sum()+(z*z).sum()
            o.append('%.2f'%(1-u/d))
        print('| %g | %d | '%(t,4*n)+' | '.join(o)+' |')
e=lambda c,s,t:scores(ets(A[c,s][mid]>=t,O[c][mid]>=t))[1]
print('\nCases in which the equitable threat score is above / below that of Davies (cases with 5 to 95%% of the cells at or over the threshold)')
for t in T:
    k=[c for c in K if .05<(O[c][mid]>=t).mean()<.95]; print('  %4g mm, %d cases: '%(t,len(k))+'; '.join('%s %d/%d, mean %+.3f'%(n,sum(e(c,s,t)>e(c,'davies_h1',t)+1e-9 for c in k),sum(e(c,s,t)<e(c,'davies_h1',t)-1e-9 for c in k),np.nanmean([e(c,s,t)-e(c,'davies_h1',t) for c in k])) for s,n in S[1:]))
