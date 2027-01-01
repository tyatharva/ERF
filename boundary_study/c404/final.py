"""final.py: every number of the paper, from runs of one program (erf_MX).  Scores each finished run once (c404/final/<run>.npz: errors by hour as score.py's err, rain by hour), then prints the tables and tests.  Run folder: run_m_<case>_<setup> if there (main runs repeated), else run_c4_..., marked * when
made by an older program.  Cases d j g (main), e1 to e7 (evaluation, c404/pick7.py).  Setups <davies|wall|slow|wind|dfull|davin>_<h1 h2 h3 h6 moved | f1 f3 blended>, _big, _s1, strong_h1 (10 cells, 7.5 s); slow is the characteristic scheme of the paper, wind the same without the limit on slow waves (it failed in e6)."""
import sys,os,glob,numpy as np; sys.argv=sys.argv[:1]; sys.path.insert(0,'c404'); from cases import CASES; import score as S; from multiprocessing import Pool; from scipy import stats as st
P,mid,H=S.P,S.mid,range(1,13); C=[c for c in ('d','j','g')+tuple('e%d'%n for n in range(1,8)) if c in CASES and (c[0]!='e' or os.path.exists('t/%s_ready'%c))]; NM=dict(d='December',j='January',g='Gulf'); [NM.__setitem__(c,'%s %s'%tuple(open('c404/%s.txt'%c).read().split()[4:6]).replace('_',' ') if 0 else ' '.join(open('c404/%s.txt'%c).read().split()[4:6]).replace('_',' ')) for c in C if c[0]=='e']
def find(c,s):
    for r in ('run_m_%s_%s'%(c,s),'run_c4_%s_%s'%(c,s)):
        L=r+'/run.log'
        if not os.path.exists(L): continue
        with open(L,'rb') as f: f.seek(max(0,os.path.getsize(L)-200000)); t=f.read().decode(errors='replace')
        if any(l.startswith('Coarse STEP') and 'ends' in l and float(l.split('TIME =')[1].split()[0])>=43200 for l in t.split('\n')): return r,open(r+'/binary').read().split()[0]
    return None,None
def score(a):
    c,s,r=a; f='c404/final/%s.npz'%r
    if not os.path.exists(f):
        o=[];w=[]
        for h in H: x=S.run((r,h)); t,z=S.frame(c,'hours',h); o.append(S.err(x[0],t,z)); w.append(x[1])
        np.savez(f,E=np.array(o),rain=np.array(w))
    q=np.load(f); return (c,s),(q['E'],q['rain'])
def truth(c):
    f='c404/final/truth_%s.npz'%c
    if not os.path.exists(f):
        T=[S.frame(c,'hours',h) for h in H]; F={}
        for n in (1,2,3,6):
            for k in 'hf':
                if os.path.isdir('c404/%s/%s%d'%(CASES[c][0],k,n)) and n>1: F['%s%d'%(k,n)]=[S.err(S.frame(c,'%s%d'%(k,n),h)[0],T[h-1][0],T[h-1][1])[0] for h in H]
        w=np.hypot(*[np.array([t[0][i] for t in T]) for i in (0,1)]); z=T[0][1]; K=np.gradient(z)*(z<1e4); np.savez(f,rain=S.truth_rain(c),wind=(w.mean((0,1,2))*K).sum()/K.sum(),**F)
    q=np.load(f); return c,{k:q[k] for k in q.files}
if __name__=='__main__':
    SET=['%s_%s'%(m,h) for m in ('davies','wall','slow','wind','dfull','davin') for h in ('h1','h2','h3','h6','f1','f3')]+['davies_h1_big','davies_h1_s1','wind_h1_s1','strong_h1','strong_h3']; J=[];B={}
    for c in C:
        for s in SET:
            r,b=find(c,s)
            if r: J.append((c,s,r)); B[c,s]=b
    with Pool(10) as Po: R=dict(Po.map(score,J,chunksize=1)); T=dict(Po.map(truth,C,chunksize=1))
    W={k:v[0][:,0].mean() for k,v in R.items()}; old=lambda k:'' if B[k] in ('erf_MX','erf_NS') else '*'; g=lambda c,s:W.get((c,s),np.nan); f3=lambda c,s:('%.3f%s'%(W[c,s],old((c,s))) if (c,s) in W else '-').rjust(7)
    print('runs scored: %d, of them by an older program (*): %d'%(len(J),sum(b not in ('erf_MX','erf_NS') for b in B.values()))); print('\nWIND ERROR, m/s, middle, mean of hours 1 to 12'); K=[s for s in SET if any((c,s) in W for c in C)]
    print('%-20s'%'case'+' '.join(s.replace('davies','dav').rjust(9) for s in K)+' | wind  crossing h | rain mm')
    for c in C: print('%-20s'%NM[c]+' '.join(f3(c,s).rjust(9) for s in K)+' | %4.1f  %4.1f | %5.2f'%(T[c]['wind'],64*CASES[c][3]/3600/T[c]['wind'],T[c]['rain'].sum(0)[mid].mean()))
    def test(n,f,cs):
        v=np.array([f(c) for c in cs]); k=np.isfinite(v); v=v[k]
        if len(v)<2: print('  %-52s too few yet (%d)'%(n,len(v))); return
        ci=st.t.ppf(.975,len(v)-1)*v.std(ddof=1)/len(v)**.5; p=2*st.t.sf(abs(v.mean())/(v.std(ddof=1)/len(v)**.5),len(v)-1); print('  %-52s %+.3f (95%% %+.3f to %+.3f), p %.4f, n %d, positive in %d | %s'%(n,v.mean(),v.mean()-ci,v.mean()+ci,p,len(v),(v>0).sum(),' '.join('%+.3f'%x for x in v)))
    for n,cs in (('EVALUATION CASES',[c for c in C if c[0]=='e']),('ALL CASES',C)):
        if not cs: continue
        print('\n%s: paired differences, m/s'%n); D=lambda c:g(c,'davies_h1')
        test('plain wall - Davies',lambda c:g(c,'wall_h1')-D(c),cs); test('NSCBC - Davies',lambda c:g(c,'slow_h1')-D(c),cs); test('strong zone - Davies',lambda c:g(c,'strong_h1')-D(c),cs); test('3-hourly - hourly less the range of the four walls',lambda c:g(c,'davies_h3')-D(c)-np.ptp([x for x in (g(c,m+'_h1') for m in ('davies','wall','slow','strong')) if np.isfinite(x)]),cs); test('characteristic with the limit - without (cases both finished)',lambda c:g(c,'slow_h1')-g(c,'wind_h1'),cs); test('NSCBC - plain wall',lambda c:g(c,'slow_h1')-g(c,'wall_h1'),cs); test('3-hourly - hourly (Davies)',lambda c:g(c,'davies_h3')-D(c),cs)
        test('  that less the worse wall, all three finished',lambda c:g(c,'davies_h3')-np.maximum(g(c,'wall_h1'),g(c,'slow_h1')),cs); test('  that less the worse wall of those that finished',lambda c:g(c,'davies_h3')-np.fmax(g(c,'wall_h1'),g(c,'slow_h1')),cs); test('blended - moved (Davies, hourly)',lambda c:g(c,'davies_f1')-D(c),cs)
        w=[min(('davies','wall','slow'),key=lambda m:g(c,m+'_h1')) for c in cs if all(np.isfinite(g(c,m+'_h1')) for m in ('davies','wall','slow'))]; print('  lowest of the three walls, hourly: '+', '.join('%s %d'%(m,w.count(m)) for m in ('davies','wall','slow')))
    print('\nRAIN, 12 h, middle: match (correlation) | amount | ETS 2.5 mm | FSS 2.5 mm, 28 km'); G={}
    for c in C:
        O=T[c]['rain'].sum(0)
        for s in ('davies_h1','strong_h1','wall_h1','slow_h1','wind_h1','davies_h3','davies_f1','davies_f3','strong_h3'):
            if (c,s) in R: x=R[c,s][1][-1]; G[c,s]=(np.corrcoef(x[mid],O[mid])[0,1],x[mid].mean()/O[mid].mean(),P.table(x,O,2.5,mid)['ETS'],P.fss(x,O,2.5,7,mid)); print('  %-20s %-10s %.3f | %.2f | %.2f | %.2f'%((NM[c],s)+G[c,s]))
    np.savez('c404/final.npz',keys=np.array(['%s %s'%k for k in W]),wind=np.array(list(W.values())),byhour=np.array([R[k][0] for k in W]),old=np.array([B[k] not in ('erf_MX','erf_NS') for k in W]),rainkeys=np.array(['%s %s'%k for k in G]),rain=np.array(list(G.values())),names=np.array([[c,NM[c]] for c in C]))
