"""radar.py [wall=0|10] LABEL=RUN...: precip.py scores of 0-3 h rain, December, 96 cells, against radar.  RUN = WRF, HRRR or a run folder; missing runs are skipped.  wall = cells left out along the walls."""
import sys,os; sys.path.insert(0,'score'); from precip import *; from multiprocessing import Pool
H=os.path.expanduser('~/ERF/refs/ocean_%s_h0_h3.npy'); w=10; J=[]
for a in sys.argv[1:]:
    k,v=a.split('=')
    if k=='wall': w=int(v)
    else: J.append((k,v))
def get(v):
    if v in ('WRF','HRRR'): return np.load(H%{'WRF':'d02','HRRR':'hrrr'}[v])
    try: return rain(v,3)
    except (AssertionError,ValueError): return None
if __name__=='__main__':
    with Pool(8) as P: X=[(n,x) for (n,_),x in zip(J,P.map(get,[v for _,v in J])) if x is not None]
    O=np.load(H%'mrms'); M=inner(O.shape,w); print('radar: mean %.2f mm; share of cells at or above %s mm: %s | %d cells scored, %d left out along each wall'%(O[M].mean(),' '.join('%g'%t for t in THR),' '.join('%.1f%%'%(100*(O[M]>=t).mean()) for t in THR),M.sum(),w))
    print('%-22s | '%'run'+' | '.join('%-27s'%('%s at %s'%(k,' '.join('%g'%t for t in THR))) for k in ('CSI','ETS','FB'))+' | corr  amount')
    for n,x in X: T=[table(x,O,t,M) for t in THR]; print('%-22s | '%n+' | '.join('%-27s'%' '.join('%5.2f'%q[k] for q in T) for k in ('CSI','ETS','FB'))+' | %.2f  %.2f'%(np.corrcoef(x[M],O[M])[0,1],x[M].mean()/O[M].mean()))
    for t in THR[:]:
        print('\nFSS at %g mm (useful from %.2f), squares of %s km'%(t,useful(O,t,M),' '.join('%d'%(3*n) for n in NB)))
        for n,x in X: print('  %-22s %s'%(n,' '.join('%5.2f'%fss(x,O,t,k,M) for k in NB)))
    print('\nFSS of place alone (each field cut at its own wettest 25%%, 10%%, 5%%), squares of 9 27 45 km')
    for n,x in X: print('  %-22s %s'%(n,' | '.join(' '.join('%5.2f'%fssp(x,O,p,k,M) for k in (3,9,15)) for p in (75,90,95))))
