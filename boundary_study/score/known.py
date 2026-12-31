"""known.py dec|jan LABEL=RUN...: precip.py scores of a 48-cell run against the known answer (the big run), middle 28 x 28 cells and all 48 x 48."""
import sys; sys.path.insert(0,'score'); from precip import *; from multiprocessing import Pool
C={'dec':('run_b3_big',1,3,(1.,2.5,5.,7.5,10.),'faded: '),'jan':('run_s2_big',1,11,(5.,10.,20.,25.,30.),'')}; T_,h0,h,THR,_=C[sys.argv[1]]; J=[a.split('=') for a in sys.argv[2:]]
def get(r): return rain(r,h)
if __name__=='__main__':
    with Pool(8) as P: X=list(zip([n for n,_ in J],P.map(get,[r for _,r in J])))
    O=rain(T_,h0+h,h0,(-345e3,-45e3,48))
    for w in (10,0):
        M=inner(O.shape,w); print('\n%s, %d h, %s: known answer mean %.1f mm, share of cells at %s mm: %s'%(sys.argv[1],h,'middle 28 x 28' if w else 'all 48 x 48',O[M].mean(),' '.join('%g'%t for t in THR),' '.join('%.0f%%'%(100*(O[M]>=t).mean()) for t in THR)))
        print('%-22s | %-24s | %-24s | %-24s | FSS 9 km: same thresholds     | 27 km'%('run','CSI','ETS','FB'))
        for n,x in X: T=[table(x,O,t,M) for t in THR]; print('%-22s | '%n+' | '.join(' '.join('%4.2f'%q[k] for q in T) for k in ('CSI','ETS','FB'))+' | '+' | '.join(' '.join('%4.2f'%fss(x,O,t,k,M) for t in THR) for k in (3,9)))
