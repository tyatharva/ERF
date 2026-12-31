"""wrfgap.py: where do we lose to the nested WRF run?  December, 96 cells, 10+ cells in, against radar.  By hour: mean rain, correlation, CSI and FSS; the shift that fits best (a rain field in the wrong place by a
steady offset); and the size of the rain bands (share of variance at scales above 60 km, 24-60, below 24)."""
import sys,os; sys.path.insert(0,'score'); from precip import *; from scipy.ndimage import shift as sh,gaussian_filter as gf; from multiprocessing import Pool
L=lambda n,a,b:np.load(os.path.expanduser('~/ERF/refs/ocean_%s_h%d_h%d.npy'%(n,a,b))); M=inner((96,96),10); W=[(0,1),(1,2),(2,3),(0,3)]
def ref(n): h1,h2,h3=L(n,0,1),L(n,0,2),L(n,0,3); return {(0,1):h1,(1,2):h2-h1,(2,3):h3-h2,(0,3):h3}
def run(r): c=[rain(r,h) for h in (1,2,3)]; return {(0,1):c[0],(1,2):c[1]-c[0],(2,3):c[2]-c[1],(0,3):c[2]}
R={'new Davies tuned':'run_96_davies_fl','new plain wall':'run_RN_morr','new NSCBC char':'run_96_nscbc_char','Aug NSCBC no leak':'aug/run_nscbcmass'}
if __name__=='__main__':
    O=ref('mrms'); X={'WRF d02':ref('d02')}
    with Pool(4) as P: X.update(zip(R,P.map(run,R.values())))
    print('radar mean by hour: '+' '.join('%.2f'%O[w][M].mean() for w in W[:3])+' mm'); c=lambda a,b:np.corrcoef(a[M],b[M])[0,1]
    print('%-18s | %-26s | %-29s | %-26s | %-26s | best shift 0-3 h (km E, N): match'%('run','amount h1 h2 h3 all','match h1 h2 h3 all','FSS 27 km at 1 mm/h or 5 mm','ETS same'))
    for n,x in X.items():
        S=max((c(sh(x[0,3],(i,j),order=1,mode='nearest'),O[0,3]),3*i,3*j) for i in range(-8,9) for j in range(-8,9)); t=[1.,1.,1.,5.]
        print('%-18s | %s | %s | %s | %s | %+3d %+3d: %.2f'%(n,' '.join('%5.2f'%(x[w][M].mean()/O[w][M].mean()) for w in W),' '.join('%+5.2f'%c(x[w],O[w]) for w in W),' '.join('%5.2f'%fss(x[w],O[w],q,9,M) for w,q in zip(W,t)),' '.join('%5.2f'%table(x[w],O[w],q,M)['ETS'] for w,q in zip(W,t)),S[1],S[2],S[0]))
    print('\nshare of variance by scale, 0-3 h: above 60 km | 24-60 | below 24;  match of each part with radar')
    parts=lambda a:(gf(a,10),gf(a,4)-gf(a,10),a-gf(a,4))
    for n,x in {'radar':O,**X}.items(): p,q=parts(x[0,3]),parts(O[0,3]); v=[k[M].var() for k in p]; print('  %-18s %s | %s'%(n,' '.join('%3.0f%%'%(100*k/sum(v)) for k in v),' '.join('%+.2f'%c(a,b) for a,b in zip(p,q))))
    print('\nmean rain 0-3 h by strips of 19 km, west to east (10+ in):')
    for n,x in {'radar':O,**X}.items(): print('  %-18s %s'%(n,' '.join('%4.1f'%x[0,3][i:i+7,10:86].mean() for i in range(10,86,7))))
    print('south to north:')
    for n,x in {'radar':O,**X}.items(): print('  %-18s %s'%(n,' '.join('%4.1f'%x[0,3][10:86,i:i+7].mean() for i in range(10,86,7))))
