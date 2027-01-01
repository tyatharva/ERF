"""limit.py: the characteristic scheme with the limit on slow waves at 1 and 2 m/s against 0.5 (tools/limit_runs.sh): wind error, its change, largest departure of the wind of the outermost columns is in theory/west_noise.py."""
import sys,os,numpy as np; from multiprocessing import Pool; sys.path[:0]=['c404','score']
def one(a):
    import score as S; from cases import CASES
    c,r,h=a; x=S.run((r,h)); return a,np.nan if x is None else S.err(x[0],*S.frame(c,'hours',h)[:2])[0]
if __name__=='__main__':
    R=[('e6','run_m_e6_slow_h1'),('e6','run_m_e6_slow1_h1'),('e6','run_m_e6_slow2_h1'),('d','run_m_d_slow_h1'),('d','run_m_d_slow2_h1'),('g','run_m_g_slow_h1'),('g','run_m_g_slow2_h1')]; R=[x for x in R if os.path.isdir(x[1])]
    with Pool(6) as P: X=dict(P.map(one,[(c,r,h) for c,r in R for h in range(1,13)],chunksize=4))
    for c,r in R: v=np.array([X[c,r,h] for h in range(1,13)]); b=np.array([X[c,'run_m_%s_slow_h1'%c,h] for h in range(1,13)]); print('%-20s wind error %.3f, change %+.4f, by hour'%(r,v.mean(),(v-b).mean()),v.round(2))
