"""trialscore.py: tools/trial.sh against the known answer: wind error (as b3/score2.py) every half hour, mean of hours 1, 2, 3 per data type, and over both: the rule for method 4 is the lowest of the last."""
import sys,os,numpy as np; src=open('figs/fade.py').read(); exec(src.split("T=[(")[0]); exec(src[src.index("def time(p)"):src.index("if __name__")])
R={'Davies tuned':('run_b3_davies_tuned','run_b3m_davies_tuned'),'plain wall':('run_b3_wall_only','run_b3m_flather'),'wind-aware':('run_wm_a_perfect','run_wm_a_mv'),'  + slow part out':('run_wm_slow_perfect','run_wm_slow_mv'),'  + inflow zone':('run_wm_zone_perfect','run_wm_zone_mv'),'  + both':('run_wm_both_perfect','run_wm_both_mv'),'Davies, inflow only':('run_wm_davin_perfect','run_wm_davin_mv')}
R={k:v for k,v in R.items() if all(os.path.exists(x) and len(glob.glob(x+'/plt?????'))>6 for x in v)}; tt=[1800*k for k in range(1,7)]
if __name__=='__main__':
    J=[('run_b3_big',3600+t) for t in tt]+[(r,t) for v in R.values() for r in v for t in tt]
    with Pool(12) as P: D=dict(zip(J,P.map(at,J,chunksize=1)))
    def e(r,t): p,q=D[r,t],D['run_b3_big',3600+t]; K=q[1]<1e4; return np.sqrt(sum(((u-v)[...,K]**2).mean() for u,v in zip(p[0],q[0])))
    print('%-22s | perfect, 0.5 to 3 h             | mean 1 2 3 | moved, 0.5 to 3 h               | mean 1 2 3 | both'%'wind error, m/s')
    for n,v in R.items(): E=np.array([[e(r,t) for t in tt] for r in v]); m=E[:,1::2].mean(1); print('%-22s | %s | %.3f      | %s | %.3f      | %.3f'%(n,' '.join('%.2f'%x for x in E[0]),m[0],' '.join('%.2f'%x for x in E[1]),m[1],m.mean()))
