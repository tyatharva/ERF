"""Runs of the three main cases scored against (a) CONUS404 and (b) our own 96 x 96 run, same cells, by distance from the boundary."""
import sys,numpy as np; sys.path[:0]=['c404','score']; import score as S; from multiprocessing import Pool
CS='djg'; SET=['davies_h1','strong_h1','wall_h1','slow_h1','davies_h3','strong_h3','davies_h1_big']; H=range(1,13)
B=((10,64),(10,16),(16,24),(24,64))
def job(a):
    c,s,h=a; x=S.run(('run_m_%s_%s'%(c,s),h)); return a,None if x is None else x[0]
def e(x,t,z,lo,hi):
    m=(S.Q>=lo)&(S.Q<hi); K=np.gradient(z)*(z<1e4); K/=K.sum(); return np.sqrt((((x[0]-t[0])[m]**2+(x[1]-t[1])[m]**2)*K).sum(-1).mean())
if __name__=='__main__':
    with Pool(6) as P: X=dict(P.map(job,[(c,s,h) for c in CS for s in SET for h in H],chunksize=2))
    for ref in ('CONUS404','96 x 96 run'):
        for lo,hi in B:
            print('\nagainst %s, cells %d to %s'%(ref,lo,hi if hi<64 else 'center')); print('%-9s'%''+' '.join('%10s'%s for s in SET))
            for c in CS:
                r=[]
                for s in SET:
                    v=[]
                    for h in H:
                        t,z=S.frame(c,'hours',h)
                        if ref!='CONUS404': t=X[c,'davies_h1_big',h]
                        v.append(np.nan if X[c,s,h] is None or t is None else e(X[c,s,h],t,z,lo,hi))
                    r.append(np.mean(v))
                print('%-9s'%c+' '.join('%10.3f'%q for q in r))
