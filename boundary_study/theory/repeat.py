"""repeat.py: how far the repeats of the CONUS404 test (same wall, start changed slightly) are from their originals, middle cells, by hour."""
import sys; sys.argv=['x','d']; exec(open('c404/score.py').read().split("if __name__=='__main__':")[0])
z=frame('d','hours',1)[1]
with Pool(8) as Po:
    for n in ('davies','wind'):
        R='run_c4_d_%s_h1'%n; X=Po.map(run,[(r,h) for h in (1,3,6,9,12) for r in (R,R+'_s1')]); print(n,'wind between the two runs, m/s, at 1 3 6 9 12 h:',' '.join('%.3f'%err(X[2*k][0],X[2*k+1][0],z)[0] for k in range(5)),'| 12-h rain, rms mm %.2f'%np.sqrt(((X[8][1]-X[9][1])[mid]**2).mean()))
