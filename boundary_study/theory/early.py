"""The lowest 300 m in the first minute: horizontal means of qv, theta, wind at start and 64 s, and the driving data's own profile."""
import numpy as np
exec(open('theory/force.py').read().split("F0,F1=")[0].split('"""',2)[2].replace("t/ab_wall_only/plt00000","t/pg_off/plt00000").replace("t/ab_wall_only/plt00100","t/pg_off/plt00100"))
F=frame('frames_dry/3d/ERF_IC_2020_12_28_00_00.bin'); s=np.ix_(range(10),(F[1]>-108e3)&(F[1]<162e3),(F[0]>-408e3)&(F[0]<-138e3)); print('driving levels: '+' | '.join('%.0f m qv %.2f th %.2f U %.1f'%(F[2][k],1e3*F[3][5][s][k].mean(),F[3][4][s][k].mean(),np.hypot(F[3][1],F[3][2])[s][k].mean()) for k in range(6)))
import os
c=run('run_PG_wall_only/plt04816')
for k in range(10): print('%5.0f m'%z[k],' | '.join('%s '%n+' '.join('%.2f'%(f*m[n][...,k][B].mean()) for m in (a,b,c)) for n,f in (('qv',1e3),('theta',1))),'| wind',' '.join('%.2f'%np.hypot(m['x_velocity'],m['y_velocity'])[...,k][B].mean() for m in (a,b,c)),'| temp',' '.join('%.2f'%(m['theta'][...,k]*(m['pressure'][...,k]/1e5)**.2857)[B].mean() for m in (a,b,c)))
