"""bigsame.py: larger box against tuned Davies in the 64 x 64 box over the hours both have, middle 44 x 44 cells, m/s."""
import numpy as np
for d,n in (('g','score_g_h1'),):
    q=np.load('c404/%s.npz'%n); L=list(q['labels']); E=q['E'][...,0]; a,b=E[L.index('Davies')],E[L.index('larger_box')]; k=np.isfinite(b); print(n,'hours',k.sum(),'| 64: %.3f | 96: %.3f | difference %+.3f'%(a[k].mean(),b[k].mean(),(b-a)[k].mean())); print('  other walls, same hours:',' '.join('%s %.3f'%(m,E[i][k].mean()) for i,m in enumerate(L)))
