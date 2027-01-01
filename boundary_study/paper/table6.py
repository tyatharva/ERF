"""table6.py: Table 4 of the paper (marker T6), the same-model test (c404/truth.npz, from c404/truth.py score): cases in which all runs are there."""
import numpy as np; q=np.load('c404/truth.npz'); W={k:v[:,0].mean() for k,v in zip(q['keys'],q['byhour'])}; NM=dict(np.load('c404/final.npz')['names']); S=('davies_h1','strong_h1','wall_h1','slow_h1','davies_h3','strong_h3'); row=lambda *a:print('| '+' | '.join(a)+' |')
print('Table 6. Wind error when ERF provides both the driving data and the reference, m/s\n'); H=['Case','Gentle zone','Strong zone','Specified','Characteristic','Gentle zone, 3-hourly','Strong zone, 3-hourly','Range of the schemes','Interval, gentle zone']; row(*H); print('|'+'---|'*len(H))
for c in NM:
    if all('%s %s'%(c,s) in W for s in S): e=[W['%s %s'%(c,s)] for s in S]; row(NM[c],*['%.3f'%x for x in e+[max(e[:4])-min(e[:4]),e[4]-e[0]]])
