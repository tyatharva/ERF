"""truth_hours.py: same-model test by hour, and the part of the wind error against CONUS404 that is left when one model drives and scores (Section 3.6)."""
import numpy as np
q=np.load('c404/truth.npz'); X=dict(zip(q['keys'],q['byhour'])); f=np.load('c404/final.npz'); W=dict(zip(f['keys'],f['byhour']))
for k in X: print('%-14s'%k,X[k][:,0].round(2),'mean %.3f'%X[k][:,0].mean())
for c in 'djg':
    for s in ('davies','strong','wall','slow'):
        for h in ('h1','h3'):
            a,b='%s %s_%s'%(c,s,h),'%s %s_%s'%(c,s,h)
            if a in X and b in W: print(a,'here %.3f, against CONUS404 %.3f, ratio %.2f, square %.2f'%(X[a][:,0].mean(),W[b][:,0].mean(),X[a][:,0].mean()/W[b][:,0].mean(),(X[a][:,0]**2).mean()/(W[b][:,0]**2).mean()))
