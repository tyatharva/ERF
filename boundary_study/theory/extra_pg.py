"""The part of the model's first wind change its forces do not explain, by height: mean, rms, and what it looks like."""
import numpy as np
src=open('theory/force_pg.py').read().split("F0,F1=")[0].split('"""',2)[2]; exec(src)
def terms(m):
    p,rt,u,v,w=m['pressure'],m['density']*(1+m['qv']),m['x_velocity'],m['y_velocity'],m['z_velocity']; h=3600
    return {'push':(-h*np.gradient(p,3e3,axis=0)/rt,-h*np.gradient(p,3e3,axis=1)/rt),'rot':(h*f0*v,-h*f0*u),'hadv':tuple(-h*(u*np.gradient(q,3e3,axis=0)+v*np.gradient(q,3e3,axis=1)) for q in (u,v)),'vadv':tuple(-h*w*np.gradient(q,z,axis=2) for q in (u,v))}
A=terms(a); E=terms(b); C=[(b[n]-a[n])*3600/T for n in ('x_velocity','y_velocity')]
print('mean pressure push x,y at start -> at 64 s; m/s per h. extra = model change - forces (average of start and 64 s)')
K=[np.abs(z-t).argmin() for t in (1500,3000,5500,6500,7200,8000,9000,10000,11000,12000,13000,14000,16000,18000)]
for k in K:
    X=[C[i]-sum(.5*(A[n][i]+E[n][i]) for n in A) for i in (0,1)]; c=lambda q,i:np.corrcoef(q[...,k][B].ravel(),X[i][...,k][B].ravel())[0,1]
    print('%6.0f | extra mean %+6.1f %+6.1f rms %5.1f %5.1f | push mean %+6.1f %+6.1f -> %+6.1f %+6.1f | corr of extra with'%(z[k],*[X[i][...,k][B].mean() for i in (0,1)],*[X[i][...,k][B].std() for i in (0,1)],*[A['push'][i][...,k][B].mean() for i in (0,1)],*[E['push'][i][...,k][B].mean() for i in (0,1)]),' '.join('%s %+.2f %+.2f'%(n,c(A[n][0],0),c(A[n][1],1)) for n in A))
k=K[5]
X=[C[i]-sum(.5*(A[n][i]+E[n][i]) for n in A) for i in (0,1)]
for i,nm in ((0,'x'),(1,'y')):
    for kk in (K[5],K[9]):
        print('extra %s at %.0f m, 12-cell blocks, north on top'%(nm,z[kk])); bl=X[i][...,kk].reshape(8,12,8,12).mean((1,3)); print('\n'.join('  '+' '.join('%+6.1f'%v for v in bl[:,j]) for j in range(7,-1,-1)))
dp=b['pressure']-a['pressure']; print('mean pressure change in 64 s, Pa, and its spread:',' '.join('%.0fkm %+.0f/%.0f'%(z[k]/1e3,dp[...,k][B].mean(),dp[...,k][B].std()) for k in K))
