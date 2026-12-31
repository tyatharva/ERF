"""First 64 s: change of theta, qv, density and w in the model against advection by its own winds (per hour), by height; and near the walls."""
import numpy as np
exec(open('theory/force.py').read().split("F0,F1=")[0].split('"""',2)[2].replace("t/ab_wall_only/plt00000","t/pg_off/plt00000").replace("t/ab_wall_only/plt00100","t/pg_off/plt00100"))
H=3600; adv=lambda m,q:-H*(m['x_velocity']*np.gradient(q,3e3,axis=0)+m['y_velocity']*np.gradient(q,3e3,axis=1)+m['z_velocity']*np.gradient(q,z,axis=2))
print('%6s | theta K/h: change mean, rms; adv rms; slope corr; left mean, rms | qv g/kg/h: same | w rms start, 64 s'%'z')
for zt in (12,40,100,300,800,1500,3000,5500,8000,10000,12000,14000,16000,18000,18900):
    k=np.abs(z-zt).argmin(); o=[]
    for n,s in (('theta',1),('qv',1e3)):
        X=.5*(adv(a,a[n])+adv(b,b[n]))[...,k][B]*s; Y=((b[n]-a[n])[...,k]*H/T*s)[B]; L=Y-X; o.append('%+6.2f %5.2f; %5.2f; %+5.2f %5.2f; %+6.2f %5.2f'%(Y.mean(),Y.std(),X.std(),(X*Y).sum()/(X*X).sum(),np.corrcoef(X.ravel(),Y.ravel())[0,1],L.mean(),L.std()))
    print('%6.0f | %s | %s | %.3f %.3f'%(z[k],*o,*[np.sqrt((m['z_velocity'][...,k][B]**2).mean()) for m in (a,b)]))
print('cells from the W and S walls 0-5: theta left over K/h (rms along wall)')
for zt in (1500,5500,12000):
    k=np.abs(z-zt).argmin(); L=((b['theta']-a['theta'])*H/T-.5*(adv(a,a['theta'])+adv(b,b['theta'])))[...,k]; print('  %5.0f m W'%z[k],' '.join('%5.1f'%np.sqrt((L[i]**2).mean()) for i in range(6)),'| S',' '.join('%5.1f'%np.sqrt((L[:,i]**2).mean()) for i in range(6)))
