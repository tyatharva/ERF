"""Is the theta error aloft a standing wave pattern that the model lets drift downwind?  And what pressure error does it make below?"""
import numpy as np
exec(open('theory/top.py').read().split("K=[np.abs")[0].split('"""',2)[2])
from scipy.ndimage import shift as sh
fz=fr[0][2]; W=[RI((f[2],f[1],f[0]),f[3][3])(Q).transpose(2,1,0) for f in fr]; U=[RI((f[2],f[1],f[0]),f[3][1])(Q).transpose(2,1,0) for f in fr]; V=[RI((f[2],f[1],f[0]),f[3][2])(Q).transpose(2,1,0) for f in fr]
M={h:full('run_B1_wall_only',p) for h,p in enumerate(['plt00000']+ST)}
B=np.s_[10:86,10:86]; r=lambda a,b:np.corrcoef(a[B].ravel(),b[B].ravel())[0,1]; s=lambda a:np.sqrt((a[B]**2).mean())
print('%6s %9s %9s | %-31s | %-39s | %s'%('z','theta std','change1h','model 1h like: start, driving 1h','start moved by the wind; share explained','w rms: driving, needed to hold pattern, model 0h, 1h | corr(driving, needed)'))
for zt in (6000,9000,11000,12500,14000,16000,18000):
    k=np.abs(z-zt).argmin(); t0,t1,m1=T[0][...,k],T[1][...,k],M[1]['theta'][...,k]; a=lambda x:x-x[B].mean(); u,v=U[0][...,k][B].mean(),V[0][...,k][B].mean()
    d=sh(t0,(u*3.6/3,v*3.6/3),order=1,cval=np.nan); ok=np.isfinite(d); ok[:10]=ok[-10:]=ok[:,:10]=ok[:,-10:]=False; cd=np.corrcoef(d[ok],m1[ok])[0,1] if ok.sum()>300 else np.nan; cs=np.corrcoef(t1[ok],m1[ok])[0,1] if ok.sum()>300 else np.nan
    tz=np.gradient(T[1],z,axis=2)[...,k]; tx,ty=np.gradient(T[1][...,k],3000.); tt=(T[2][...,k]-T[0][...,k])/7200; wn=-(U[1][...,k]*tx+V[1][...,k]*ty+tt)/tz
    zw=lambda q:.5*(q['z_velocity'][...,k]+0*q['z_velocity'][...,k]) 
    print('%6.0f %9.2f %9.2f | corr %.2f, %.2f %14s | corr %.2f (driving on same cells %.2f) %6s | %.3f %.3f %.3f %.3f | %.2f'%(z[k],s(a(t0)),s(t1-t0),r(t0,m1),r(t1,m1),'',cd,cs,'',2*0+s(W[1][...,k]),s(wn),.5*2*np.sqrt((M[0]['z_velocity'][...,k][B]**2).mean()),np.sqrt((M[1]['z_velocity'][...,k][B]**2).mean()),r(W[1][...,k],wn)))
print('pressure departure from hydrostatic weight of the theta error above 10 km, Pa rms at 10 km, hours 1,2,3:',end=' ')
for h in (1,2,3):
    rho=M[h]['pressure']/(287*M[h]['theta']*(M[h]['pressure']/1e5)**.2857); q=9.81*rho*(M[h]['theta']-T[h])/M[h]['theta']*(z>10000); p=(q*np.gradient(z)).sum(2); print('%.0f'%p[B].std(),end='  ')
pf=[(f[3][0]*287*f[3][4]) for f in fr]; print()
