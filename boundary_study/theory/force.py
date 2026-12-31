"""First 64 s: the wind change the model made against the forces of its own starting state (pressure push, rotation, advection), cell by cell;
and the size of the unbalanced force in the model's start and in the source data itself, by scale.  m/s per hour, outer 3 cells left out."""
import numpy as np
exec(open('theory/balance.py').read().split("M=[run(p)")[0].split('"""',2)[2]); R=''
from scipy.ndimage import gaussian_filter as gf
a=run('t/ab_wall_only/plt00000'); b=run('t/ab_wall_only/plt00100'); T=63.626; z=a['z_phys'][48,48]; f0=2*7.292e-5*np.sin(np.radians(34.1)); fh=2*7.292e-5*np.cos(np.radians(34.1)); B=np.s_[3:93,3:93]
F0,F1=[frame('frames_dry/3d/ERF_IC_2020_12_28_0%d_00.bin'%h) for h in (0,1)]; Q=np.stack(np.meshgrid(z,yc,xc,indexing='ij'),-1)
def net(p,rt,u,v,w):
    adv=lambda q:-(u*np.gradient(q,3e3,axis=0)+v*np.gradient(q,3e3,axis=1)+w*np.gradient(q,z,axis=2)); return [3600*(-np.gradient(p,3e3,axis=0)/rt+f0*v+adv(u)),3600*(-np.gradient(p,3e3,axis=1)/rt-f0*u+adv(v))]
N=net(a['pressure'],a['density']*(1+a['qv']),a['x_velocity'],a['y_velocity'],a['z_velocity']); C=[(b[n]-a[n])*3600/T for n in ('x_velocity','y_velocity')]
m=np.fromfile('frames11/3d/ERF_IC_2020_12_28_00_00.bin','<f4',offset=16).astype('f8'); x,y,zf,D,_=F0; Dm=m[2*238*142+238+142+46:].reshape(11,46,142,238); ps=1e5*(287*Dm[0]*Dm[4]*(1+.608*Dm[5])/1e5)**(1/(1-287/1004.5))
I=lambda f,q=Q:RI((zf,y,x),f)(q).transpose(2,1,0); lp=np.exp(I(np.log(ps))); S=net(lp,I(Dm[0]),I(D[1]),I(D[2]),I(D[3])); dt=[I(F1[3][c])-I(F0[3][c]) for c in (1,2)]
r=lambda q:np.sqrt((q[B]**2).mean()); g=lambda q:gf(q,3,mode='nearest')
print('%6s | %-44s | %-34s | %-30s | %s'%('z','x,y: slope, corr of model change on its forces','rms force left, model start: all, >25 km','source data: all, >25 km','real change in 1 h rms'))
for zt in (100,500,1500,3000,5500,8000,10000,12000,14000,16000,18000):
    k=np.abs(z-zt).argmin(); o=[]
    for i in (0,1): X,Y=N[i][...,k][B].ravel(),C[i][...,k][B].ravel(); o+=[(X*Y).sum()/(X*X).sum(),np.corrcoef(X,Y)[0,1]]
    h=lambda q,fn=lambda t:t:np.hypot(r(fn(q[0][...,k])),r(fn(q[1][...,k])))
    print('%6.0f | %+5.2f %5.2f, %+5.2f %5.2f %20s | %6.1f %6.1f %20s | %6.1f %6.1f | %5.1f'%(z[k],*o,'',h(N),h(N,g),'',h(S),h(S,g),h(dt)))
