"""Where the disturbance aloft starts and what it looks like: theta departure from the driving data and w, by height and hour, at the centre;
its horizontal scale; and the stratification."""
import numpy as np,yt; yt.set_log_level(50)
exec(open('theory/centre_error_ab.py').read().split("fr=[frame")[0].split('"""',2)[2])
def full(r,p):
    d=yt.load(r+'/'+p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return {n:np.asarray(g[('boxlib',n)]).astype('f8') for n in ('x_velocity','y_velocity','z_velocity','theta','z_phys','pressure')}
z=full('run_AB_wall_only','plt00000')['z_phys'][48,48]; Q=np.stack(np.meshgrid(z,yc,xc,indexing='ij'),-1); fr=[frame(F%h) for h in range(4)]; T=[RI((f[2],f[1],f[0]),f[3][4])(Q).transpose(2,1,0) for f in fr]
K=[np.abs(z-t).argmin() for t in (3000,6000,8000,10000,11000,12000,13000,14000,15000,16000,17000,18000,18700)]
R={}
for r,nm in (('run_AB_wall_only','wall_only'),('run_A6_davies_aug','davies_aug')):
    for h,p in enumerate(ST,1): R[nm,h]=full(r,p)
a=full('run_AB_wall_only','plt00000'); th=a['theta'].mean((0,1)); N2=9.81*np.gradient(np.log(th),z); U=np.hypot(a['x_velocity'].mean((0,1)),a['y_velocity'].mean((0,1)))
print('driving levels above 9 km:',np.round(fr[0][2][fr[0][2]>9000]).astype(int)); print('%7s %6s %6s | %-24s | %-24s | %-24s | %-24s'%('z','wind','N*100','wall_only dtheta 1,2,3h','davies dtheta','wall_only w rms 1,2,3h','davies w rms'))
for k in K:
    f=lambda nm,h:np.sqrt(((R[nm,h]['theta'][...,k]-T[h][...,k])[C]**2).mean()); g=lambda nm,h:np.sqrt((R[nm,h]['z_velocity'][...,k][C]**2).mean())
    print('%7.0f %6.1f %6.2f | '%(z[k],U[k],100*np.sqrt(max(N2[k],0)))+' | '.join(' '.join('%7.2f'%q(nm,h) for h in (1,2,3)) for q in (f,g) for nm in ('wall_only','davies_aug')))
print('share of theta variance at 14 km by wavelength (whole level, 2 h):')
k=np.abs(z-14000).argmin()
for nm in ('wall_only','davies_aug'):
    e=R[nm,2]['theta'][...,k]-T[2][...,k]; w=np.hanning(96); P=np.abs(np.fft.fft2((e-e.mean())*np.outer(w,w)))**2; kx=np.fft.fftfreq(96,3.); kk=np.hypot(*np.meshgrid(kx,kx)); L=1/np.maximum(kk,1e-9)
    print('  %-10s'%nm,' '.join('%s km %.0f%%'%(n,100*P[(L>=a)&(L<b)].sum()/P[kk>0].sum()) for n,a,b in (('<9',0,9),('9-18',9,18),('18-36',18,36),('36-72',36,72),('72-144',72,144),('>144',144,1e6))),'| largest |dtheta| %.0f K; min dtheta/dz over the level %.1f K/km'%(np.abs(e).max(),1e3*(np.gradient(R[nm,2]['theta'],z,axis=2)[...,k]).min()))
