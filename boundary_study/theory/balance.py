"""Forces on the air at each height, domain means (outer 10 cells left out).  Pressure push against rotation at the start; and how the mean
wind and theta then depart from the driving data."""
import numpy as np,yt; yt.set_log_level(50)
from scipy.interpolate import RegularGridInterpolator as RI
i=np.arange(96); xc=-417e3+3e3*(i+.5); yc=-117e3+3e3*(i+.5); B=np.s_[10:86,10:86]; R='run_AB_wall_only/'
def frame(q):
    h=np.fromfile(q,'<i4',4); a=np.fromfile(q,'<f4',offset=16).astype('f8'); nx,ny,nz,nd=map(int,h); k=nx*ny; x,y,z=np.split(a[2*k:2*k+nx+ny+nz],[nx,nx+ny]); return x,y,z,a[2*k+nx+ny+nz:].reshape(nd,nz,ny,nx),a[:k].reshape(ny,nx)
def run(p):
    d=yt.load(R+p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return {n:np.asarray(g[('boxlib',n)]).astype('f8') for n in ('x_velocity','y_velocity','z_velocity','theta','qv','pressure','density','z_phys')}
M=[run(p) for p in ('plt00000','plt04816','plt09616','plt14416')]; z=M[0]['z_phys'][48,48]; F=[frame('frames_dry/3d/ERF_IC_2020_12_28_0%d_00.bin'%h) for h in range(4)]; Q=np.stack(np.meshgrid(z,yc,xc,indexing='ij'),-1)
D=[{n:RI((f[2],f[1],f[0]),f[3][c])(Q).transpose(2,1,0) for n,c in (('x_velocity',1),('y_velocity',2),('theta',4))} for f in F]; lat=F[0][4].mean(); f0=2*7.292e-5*np.sin(np.radians(lat)); print('mean latitude in files %.2f, f %.2e'%(lat,f0))
K=[np.abs(z-t).argmin() for t in (100,1500,3000,5500,8000,10000,12000,14000,16000,18000)]; m=M[0]; rt=m['density']*(1+m['qv'])
gx,gy=[-np.gradient(m['pressure'],3e3,axis=a)/rt for a in (0,1)]; u,v=m['x_velocity'],m['y_velocity']
print('%6s | %-37s | %-34s | %s'%('z','x: push, rotation, net (m/s per h)','y: push, rotation, net','driving wind change in 1st h: x, y | model minus driving, mean u,v at 1 h; 3 h | theta mean 1h 3h'))
for k in K:
    a=lambda q:q[...,k][B].mean()*3600; o=lambda n,h:(M[h][n]-D[h][n])[...,k][B].mean()
    adv=lambda w:-(u*np.gradient(w,3e3,axis=0)+v*np.gradient(w,3e3,axis=1)+m['z_velocity']*np.gradient(w,z,axis=2))
    print('%6.0f | %+7.1f %+7.1f adv %+6.1f net %+6.1f | %+7.1f %+7.1f adv %+6.1f net %+6.1f | %+5.1f %+5.1f | %+5.1f %+5.1f ; %+5.1f %+5.1f | %+5.2f %+5.2f'%(z[k],a(gx),a(f0*v),a(adv(u)),a(gx+f0*v+adv(u)),a(gy),a(-f0*u),a(adv(v)),a(gy-f0*u+adv(v)),*[(D[1][n]-D[0][n])[...,k][B].mean() for n in ('x_velocity','y_velocity')],o('x_velocity',1),o('y_velocity',1),o('x_velocity',3),o('y_velocity',3),o('theta',1),o('theta',3)))
