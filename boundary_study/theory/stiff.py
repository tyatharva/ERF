"""stiff.py: the hole at August Davies' east wall.  In a zone that pulls the wind to the files' value in a time tau, a lasting pressure gradient G only moves the wind by du = tau G / rho.
Test: wind off the files' (model minus file) against G/rho, cells 86-94, lower half, below 3 km, at 1 h. The slope is the tau the model behaves with, cell by cell."""
import glob,numpy as np,yt; yt.set_log_level(50); from scipy.interpolate import RegularGridInterpolator as RI
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
a=np.fromfile('frames11/3d/ERF_IC_2020_12_28_01_00.bin','<f4',offset=16).astype('f8'); k=238*142; x,y,z,F=a[2*k:2*k+238],a[2*k+238:2*k+380],a[2*k+380:2*k+426],a[2*k+426:].reshape(11,46,142,238)
for n,R in (('Davies','aug/run_davies'),('NSCBC','aug/run_nscbcmass')):
    p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-3600)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8')
    u,P,r,zp=A('x_velocity'),A('pressure'),A('density')*(1+A('qv')),A('z_phys')[48,48]; X=-417e3+3e3*(np.arange(96)+.5); Y=-117e3+3e3*(np.arange(96)+.5); K=np.where((zp>40)&(zp<3000))[0]; U=RI((z,y,x),F[1])(np.stack(np.meshgrid(zp[K],Y,X,indexing='ij'),-1)).transpose(2,1,0)
    P0=RI((z,y,x),np.log(1e5*(287*F[0]*F[4]*(1+1.608*F[5])/(1+.608*F[5])/1e5)**1.4))(np.stack(np.meshgrid(zp[K],Y,X,indexing='ij'),-1)).transpose(2,1,0); Q=P[...,K]-np.exp(P0)
    print(n,'cell: wind above the files m/s | extra push of pressure, m/s per s | time that fits'); s=slice(5,41)
    for i in (84,86,88,90,91,92,93,94): du=(u[i][:,K]-U[i])[s]; G=-((Q[i+1]-Q[i-1])/6e3/r[i][:,K])[s]; print('  %d %+6.2f | %+.4f | %s'%(i,du.mean(),G.mean(),'%.1f s'%(du.mean()/G.mean()) if abs(G.mean())>.003 else '-'))
