"""stiff2.py: the pressure hole a relaxation zone needs to let a wind du faster than the files' through: dp = rho du W / (3 tau) for a zone W wide with weight ((x-x0)/W)^2.
Predicted from the wind just inside the zone against measured at the wall column, east wall, lower half, wind: mass mean of the column to 16 km; pressure: first km; 1 h."""
import glob,numpy as np,yt; yt.set_log_level(50); from scipy.interpolate import RegularGridInterpolator as RI
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def files(d): a=np.fromfile(d+'/3d/ERF_IC_2020_12_28_01_00.bin','<f4',offset=16).astype('f8'); k=238*142; return a[2*k:2*k+238],a[2*k+238:2*k+380],a[2*k+380:2*k+426],a[2*k+426:].reshape(11,46,142,238)
D={k:files(k) for k in ('frames11','frames_dry')}
print('%-28s | wind above files just inside | hole predicted | hole measured, hPa'%'run')
for n,R,f,W,tau in (('August Davies, 10 c 7.5 s','aug/run_davies','frames11',10,7.5),('new code, same 10 c 7.5 s','run_A6_davies_aug','frames11',10,7.5),('new code, tuned 5 c 90 s','run_96_davies_fl','frames_dry',5,90.),('August NSCBC, no zone','aug/run_nscbcmass','frames11',0,1.)):
    p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-3600)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8'); x,y,z,F=D[f]
    u,P,r,zp=A('x_velocity'),A('pressure'),A('density')*(1+A('qv')),A('z_phys')[48,48]; X=-417e3+3e3*(np.arange(96)+.5); Y=-117e3+3e3*(np.arange(96)+.5); K=np.where((zp>40)&(zp<16000))[0]; Q=np.stack(np.meshgrid(zp[K],Y,X,indexing='ij'),-1); U=RI((z,y,x),F[1])(Q).transpose(2,1,0)
    v=(1+1.608*F[5])/((1+.608*F[5]) if f=='frames11' else 1); P0=np.exp(RI((z,y,x),np.log(1e5*(287*F[0]*F[4]*v/1e5)**1.4))(Q)).transpose(2,1,0); s=slice(5,41); i=95-W-1 if W else 85; m=r[90][s][:,K]*np.gradient(zp)[K]; du=((u[i][:,K]-U[i])[s]*m).sum()/m.sum(); L=zp[K]<1000; q=(P[...,K]-P0)[:,s][...,L].mean((1,2)); rho=r[90][s][:,K][:,L].mean()
    print('%-28s | %+5.2f m/s                   | %6.1f         | %6.1f'%(n,du,-rho*du*W*3e3/(3*tau)/100,(q[95]-q[i])/100))
