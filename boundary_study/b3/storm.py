"""storm.py: the 01:00 file of the December truth with a storm in the middle of the small box that the driving files do not know of.  Warm by 2 K at 5 km, shape exp(-(r/12 km)^2) sin(pi (z-1 km)/8 km),
1 to 9 km, relative humidity kept, pressure kept.  Written with 8 cells added all round, so that the 128-cell and the 48-cell run start from the same file: b3/storm/{plain,storm}.bin"""
import numpy as np
raw=np.fromfile('b3/frames/ERF_IC_2020_12_28_01_00.bin','<f4'); nx,ny,nz,nd=map(int,raw[:4].view('<i4')); k=nx*ny; G=8
lat,lon=raw[4:4+k].reshape(ny,nx),raw[4+k:4+2*k].reshape(ny,nx); x,y,z=np.split(raw[4+2*k:4+2*k+nx+ny+nz].astype('f8'),[nx,nx+ny]); F=raw[4+2*k+nx+ny+nz:].reshape(nd,nz,ny,nx).astype('f8')
lin=lambda a:np.pad(a.astype('f8'),G,mode='reflect',reflect_type='odd'); ext=lambda a:np.r_[a[0]-3e3*np.arange(G,0,-1),a,a[-1]+3e3*np.arange(1,G+1)]
def write(n,F):
    with open('b3/storm/%s.bin'%n,'wb') as o: np.array([nx+2*G,ny+2*G,nz,nd],'<i4').tofile(o); [np.asarray(v,'<f4').tofile(o) for v in (lin(lat),lin(lon),ext(x),ext(y),z)]; np.pad(F,((0,0),(0,0),(G,G),(G,G)),mode='edge').astype('<f4').tofile(o)
write('plain',F)
r2=((x+273e3)**2)[None]+((y-27e3)**2)[:,None]; a=2*np.where((z>1e3)&(z<9e3),np.sin(np.pi*(z-1e3)/8e3),0)[:,None,None]*np.exp(-r2/12e3**2)[None]
K=287/1004.5; e=461.505/287; r,th,q=F[0],F[4],F[5]; p=1e5*(287*r*th*(1+e*q)/1e5)**(1/(1-K)); T=th*(p/1e5)**K; T2=(th+a)*(p/1e5)**K
es=lambda T:611.2*np.exp(17.67*(T-273.15)/(T-29.65)); q2=q*es(T2)/es(T); S=F.copy(); S[4]=th+a; S[5]=q2; S[0]=r*th*(1+e*q)/((th+a)*(1+e*q2)); write('storm',S)
w=np.gradient(z)[:,None,None]; h=(r*1004.5*(T2-T)*w).sum(0); print('warmest +%.2f K; heat as rain: middle %.1f mm, mean of the 48-cell box %.3f mm; vapour added %.3f mm; qv at 5 km up by at most %.2f g/kg'%(a.max(),h.max()/2.5e6,h.sum()/2.5e6/2304,((q2-q)*r*w).sum()/2304,1e3*(q2-q).max()))
