"""Where the water goes: ERF (96 cells, 3 km) and WRF d02 (1.5 km, averaged onto the same cells), interior 76 x 76, hours 1 2 3.  Column vapour, cloud, ice, rain; updraughts;
rain by intensity; and rain made per column of water."""
import numpy as np,yt,os,sys; yt.set_log_level(50); import netCDF4 as nc; from scipy.spatial import cKDTree
f=nc.Dataset(os.path.expanduser('~/ERF/wrfout_d02_2020-12-28_00_00_00')); la,lo=f['XLAT'][0].filled(),f['XLONG'][0].filled()
b=np.fromfile('frames_dry/3d/ERF_IC_2020_12_28_00_00.bin','<f4',2*238*142+380,offset=16).astype('f8'); L=b[:2*33796].reshape(2,142,238); xs,ys=np.split(b[2*33796:],[238]); from scipy.interpolate import RegularGridInterpolator as RI
i=np.arange(10,86); xc=-417e3+3e3*(i+.5); yc=-117e3+3e3*(i+.5); P=np.stack(np.meshgrid(xc,yc,indexing='ij'),-1)[...,::-1]; lat,lon=[RI((ys,xs),l)(P) for l in L]; k=np.cos(np.radians(34.)); _,I=cKDTree(np.c_[la.ravel(),lo.ravel()*k]).query(np.c_[lat.ravel(),lon.ravel()*k],k=4); J,Ii=np.unravel_index(I,la.shape); s=np.s_[J.min():J.max()+1,Ii.min():Ii.max()+1]; J-=J.min(); Ii-=Ii.min()
G=lambda a:a[...,J,Ii].mean(-1).reshape(a.shape[:-2]+(76,76)); V=lambda n,t:np.asarray(f[n][(t,Ellipsis)+s]).astype('f8')
def wrf(t):
    m=V('MU',t)+V('MUB',t); dp=m*np.abs(np.asarray(f['DNW'][0]).astype('f8'))[:,None,None]/9.81; q={n:V(v,t) for n,v in (('qv','QVAPOR'),('qc','QCLOUD'),('qr','QRAIN'),('qi','QICE'),('qs','QSNOW'),('qg','QGRAUP'))}; ph=(V('PH',t)+V('PHB',t))/9.81; w=V('W',t); zc=.5*(ph[1:]+ph[:-1])
    o={n:G((a*dp).sum(0)) for n,a in q.items()}; W=G(.5*(w[1:]+w[:-1])); Z=G(zc); o['w3']=np.array([[np.interp(3000.,Z[:,a,c],W[:,a,c]) for c in range(76)] for a in range(76)]); o['rain']=G(V('RAINNC',t)); o['p']=G(V('PSFC',t)); return o
import glob
def near(R,h): t=lambda p:float((lambda q:q[2+int(q[1])+1])(open(p+'/Header').read().split('\n'))); p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(t(p)-3600*h)); assert abs(t(p)-3600*h)<5,(R,h); return p
def erf(R,h):
    d=yt.load(near(R,h)); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda n:np.asarray(g[('boxlib',n)]).astype('f8')[10:86,10:86]; z=A('z_phys')[0,0]; e=np.r_[0,.5*(z[1:]+z[:-1]),19002.6]; m=A('density')*np.diff(e); o={k_:(A(n)*m).sum(2) for k_,n in (('qv','qv'),('qc','qc'),('qr','qrain'),('qi','qi'),('qs','qsnow'),('qg','qgraup'))}; o['w3']=A('z_velocity')[...,np.abs(z-3000).argmin()]; o['rain']=A('precip_accum')[...,0]; return o
M={'WRF d02':[wrf(t) for t in range(4)]}
for a in sys.argv[1:]: n,R=a.split('='); M[n]=[erf(R,h) for h in range(4)]
mm=np.load(os.path.expanduser('~/ERF/refs/ocean_mrms_h0_h3.npy'))[10:86,10:86]; ok=np.isfinite(mm)
print('mean kg/m2 (mm) at hours 0 1 2 3\n%-10s %-24s %-20s %-20s %-20s %-20s %-20s'%('','vapour','cloud','rain','ice+snow','graupel','rain fallen since 0 h'))
for n,o in M.items(): F=lambda *k_:' '.join('%5.2f'%sum(o[h][q].mean() for q in k_) for h in range(4)); print('%-10s'%n,F('qv'),'|',F('qc'),'|',F('qr'),'|',F('qi','qs'),'|',F('qg'),'|',' '.join('%5.2f'%(o[h]['rain']-o[0]['rain']).mean() for h in (1,2,3)))
print('rain 0-3 h by intensity: share of area above 0.1 1 2 5 10 15 mm; 50 90 99% values; share of the total from the wettest tenth')
q=lambda r:' '.join('%4.0f%%'%(100*(r>t).mean()) for t in (.1,1,2,5,10,15))+' | '+' '.join('%5.1f'%v for v in np.percentile(r,(50,90,99)))+' | %.0f%%'%(100*np.sort(r.ravel())[-r.size//10:].sum()/r.sum())
for n,o in M.items(): print('%-10s'%n,q((o[3]['rain']-o[0]['rain'])[ok]))
print('%-10s'%'MRMS',q(mm[ok])); print('w at 3 km, h1-3: share above 0.5 1 2 4 m/s; rms')
for n,o in M.items(): w=np.array([o[h]['w3'] for h in (1,2,3)]); print('%-10s'%n,' '.join('%5.1f%%'%(100*(w>t).mean()) for t in (.5,1,2,4)),'%.2f'%w.std())
