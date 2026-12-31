"""Why NSCBC led in August.  The two August runs (old code) and the same two set-ups on the new code, 96 cells, hour 1 2 3: departure from the driving files they were given (moist-density
frames11, 10+ cells in), rain by distance from the walls, w at the walls, column water, cloud and mean pressure error."""
import sys,glob,os,numpy as np,yt; yt.set_log_level(50); from scipy.interpolate import RegularGridInterpolator as RI
H=os.path.expanduser('~/'); RUN={'Aug Davies':H+'ERF/run_M_davies','Aug NSCBC':H+'ERF/run_M_nscbc','fixed Davies':'aug/run_davies','fixed NSCBC':'aug/run_nscbc','plugged NSCBC':'aug/run_nscbcmass'}
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def fr(h): a=np.fromfile('frames11/3d/ERF_IC_2020_12_28_0%d_00.bin'%h,'<f4',offset=16).astype('f8'); k=238*142; return a[2*k:2*k+238],a[2*k+238:2*k+380],a[2*k+380:2*k+426],a[2*k+426:].reshape(11,46,142,238)
mm,d2=[np.load(H+'ERF/refs/ocean_%s_h0_h3.npy'%n) for n in ('mrms','d02')]; i=np.arange(96); D=np.minimum.reduce(np.broadcast_arrays(i[:,None],i[None],95-i[:,None],95-i[None])); G={h:fr(h) for h in (0,1,2,3)}; O={}
for n,R in RUN.items():
    P=sorted(glob.glob(R+'/plt?????'),key=time); flds=[f[1] for f in yt.load(P[0]).field_list]; rn='precip_accum' if 'precip_accum' in flds else 'rain_accum'; ac=[]
    for h in range(4):
        p=min(P,key=lambda q:abs(time(q)-3600*h)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8'); ac.append(A(rn)[...,0]); z=A('z_phys')[48,48]; x=-417e3+3e3*(i+.5); y=-117e3+3e3*(i+.5); Q=np.stack(np.meshgrid(z,y,x,indexing='ij'),-1); F=G[h][3]; I=lambda f:RI((G[h][2],G[h][1],G[h][0]),f)(Q).transpose(2,1,0)
        if h==0: print(n,'fields:',' '.join(sorted(flds))[:200]); 
        rho=A('density'); th=A('theta'); q=A('qv'); w=A('z_velocity'); pr=1e5*(287*rho*th*(1+1.608*q)/1e5)**1.4; pd=1e5*(287*F[0]*F[4]*(1+1.608*F[5])/(1+.608*F[5])/1e5)**1.4; s=np.s_[10:-10,10:-10]; dz=np.gradient(z); T=I(F[4]); U,V=I(F[1]),I(F[2]); e=[]
        for zt in (1500,5000,9000): k=np.abs(z-zt).argmin(); e.append('%.1f/%.1f/%+.1f'%(np.sqrt(((A('x_velocity')-U)[s][...,k]**2+(A('y_velocity')-V)[s][...,k]**2).mean()),np.sqrt(((th-T)[s][...,k]**2).mean()),(th-T)[s][...,k].mean()))
        k=np.abs(z-5000).argmin(); K=np.abs(z-1500).argmin(); lp=np.exp(I(np.log(pd)))
        print('  %-10s %d h | wind/theta rms/theta mean at 1.5 5 9 km: %s | w rms at 1.5 km: walls 0-4 %.2f, 5-14 %.2f, inside %.2f | vapour %.2f cloud %.3f ice+snow+graupel %.2f | p error 1.5 km %+.1f hPa'%(n,h,'  '.join(e),*[w[...,K][m].std() for m in (D<5,(D>=5)&(D<15),D>=15)],(q*rho*dz)[s].sum(-1).mean(),(A('qc')*rho*dz)[s].sum(-1).mean(),sum((A(v)*rho*dz)[s].sum(-1).mean() for v in ('qi','qsnow','qgraup') if v in flds),(pr-lp)[s][...,K].mean()/100))
    O[n]=ac[3]-ac[0]
print('rain 0-3 h, mm, by cells from the wall 0-1 2-4 5-9 10-19 20-29 30-47 | corr and bias 10+ cells in, then 15+, 20+')
M=[(D>=a)&(D<b) for a,b in ((0,2),(2,5),(5,10),(10,20),(20,30),(30,48))]
for n,r in list(O.items())+[('WRF d02',d2),('MRMS',mm)]: print('  %-10s '%n+' '.join('%5.2f'%r[m].mean() for m in M)+' | '+'  '.join('%+.3f %.2f'%(np.corrcoef(r[D>=e],mm[D>=e])[0,1],r[D>=e].mean()/mm[D>=e].mean()) for e in (10,15,20)))
print('rain patterns: correlation between runs, 10+ cells in'); N=list(O)
for a in N: print('  %-10s '%a+' '.join('%+.2f'%np.corrcoef(O[a][D>=10],O[b][D>=10])[0,1] for b in N))
