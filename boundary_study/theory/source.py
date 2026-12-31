"""source.py: is the rain in the wrong place already in the CONUS404 files we start from?  Rain water near 500 m to the power 1.14 (a stand-in for rain rate) at 0, 1, 2, 3 h against radar's rain of the hour around it; the same from our runs.
And CONUS404's own 6 h rain over Domain A against radar, beside the nested WRF run."""
import os,glob,numpy as np,yt; yt.set_log_level(50); from scipy.interpolate import RegularGridInterpolator as RI; from scipy.ndimage import gaussian_filter as gf
H=os.path.expanduser('~/ERF/refs/'); L=lambda n:np.load(H+n+'.npy'); m1,m2,m3=L('ocean_mrms_h0_h1'),L('ocean_mrms_h0_h2'),L('ocean_mrms_h0_h3'); O={0:m1,1:m2/2,2:(m3-m1)/2,3:m3-m2}; s=np.s_[10:-10,10:-10]; c=lambda a,b:np.corrcoef(a[s].ravel(),b[s].ravel())[0,1]
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
X=-417e3+3e3*(np.arange(96)+.5); Y=-117e3+3e3*(np.arange(96)+.5)
def files(h): a=np.fromfile('frames_dry/3d/ERF_IC_2020_12_28_%02d_00.bin'%h,'<f4',offset=16).astype('f8'); k=238*142; x,y,z,F=a[2*k:2*k+238],a[2*k+238:2*k+380],a[2*k+380:2*k+426],a[2*k+426:].reshape(11,46,142,238); j=np.abs(z-500).argmin(); return RI((y,x),F[0,j]*F[7,j])(np.stack(np.meshgrid(X,Y,indexing='ij')[::-1],-1))
def run(R,h):
    p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-3600*h)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); z=np.asarray(g[('boxlib','z_phys')])[5,5]; j=np.abs(z-500).argmin(); return np.asarray(g[('boxlib','density')]).astype('f8')[...,j]*np.asarray(g[('boxlib','qrain')]).astype('f8')[...,j]
band=lambda a:gf(a,4)-gf(a,10); print('match with radar (all scales / bands of 24-60 km) at hour 0 1 2 3')
for n,f in (('CONUS404 files',files),('new Davies tuned',lambda h:run('run_96_davies_fl',h)),('new plain wall',lambda h:run('run_RN_morr',h))):
    r=[np.maximum(f(h)*1e3,0)**1.14 for h in range(4)]; print('  %-18s %s | mean %s'%(n,'  '.join('%.2f/%+.2f'%(c(r[h],O[h]),c(band(r[h]),band(O[h]))) for h in range(4)),' '.join('%.2f'%(r[h][s].mean()/r[0][s].mean()) for h in range(4))))
a=run('run_96_davies_fl',3); b=files(3); print('  our rain water at 3 h against the files\' own at 3 h: match %.2f, bands %.2f'%(c(a,b),c(band(a),band(b))))
M,W,C=[L('domA_%s_h0_h6'%n) for n in ('mrms','d02','c404precip')]; k=np.isfinite(M)&np.isfinite(W)&np.isfinite(C); i,j=np.indices(M.shape); k&=np.minimum.reduce([i,j,M.shape[0]-1-i,M.shape[1]-1-j])>=10; west=k&(i<80)
for t,q in (('Domain A, 6 h',k),('its western, ocean part',west)): f=lambda a:'match %.2f amount %.2f'%(np.corrcoef(a[q],M[q])[0,1],a[q].mean()/M[q].mean()); g=lambda a:np.corrcoef(band(np.nan_to_num(a))[q],band(np.nan_to_num(M))[q])[0,1]; print('%-26s CONUS404 %s, bands %+.2f | nested WRF %s, bands %+.2f'%(t,f(C),g(C),f(W),g(W)))
