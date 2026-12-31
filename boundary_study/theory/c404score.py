"""c404score.py: CONUS404's OWN rain over the ocean box against radar, by hour, beside WRF d02, HRRR and us (December, 96 cells, 10+ in): is the error of place in the driving model or in ours?  Rain sums, not the rain-water stand-in of source.py."""
import sys,os; sys.path.insert(0,'score'); from precip import *; from scipy.ndimage import gaussian_filter as gf; from multiprocessing import Pool
L=lambda n,a,b:np.load(os.path.expanduser('~/ERF/refs/ocean_%s_h%d_h%d.npy'%(n,a,b))); M=inner((96,96),10); W=[(0,1),(1,2),(2,3),(0,3)]
def ref(n): h1,h2,h3=L(n,0,1),L(n,0,2),L(n,0,3); return {(0,1):h1,(1,2):h2-h1,(2,3):h3-h2,(0,3):h3}
def run(r): c=[rain(r,h) for h in (1,2,3)]; return {(0,1):c[0],(1,2):c[1]-c[0],(2,3):c[2]-c[1],(0,3):c[2]}
R={'us, Davies tuned':'run_96_davies_fl','us, plain wall':'run_96_wall_fl','us, NSCBC grav-wave':'run_96_hybrid','us, NSCBC wind-aware':'run_96_wm','August NSCBC':'aug/run_nscbcmass'}; R={k:v for k,v in R.items() if os.path.exists(v) and len(glob.glob(v+'/plt?????'))>=5}
if __name__=='__main__':
    O=ref('mrms'); a=[np.load('c404rain/h%d_h%d.npy'%(h,h+1)) for h in range(3)]; C={(0,1):a[0],(1,2):a[1],(2,3):a[2],(0,3):sum(a)}; X={'CONUS404 itself':C,'WRF d02':ref('d02'),'HRRR':{(0,3):np.load(os.path.expanduser('~/ERF/refs/ocean_hrrr_h0_h3.npy'))}}
    with Pool(5) as P: X.update(zip(R,P.map(run,R.values())))
    c=lambda a,b:np.corrcoef(a[M],b[M])[0,1]; band=lambda a:gf(a,4)-gf(a,10); big=lambda a:gf(a,10); g=lambda x,f,w:'%+5.2f'%f(x[w],O[w]) if w in x else '  -  '
    print('%-21s| match h1 h2 h3 0-3      | bands 24-60 km, same    | above 60 km | amount h1 h2 h3 0-3   | CSI ETS FSS27 at 5 mm | match with CONUS404 rain 0-3, bands'%'against radar')
    for n,x in X.items():
        T=table(x[0,3],O[0,3],5.,M); print('%-21s| %s | %s | %+.2f       | %s | %.2f %.2f %.2f        | %+.2f %+.2f'%(n,' '.join(g(x,c,w) for w in W),' '.join(g(x,lambda p,q:c(band(p),band(q)),w) for w in W),c(big(x[0,3]),big(O[0,3])),' '.join('%5.2f'%(x[w][M].mean()/O[w][M].mean()) if w in x else '  -  ' for w in W),T['CSI'],T['ETS'],fss(x[0,3],O[0,3],5.,9,M),c(x[0,3],C[0,3]),c(band(x[0,3]),band(C[0,3]))))
    y=lambda a,b,n=2000:np.quantile([np.corrcoef(a.ravel()[i],O[0,3].ravel()[i])[0,1]-np.corrcoef(b.ravel()[i],O[0,3].ravel()[i])[0,1] for i in blocks((96,96),M,12,n)],[.05,.95])
    print('90%% range of the gap in match, 0-3 h: us (Davies) less CONUS404 %+.2f to %+.2f; WRF less CONUS404 %+.2f to %+.2f; HRRR less CONUS404 %+.2f to %+.2f'%(*y(X['us, Davies tuned'][0,3],C[0,3]),*y(X['WRF d02'][0,3],C[0,3]),*y(X['HRRR'][0,3],C[0,3])))
