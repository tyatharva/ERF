"""wallcol.py: where August's Davies rains hundreds of mm at the wall, and whether NSCBC's lead with the buoyancy fixed holds hour by hour and away from the walls."""
import sys; sys.argv=['x']; exec(open('figs/rain_maps.py').read().split("for w in sys.argv[1:]:")[0]); L=np.load
R={'Aug Davies':H+'run_M_davies','Aug NSCBC':H+'run_M_nscbc','fixed Davies':'aug/run_davies','fixed NSCBC':'aug/run_nscbc','port Davies':'run_A6_davies_aug','port NSCBC':'run_A6_nscbc_aug','port wall, all fixes':'run_RN_morr','WRF':None}
i=np.arange(96); D=np.minimum.reduce(np.meshgrid(np.minimum(i,95-i),np.minimum(i,95-i))); c=lambda a,b,m:np.corrcoef(a[m],b[m])[0,1]
for n,r in R.items():
    o=[]; 
    for a,b in ((0,1),(1,2),(0,3)):
        try: m=L(H+'refs/ocean_mrms_h%d_h%d.npy'%(a,b)); x=rain(r,b,a) if r else L(H+'refs/ocean_d02_h%d_h%d.npy'%(a,b))
        except (AssertionError,FileNotFoundError) as e: o.append('  -  '); continue
        o.append('h%d-%d: '%(a,b)+' '.join('%+.3f/%.2f'%(c(x,m,D>=e),x[D>=e].mean()/m[D>=e].mean()) for e in (10,20,30)))
    s='' if not r else ' | cells over 50 mm: %d, at '%(x>50).sum()+str([tuple(int(v) for v in q) for q in np.argwhere(x>50)[:5]])
    rk=lambda a:a.argsort().argsort().astype(float); print('%-22s %s | rank match 10+: %+.3f%s'%(n,' | '.join(o),np.corrcoef(rk(x[D>=10]),rk(m[D>=10]))[0,1],s))
