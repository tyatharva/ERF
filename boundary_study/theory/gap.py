"""gap.py: is a gap in rain match against radar larger than the luck of where the rain bands fell?  96 cells, 0-3 h, 10+ cells in.  Blocks of 36 km drawn again with replacement (4000 times), the same blocks for both runs."""
import sys; sys.argv=['x']; exec(open('figs/rain_maps.py').read().split("for w in sys.argv[1:]:")[0]); M=np.load(H+'refs/ocean_mrms_h0_h3.npy')[10:-10,10:-10]; g=np.random.default_rng(0); B=12; n=M.shape[0]
P={'August runs as they were':(H+'run_M_nscbc',H+'run_M_davies'),'August runs, buoyancy fixed':('aug/run_nscbc','aug/run_davies'),'same settings, new code':('run_A6_nscbc_aug','run_A6_davies_aug')}
s=[(a,b) for a in range(0,n-B+1) for b in range(0,n-B+1)]; k=round((n/B)**2)
def boot(x,y,N=4000):
    o=[]
    for _ in range(N):
        q=[s[i] for i in g.integers(len(s),size=k)]; c=lambda a:np.concatenate([a[i:i+B,j:j+B].ravel() for i,j in q]); m=c(M); o.append(np.corrcoef(c(x),m)[0,1]-np.corrcoef(c(y),m)[0,1])
    return np.array(o)
for t,(a,b) in P.items():
    x,y=[rain(r,3)[10:-10,10:-10] for r in (a,b)]; d=np.corrcoef(x.ravel(),M.ravel())[0,1]-np.corrcoef(y.ravel(),M.ravel())[0,1]; o=boot(x,y); print('%-30s NSCBC minus Davies %+.3f, 90%% range %+.2f to %+.2f, NSCBC ahead in %.0f%% of draws'%(t,d,*np.quantile(o,(.05,.95)),100*(o>0).mean()))
