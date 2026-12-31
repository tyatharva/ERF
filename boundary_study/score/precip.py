"""precip.py: rain scores that say what they measure.  Forecast and reference on the same 3 km cells, rain summed over the window.
At a threshold t (mm), over the scored cells: a = both have it, b = forecast only, c = reference only, d = neither.
  CSI  critical success index a/(a+b+c): share of all cells with the event in either field where both have it. 0 to 1.
  ETS  equitable threat score (a-r)/(a+b+c-r), r = (a+b)(a+c)/N: CSI less the hits luck alone would give. -1/3 to 1, 0 = luck.
  FB   frequency bias (a+b)/(a+c): 1 = the event covers the right area. CSI and ETS favour a forecast that rains too widely a little; read them beside FB.
  FSS  fractions skill score (Roberts and Lean 2008): 1 - <(Pf-Po)^2>/(<Pf^2>+<Po^2>), P = share of cells with the event in a square of n cells. Forgives displacement up to about n.
       'useful' from 0.5 + f/2, f = share of the scored cells with the event in the reference.
  FSSp the same with each field cut at its OWN quantile, so that both cover the same area: place alone, amount removed.
Neighbourhoods reach over the edge of the scored cells into the rest of the field, not beyond the field (there the nearest value is taken, as in fss_heatmap.py)."""
import glob,os,numpy as np
from scipy.ndimage import uniform_filter
THR=(1.,2.5,5.,7.5,10.); NB=(1,3,5,9,15,25); PCT=(50,75,90,95)
def table(f,o,t,M):
    F,O=f[M]>=t,o[M]>=t; a=(F&O).sum(); b=(F&~O).sum(); c=(~F&O).sum(); N=M.sum(); r=(a+b)*(a+c)/N; nan=np.nan
    return dict(CSI=a/(a+b+c) if a+b+c else nan,ETS=(a-r)/(a+b+c-r) if a+b+c-r else nan,FB=(a+b)/(a+c) if a+c else nan)
def fss_b(F,O,n,M):
    p,q=[uniform_filter(x.astype('f8'),n,mode='nearest')[M] for x in (F,O)]; d=(p*p).mean()+(q*q).mean(); return 1-((p-q)**2).mean()/d if d else np.nan
def fss(f,o,t,n,M): return fss_b(f>=t,o>=t,n,M)
def fssp(f,o,p,n,M):
    c=lambda x:x>np.percentile(x[M],p); return fss_b(c(f),c(o),n,M)
def useful(o,t,M): return .5+.5*(o[M]>=t).mean()
def blocks(shape,M,B,N,seed=0):
    """N draws of B x B blocks, whole blocks of scored cells, for ranges on a difference: lists of cell indices."""
    g=np.random.default_rng(seed); I=np.argwhere(M); lo,hi=I.min(0),I.max(0)+1; k=max(1,round(M.sum()/B**2)); L=[]
    for _ in range(N):
        s=[(g.integers(lo[0],hi[0]-B+1),g.integers(lo[1],hi[1]-B+1)) for _ in range(k)]; L.append(np.concatenate([(np.arange(a,a+B)[:,None]*shape[1]+np.arange(b,b+B)[None]).ravel() for a,b in s]))
    return L
def diff_range(f,g,o,t,n,M,B=12,N=1000):
    """90% range of FSS(f)-FSS(g) under redrawing of blocks; the fractions are made once on the whole field."""
    P=[uniform_filter((x>=t).astype('f8'),n,mode='nearest').ravel() for x in (f,g,o)]; s=lambda p,q:1-((p-q)**2).mean()/max((p*p).mean()+(q*q).mean(),1e-12)
    D=np.array([s(P[0][i],P[2][i])-s(P[1][i],P[2][i]) for i in blocks(o.shape,M,B,N)]); return np.quantile(D,.05),np.quantile(D,.95),(D>0).mean()
def inner(shape,w): i,j=np.indices(shape); return np.minimum.reduce([i,j,shape[0]-1-i,shape[1]-1-j])>=w
def rain(R,h1,h0=0,box=None):
    import yt; yt.set_log_level(50)
    def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
    P=glob.glob(R+'/plt?????'); o=[]
    for q in (h0,h1):
        p=min(P,key=lambda p:abs(time(p)-3600*q)); assert abs(time(p)-3600*q)<60,(R,q); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); n='precip_accum' if ('boxlib','precip_accum') in d.field_list else 'rain_accum'; a=np.asarray(g[('boxlib',n)])[...,0].astype('f8')
        if box is not None: i,j=[int(round((b-float(e))/3e3)) for b,e in zip(box[:2],d.domain_left_edge[:2])]; a=a[i:i+box[2],j:j+box[2]]
        o.append(a)
    r=np.maximum(o[1]-o[0],0); assert np.isfinite(r).all(),R; return r
if __name__=='__main__':   # controls: what must come out whatever the data
    g=np.random.default_rng(1); from scipy.ndimage import gaussian_filter as G
    o=np.maximum(G(g.normal(size=(96,96)),4)*60,0); M=inner(o.shape,10); s=np.roll(o,5,0)
    assert all(abs(v-1)<1e-12 for t in (1.,5.) for v in (table(o,o,t,M)['CSI'],table(o,o,t,M)['ETS'],table(o,o,t,M)['FB'],fss(o,o,t,5,M)))
    z=g.permutation(o.ravel()).reshape(o.shape); e=table(z,o,2.5,M)['ETS']; assert abs(e)<.03,e                     # luck alone: ETS near 0
    F=[fss(s,o,5.,n,M) for n in NB]; assert F[0]<F[2]<F[5]<=1,F                                                     # 15 km shift: forgiven as the square grows
    assert abs(fssp(3*o+0,o,90,5,M)-1)<1e-12 and fss(3*o,o,5.,5,M)<1                                                # amount alone wrong: FSSp does not see it, FSS does
    c=np.zeros((96,96)); c[40:50,40:50]=9; k=np.roll(c,5,1); T=table(k,c,5.,M); assert abs(T['CSI']-50/150)<1e-12       # by hand: 50 hits, 50 false, 50 missed
    print('controls passed: perfect = 1, shuffled ETS %.3f, CSI by hand 0.333, FSS for a 15 km shift %s'%(e,' '.join('%.2f'%v for v in F)))
