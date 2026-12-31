"""pick7.py <case 1..7> | list: the seven evaluation cases.  RULE, written before any date was drawn (2026-12-30, 20:56): four sea areas not used so far; January-February and July-August in the first three, the fourth in one of the two, by the generator.  For each case in turn a list of
dates is drawn (generator seed 2026; years 2001 to 2020, any day of the season), 00 to 12 UTC.  The first date whose CONUS404 rain (PREC_ACC_NC, hours 1 to 12) averages 1 mm or more over the 64 x 64 domain is taken.  Nothing else is looked at.
Added 2026-12-30, 21:15 (author's idea; one case taken by then, five other dates read): ERA5's rain (c404/era5.py, 5 points, hours 1 to 12) is looked at first, and a date with under 0.3 mm there is passed over as dry without asking the slow server.  Order of the dates and the 1 mm of CONUS404 are unchanged.  A date that cannot be read in 4 tries is passed over, and said so."""
import sys,os,time,datetime as dt,numpy as np; sys.path.insert(0,os.path.expanduser('~/ERF/Exec/CanonicalTests/ChannelIslands'))
A=(('Oregon',754,105,4052.),('west Gulf',147,782,3947.),('Carolina',378,1203,4022.),('New England',617,1283,4063.)); G=np.random.default_rng(2026); C=[(a,s) for a in A[:3] for s in ('winter','summer')]+[(A[3],('winter','summer')[G.integers(2)])]
def draw(s):
    o=[]
    while len(o)<150:
        y=int(G.integers(2001,2021)); d=dt.date(y,1,1)+dt.timedelta(int(G.integers(0,59))) if s=='winter' else dt.date(y,7,1)+dt.timedelta(int(G.integers(0,62)))
        if d not in o: o.append(d)
    return o
L=[draw(s) for _,s in C]
def rain(d,J,I):
    sys.path.insert(0,'c404'); from net import dods,BASE
    from concurrent.futures import ThreadPoolExecutor as T
    def one(h):
        f='c404/rain/%d_%d_%s_%02d.txt'%(J,I,d,h)                      # read once, kept
        if os.path.exists(f): return float(open(f).read())
        try: v=dods('%s/wy%d/%s/wrf2d_d01_%s_%02d%%3A00%%3A00.nc.dods?PREC_ACC_NC[0:1:0][%d:2:%d][%d:2:%d]'%(BASE,d.year,d.strftime('%Y%m'),d,h,J-32,J+31,I-32,I+31),(1,32,32)).mean(); open(f,'w').write('%.6f'%v); return float(v)
        except Exception: pass
        return np.nan
    with T(2) as P: return sum(P.map(one,range(1,13)))
if __name__=='__main__':
    if sys.argv[1]=='list':
        for n,((a,s),l) in enumerate(zip(C,L),1): print(n,a[0],s,'| first dates drawn:',*l[:4])
        sys.exit()
    n=int(sys.argv[1]); (a,s),l=C[n-1],L[n-1]
    z=np.load('c404/era5/%s.npz'%a[0].replace(' ','_')); t0=dt.datetime(2001,1,1); era=lambda d:float(np.nanmean(z['p'][:,(dt.datetime(d.year,d.month,d.day)-t0).days*24+1:][:,:12].sum(1)))
    for k,d in enumerate(l,1):
        if era(d)<.3: print(n,a[0],s,'try',k,d,'dry in ERA5 (%.2f mm), passed over'%era(d),flush=True); continue
        r=rain(d,a[1],a[2]); print(n,a[0],s,'try',k,d,'rain %.2f mm (ERA5 %.2f)'%(r,era(d)) if np.isfinite(r) else 'could not be read, passed over',flush=True)
        if r>=1: open('c404/e%d.txt'%n,'w').write('%s %d %d %.0f %s %s\n'%(d.strftime('%Y_%m_%d'),a[1],a[2],a[3],a[0].replace(' ','_'),s)); break
