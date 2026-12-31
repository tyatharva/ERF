"""wallnoise.py: grid-scale noise in the wind across each wall: rms of the second difference along the wall, lowest 30 levels, outermost cell, over the same 10 cells in.  A smooth wall gives about 1.
Usage: tools/py.sh theory/wallnoise.py run_a run_b ...   One line per run: the largest ratio of the hours for each wall, its hour, the noise itself, and the mean wind into the domain at that wall and hour."""
import sys,os,glob,numpy as np,yt; from concurrent.futures import ProcessPoolExecutor; yt.set_log_level(50)
def one(p):
    h=open(p+'/Header').read().split('\n'); s=float(h[2+int(h[1])+1]); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); u,v=[np.asarray(g[('boxlib',k)]).astype('f8')[...,:30] for k in ('x_velocity','y_velocity')]
    r=lambda a:np.sqrt(((2*a[3:-3]-a[2:-4]-a[4:-2])**2).mean()); o=[]
    for a,sg in ((u,1),(u[::-1],-1),(v.transpose(1,0,2),1),(v.transpose(1,0,2)[::-1],-1)): o.append((r(a[0])/r(a[10]),r(a[0]),sg*a[0].mean(),np.abs(a[0]-a[2]).max()))
    return s/3600,o
if __name__=='__main__':
    R=sys.argv[1:]; J=[(r,p) for r in R for p in sorted(glob.glob(r+'/plt?????'))]
    with ProcessPoolExecutor(8) as e: O=list(e.map(one,[p for _,p in J]))
    print('%-22s'%'run'+''.join('%-36s'%w for w in ('west','east','south','north'))); print('%-22s'%''+4*('%-36s'%'ratio  at h  noise  wind in  jump'))
    for r in R:
        x=[(h,o) for (q,_),(h,o) in zip(J,O) if q==r and h>.5]
        if x: print('%-22s'%r.replace('run_c4_','')+''.join('%-36s'%('%5.1f %5.0f %6.2f %7.1f %6.1f'%(lambda b:(b[1][w][0],b[0],b[1][w][1],b[1][w][2],b[1][w][3]))(max(x,key=lambda b:b[1][w][0]))) for w in range(4)))
