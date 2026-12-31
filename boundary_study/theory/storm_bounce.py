"""storm_bounce.py: is the late error of storm_score.py a storm that bounced in the small box, or something the small box cannot know?  Size of the storm's trace (run with - run without), its match with the known answer,
and the part of the trace that is one number per level (whole-box waves)."""
import sys; exec(open('theory/storm_score.py').read().split("if __name__=='__main__':")[0])
if __name__=='__main__':
    R=['run_st_big_storm','run_st_big_plain']+[r for v in S.values() for r in v]; J=[(r,3600*h) for r in R for h in H]
    with Pool(8) as P: D=dict(zip(J,P.map(at,J,chunksize=1)))
    z=D['run_st_big_storm',3600]['z_phys'][0,0]; K=z<1e4; w=np.gradient(z)[K]; w/=w.sum(); i=np.arange(48); Q=np.minimum.reduce(np.meshgrid(np.minimum(i,47-i),np.minimum(i,47-i))); ms={'middle':Q>=10,'outer':Q<10}
    d=lambda a,b,h:None if D[a,3600*h] is None or D[b,3600*h] is None else np.stack([D[a,3600*h][v][...,K]-D[b,3600*h][v][...,K] for v in V[:2]])
    ip=lambda x,y,m:((x*y)[:,m]*w).sum(-1).mean(1).sum(); n=lambda x,m:np.sqrt(ip(x,x,m))
    A={h:d('run_st_big_storm','run_st_big_plain',h) for h in H}
    for k,m in ms.items():
        print('%s cells, hours %s'%(k,' '.join('%5g'%h for h in H))); u={h:A[h][:,m].mean(1)[:,None,None] for h in H}
        print('  %-22s size m/s %s | share that is one value per level %s'%('known answer',' '.join('%5.2f'%n(A[h],m) for h in H),' '.join('%3.0f%%'%(100*np.sqrt((u[h]**2*w).sum())/n(A[h],m)) for h in H)))
        for s,(a,b) in S.items():
            E={h:d(a,b,h) for h in H}
            if any(e is None for e in E.values()): continue
            print('  %-22s size m/s %s | match with it %s'%(s,' '.join('%5.2f'%n(E[h],m) for h in H),' '.join('%5.2f'%(ip(E[h],A[h],m)/n(E[h],m)/n(A[h],m)) for h in H)))
