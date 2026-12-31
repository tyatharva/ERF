"""storm_score.py: the storm the driving files do not know of (b3/storm.py).  What the storm did = run with it minus run without it.  Known answer: the same difference in the 128-cell pair.
Error of each scheme's difference, by hour, middle 28 x 28 and outer 10 cells, wind in m/s and in % of what the storm did there; theta; rain of the storm."""
import sys,glob,os,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50)
V=('x_velocity','y_velocity','theta','pressure','precip_accum','z_phys'); H=(.5,1,1.5,2,2.5,3)
S={'plain wall (old)':('run_st_wall_storm','run_b3_wall_only'),'plain wall 9.4 s':('run_st_wall_fl_storm','run_st_wall_fl_plain'),'Davies 5 cells 90 s':('run_st_davies_tuned_storm','run_b3_davies_tuned'),'Davies 10 cells 7.5 s':('run_st_davies_aug_storm','run_b3_davies_aug'),
 'NSCBC characteristic':('run_st_char_storm','run_b3_nscbc_char'),'NSCBC by modes + zone':('run_st_hybrid_storm','run_b3_nscbc_hybrid'),'NSCBC by modes':('run_st_modal_storm','run_b3_nscbc_modal'),'NSCBC wind-aware':('run_wm_a_storm','run_wm_a_perfect')}
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def at(a):
    R,t=a; P=glob.glob(R+'/plt?????'); 
    if not P: return None
    p=min(P,key=lambda p:abs(time(p)-t)); 
    if abs(time(p)-t)>5: return None
    d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); a={v:np.asarray(g[('boxlib',v)]).astype('f8') for v in V}
    if a['theta'].shape[0]==128: a={v:q[32:80,31:79] for v,q in a.items()}
    return a
if __name__=='__main__':
    R=['run_st_big_storm','run_st_big_plain']+[r for v in S.values() for r in v]+['run_st_wall_plain']; J=[(r,3600*h) for r in R for h in H]
    with Pool(8) as P: D=dict(zip(J,P.map(at,J,chunksize=1)))
    d=lambda a,b,h:None if D[a,3600*h] is None or D[b,3600*h] is None else {v:D[a,3600*h][v]-D[b,3600*h][v] for v in V}
    z=D['run_st_big_storm',3600]['z_phys'][0,0]; K=z<1e4; w=np.gradient(z)[K]; w/=w.sum(); i=np.arange(48); Q=np.minimum.reduce(np.meshgrid(np.minimum(i,47-i),np.minimum(i,47-i))); mid,out=Q>=10,Q<10
    rms=lambda q,m:np.sqrt(((q[...,K]**2)[m]*w).sum(-1).mean()); W=lambda e,m:np.hypot(rms(e['x_velocity'],m),rms(e['y_velocity'],m))
    same=d('run_st_wall_plain','run_b3_wall_only',3); print('check, plain wall without the storm, new start file against last night: wind %.4f m/s'%W(same,Q>=0) if same else 'no check yet')
    A={h:d('run_st_big_storm','run_st_big_plain',h) for h in H}; print('what the storm did, known answer: '+' | '.join('%.1f h middle %.2f outer %.2f m/s'%(h,W(A[h],mid),W(A[h],out)) for h in H))
    print('%-22s | wind error of the storm, middle, %% at %s h | outer cells, %% | theta middle %%, 1 2 3 h | rain of the storm 3 h: match, error mm (its rms %.2f)'%('scheme',' '.join('%g'%h for h in H),np.sqrt((A[3]['precip_accum'][...,0][mid]**2).mean())))
    for n,(a,b) in S.items():
        E={h:d(a,b,h) for h in H}
        if any(e is None for e in E.values()): print('%-22s | not finished'%n); continue
        X={h:{v:E[h][v]-A[h][v] for v in V} for h in H}; r=[q['precip_accum'][...,0][mid] for q in (E[3],A[3])]
        print('%-22s | %s | %s | %s | %.2f, %.2f'%(n,' '.join('%4.0f'%(100*W(X[h],mid)/W(A[h],mid)) for h in H),' '.join('%4.0f'%(100*W(X[h],out)/W(A[h],out)) for h in H),' '.join('%4.0f'%(100*rms(X[h]['theta'],mid)/rms(A[h]['theta'],mid)) for h in (1,2,3)),np.corrcoef(*r)[0,1],np.sqrt(((r[0]-r[1])**2).mean())))
