"""west_noise.py <run>...: western boundary, Carolina summer: largest departure of the outermost column's wind across the boundary from the driving data below 2 km, its row and level, and how rough it is along the boundary (rms difference of neighbours / rms), every output time.  The specified scheme beside it for scale."""
import sys,glob,os,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50); sys.path[:0]=['c404','score']; RR=sys.argv[1:]; sys.argv=sys.argv[:1]; import score as S
def one(p):
    t=S.time(p)/3600; h=min(int(t),11); a,z=S.frame('e6','hours',h); b,_=S.frame('e6','hours',h+1); w=t-h; d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); u=np.asarray(g[('boxlib','x_velocity')])[0].astype('f8'); K=z<2000; q=(u-((1-w)*a[0]+w*b[0])[0])[:,K]; j,k=np.unravel_index(np.abs(q).argmax(),q.shape); r=q[:,k]
    return t,q[j,k],j,k,np.sqrt((np.diff(r)**2).mean())/np.sqrt((r**2).mean())
if __name__=='__main__':
    with Pool(6) as P:
        for R in RR:
            L=sorted(glob.glob(R+'/plt?????'),key=S.time)[1:]; print('%-26s'%R,' '.join('%.2fh:%+.1f(r%d,l%d,%.1f)'%x for x in P.map(one,L)) if L else 'no output yet')
