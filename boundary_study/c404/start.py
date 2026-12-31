"""start.py: the first output of the 64-cell trial runs against CONUS404 at the same cells, and the pressure and wind over the first 20 min."""
import sys; sys.argv=['x','d']; exec(open('c404/score.py').read().split("if __name__=='__main__':")[0]); T,z=frame('d','hours',0); T1,_=frame('d','hours',1); raw=np.load('c404/raw/2020_12_28_00.npz'); import yt
for m in ('davies','wind'):
    for p in sorted(glob.glob('t/c4_%s/plt?????'%m)):
        d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); a=lambda v:np.asarray(g[('boxlib',v)]).astype('f8'); q=[a(v) for v in V]; ps=a('pressure')[...,0].mean()/100; e=err(q,T,z)
        print('%-7s %5.0f s: against the 00 h file, wind %.3f m/s theta %.3f K qv %.3f g/kg (middle), %.3f %.3f %.3f (outer) | mean pressure at 12 m %.2f hPa | largest wind %.0f, w %.1f'%(m,time(p),*e[:3],*e[3:],ps,np.abs(q[0]).max(),np.abs(a('z_velocity')).max()))
Zc=.5*(raw['Z'][1:]+raw['Z'][:-1])[:, 30:94,32:96]; P0=raw['P'][:,30:94,32:96]; k=0; print('CONUS404 lowest level %.0f m, pressure there %.2f hPa; at 12.5 m about %.2f; change of the files 0 to 1 h: wind %.2f'%(Zc[0].mean(),P0[0].mean()/100,(P0[0]*np.exp(9.81*(Zc[0]-12.5)/(287*raw['TK'][0,30:94,32:96]))).mean()/100,err(T1,T,z)[0]))
