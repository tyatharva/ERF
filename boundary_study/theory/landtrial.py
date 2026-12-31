"""Land trial: lowest-cell temperature over land and sea against the driving data's ground, largest winds, and how much the first 10 min change things, with and without the files' ground."""
import sys,glob,numpy as np,yt; yt.set_log_level(50); from scipy.interpolate import RegularGridInterpolator as RI
a=np.fromfile('frames_land_sfc/ERF_IC_2020_12_28_00_00.bin','<f4'); x,y=a[4:242].astype('f8'),a[242:384].astype('f8'); f=a[385:].reshape(5,142,238).astype('f8')
for n in sys.argv[1:]:
    ps=sorted(glob.glob('t/%s/plt?????'%n)); o=[]
    for p in (ps[0],ps[-1]):
        d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8'); N=A('temp').shape; lo=[float(e) for e in d.domain_left_edge[:2]]; X,Y=[l+3e3*(np.arange(k)+.5) for l,k in zip(lo,N)]; Q=np.stack(np.meshgrid(Y,X,indexing='ij'),-1); T0,m=[RI((y,x),f[c])(Q).T for c in (0,4)]; m=m>.5
        w=np.abs(A('z_velocity')); U=np.hypot(A('x_velocity'),A('y_velocity')); q=A('qv')[...,0]*1e3; o.append((float(d.current_time),A('temp')[...,0],w,U,q))
    (t0,a0,_,_,q0),(t1,a1,w,U,q1)=o; k=np.unravel_index(w.argmax(),w.shape)
    print('%-10s %4.0f s | first cell minus ground, land: start %+.2f end %+.2f K | first cell change land %+.2f K %+.2f g/kg, sea %+.2f K | max w %.1f m/s at cell %s, max wind %.0f, near-surface wind land %.1f sea %.1f'%(n,t1,(a0-T0)[m].mean(),(a1-T0)[m].mean(),(a1-a0)[m].mean(),(q1-q0)[m].mean(),(a1-a0)[~m].mean(),w.max(),tuple(int(v) for v in k),U.max(),U[...,0][m].mean(),U[...,0][~m].mean()))
