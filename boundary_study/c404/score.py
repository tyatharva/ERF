"""score.py <day d|j> LABEL=RUN...: runs on CONUS404's own columns against CONUS404, every hour.  Wind (vector), theta: rms below 10 km, qv below 5 km, weighted by layer depth; middle = 10 or more cells from the walls, outer = the rest.
Rain against CONUS404's own (PREC_ACC_NC): 12 h, middle.  'file h3' = the 3-hourly driving files alone, moved between the hours, no model.  Writes c404/score_<day>.npz for the figures."""
import sys,glob,os,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50); sys.path.insert(0,'score'); import precip as P
sys.path.insert(0,'c404'); from cases import CASES; DAY={k:v[0] for k,v in CASES.items()}; V=('x_velocity','y_velocity','theta','qv'); F=(1,2,4,5); H=range(1,13)
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def frame(d,sub,h):
    a=np.fromfile('c404/%s/%s/ERF_IC_%s_%02d_00.bin'%(DAY[d],sub,DAY[d],h),'<f4'); nx,ny,nz,nd=map(int,a[:4].view('<i4')); o=4+2*nx*ny+nx+ny+nz; z=a[o-nz:o].astype('f8'); f=a[o:].reshape(nd,nz,ny,nx); return [f[q,1:65,30:94,32:96].transpose(2,1,0).astype('f8') for q in F],z[1:65]
def truth_rain(d): q=[np.load('c404/raw/%s_%02d.npz'%(DAY[d],h))['PREC_ACC_NC'].astype('f8') for h in H]; return np.array([(x[0] if x.ndim==3 else x)[30:94,32:96].T for x in q])
def run(a):
    R,h=a; p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-3600*h),default=None)
    if p is None or abs(time(p)-3600*h)>30: return None
    d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); q=[np.asarray(g[('boxlib',v)]).astype('f8') for v in V+('precip_accum',)]; k=(q[0].shape[0]-64)//2; return [x[k:k+64,k:k+64] for x in q[:4]],q[4][k:k+64,k:k+64,0]
i=np.arange(64); Q=np.minimum.reduce(np.meshgrid(np.minimum(i,63-i),np.minimum(i,63-i))); mid,out=Q>=10,Q<10
def err(q,t,z,w=True):
    dz=np.gradient(z) if w else np.ones(len(z)); K=dz*(z<1e4); K5=dz*(z<5e3); K/=K.sum(); K5/=K5.sum(); r=lambda n,m,k:((q[n]-t[n])[m]**2*k).sum(-1).mean()
    return [f(m) for m in (mid,out) for f in (lambda m:np.sqrt(r(0,m,K)+r(1,m,K)),lambda m:np.sqrt(r(2,m,K)),lambda m:1e3*np.sqrt(r(3,m,K5)))]
if __name__=='__main__':
    d=sys.argv[1]; J=[a.split('=') for a in sys.argv[2:]]; J=[(n,r) for n,r in J if glob.glob(r+'/plt?????')]
    with Pool(12) as Po: T=dict(zip(H,Po.starmap(frame,[(d,'hours',h) for h in H]))); B=dict(zip(H,Po.starmap(frame,[(d,'h3',h) for h in H]))); X=dict(zip([(n,h) for n,_ in J for h in H],Po.map(run,[(r,h) for _,r in J for h in H],chunksize=1)))
    z=T[1][1]; assert max(err(T[5][0],T[5][0],z))==0; E={('file h3',h):err(B[h][0],T[h][0],z) for h in H}
    for (n,h),x in X.items():
        if x is not None: E[n,h]=err(x[0],T[h][0],z)
    L=['file h3']+[n for n,_ in J]
    for c,t in ((0,'wind error, m/s, middle'),(3,'wind error, m/s, outer 10 cells'),(1,'theta error, K, middle'),(2,'qv error, g/kg, middle')):
        print('%-34s hour %s | mean 1-12'%(t,' '.join('%5d'%h for h in H)))
        for n in L: v=[E[n,h][c] if (n,h) in E else np.nan for h in H]; print('  %-37s %s | %.3f'%(n,' '.join('%5.2f'%q for q in v),np.nanmean(v) if n!='file h3' else np.nanmean([q for h,q in zip(H,v) if h%3]))+('' if np.isfinite(v).all() else ' *** mean of %d hours only: do not compare'%np.isfinite(v).sum()))
    O=truth_rain(d); O12=O.sum(0); M=mid; TH=(1.,2.5,5.,10.,20.); TH=[t for t in TH if (O12[M]>=t).mean()>.01]; print('rain, 12 h, middle: CONUS404 mean %.2f mm, share of cells at %s mm: %s'%(O12[M].mean(),' '.join('%g'%t for t in TH),' '.join('%.0f%%'%(100*(O12[M]>=t).mean()) for t in TH)))
    print('  %-16s match 0-3 3-6 6-9 9-12 | 0-12 | amount | %-30s | %-30s | FSS 28 km (7 cells)'%('','CSI','ETS')); S={}
    for n,_ in J:
        a={0:0*O12,**{h:X[n,h][1] for h in H if X.get((n,h)) is not None}}
        if 12 not in a: print('  %-16s not at 12 h yet'%n); continue
        c=lambda p,q:np.corrcoef(p[M],q[M])[0,1]; x=a[12]; W=[(a[k+3]-a[k],O[k:k+3].sum(0)) for k in (0,3,6,9)]; S[n]=x
        print('  %-16s %s | %.3f | %.2f | %-30s | %-30s | %s'%(n,' '.join('%.2f'%c(p,q) for p,q in W),c(x,O12),x[M].mean()/O12[M].mean(),' '.join('%.2f'%P.table(x,O12,t,M)['CSI'] for t in TH),' '.join('%.2f'%P.table(x,O12,t,M)['ETS'] for t in TH),' '.join('%.2f'%P.fss(x,O12,t,7,M) for t in TH)))
    np.savez('c404/score_%s.npz'%d,labels=L,E=np.array([[E.get((n,h),[np.nan]*6) for h in H] for n in L]),rain=np.array([O12]+[S[n] for n in S]),rain_labels=['CONUS404']+list(S))
