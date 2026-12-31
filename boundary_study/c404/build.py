"""build.py <day, 2020_12_28> <hours|fill>: driving files for ERF on CONUS404's own columns, from c404/raw (fetch.py).  Column i of CONUS404 is at x = (i-118+.5) d, row j at y = (j-438+.5) d, d = 4037 m (4 km over its map factor there, 0.9908).
hours: c404/<day>/hours, each hour, on ERF's own 64 levels: theta, qv, water, wind linear in height, log p linear, density DRY = p/(Rd T (1+qv Rv/Rd)).  fill: h1, h3 = a file every 5 min from every hour, and from hours 0 3 6 9 12 only; weather moved with one velocity (move_frames.py)."""
import sys,os,shutil,numpy as np; from multiprocessing import Pool; from scipy.ndimage import distance_transform_edt as edt
sys.path.insert(0,'c404'); from cases import BYDAY; day,job=sys.argv[1:3]; _,JC,IC,D,TF=BYDAY[day]; I0,I1,J0,J1=IC-64,IC+59,JC-62,JC+59; x=(np.arange(I0,I1+1)-IC+.5)*D; y=(np.arange(J0,J1+1)-JC+.5)*D; R=1.0625; zn=25*(R**np.arange(65)-1)/(R-1); zc=.5*(zn[1:]+zn[:-1]); z=np.r_[0,zc,zn[-1]+200,zn[-1]+1500]; nx,ny,nz=len(x),len(y),len(z)
RD,CP,RV=287.,1004.5,461.505; B='c404/%s/'%day; N=lambda d,h,m=0:B+'%s/ERF_IC_%s_%02d_%02d.bin'%(d,day,h,m); I=os.path.expanduser('~/ERF/c404_invariant/')
def hour(h):
    d=np.load('c404/raw/%s_%02d.npz'%(day,h)); g={k:d[k].astype('f8') for k in d.files}; Zc=.5*(g['Z'][1:]+g['Z'][:-1]); la,lo=[np.load(I+k)[J0:J1+1,I0:I1+1] for k in ('XLAT.npy','XLONG.npy')]
    S={'th':g['TK']*(1e5/g['P'])**(RD/CP),'lp':np.log(g['P']),'u':.5*(g['U'][...,1:]+g['U'][...,:-1]),'v':.5*(g['V'][:,1:]+g['V'][:,:-1]),'w':.5*(g['W'][1:]+g['W'][:-1]) if 'W' in g else 0*Zc,'qv':g['QVAPOR'],'qc':g['QCLOUD'],'qr':g['QRAIN'],'qi':g['QICE'],'qs':g['QSNOW'],'qg':g['QGRAUP']}
    k=np.clip((Zc[None]<z[:,None,None,None]).sum(1)-1,0,48); t=lambda a,q:np.take_along_axis(a,q,0); a=(z[:,None,None]-t(Zc,k))/(t(Zc,k+1)-t(Zc,k)); c=np.clip(a,0,1); O={n:(1-(a if n=='lp' else c))*t(s,k)+(a if n=='lp' else c)*t(s,k+1) for n,s in S.items()}
    p=np.exp(O['lp']); rho=p/(RD*O['th']*(p/1e5)**(RD/CP)*(1+O['qv']*RV/RD))
    with open(N('hours',h),'wb') as o: np.array([nx,ny,nz,11],'<i4').tofile(o); [np.asarray(q,'<f4').tofile(o) for q in (la,lo,x,y,z,rho)+tuple(O[n] for n in ('u','v','w','th','qv','qc','qr','qi','qs','qg'))]
    sst=np.where((g['SST'][0]>271)&(g['SST'][0]<305),g['SST'][0],g['TSK'][0]) if g['SST'].ndim==3 else np.where((g['SST']>271)&(g['SST']<305),g['SST'],g['TSK']); lm=np.load(I+'LANDMASK.npy')[J0:J1+1,I0:I1+1]>.5; sst=sst[tuple(edt(lm,return_distances=False,return_indices=True))]; zero=0*sst
    with open(N('sfchours',h),'wb') as o: np.array([nx,ny,1,5],'<i4').tofile(o); [np.asarray(q,'<f4').tofile(o) for q in (x,y,[0.],sst,zero,zero,zero,zero)]
    return '%02d rho %.4f p at 0 m %.1f hPa wind %.1f sst %.1f..%.1f land %d'%(h,rho.mean(),p[0].mean()/100,np.hypot(O['u'],O['v']).mean(),sst.min(),sst.max(),lm.sum())
def tools():
    sys.argv=['x','x','x','x','1','0','5']; e={}; exec(open('tools/move_frames.py').read().split("if __name__=='__main__':")[0],e); e['X']=e['Y']=(-32*D,32*D); return e
def gap(a):
    h,n=a; e=tools(); A,C=e['frame'](N('hours',h)),e['frame'](N('hours',h+n)); u,v,r=e['velocity'](A,C,3600.*n); d='h%d'%n
    for m in range(0,60*n,5):
        raw=A[0].copy()
        if m: raw[A[1]:]=e['between'](A,C,m/(60*n),3600.*n,u,v).ravel()
        raw.tofile(N(d,h+m//60,m%60))
        if n==1: a_,b_=[np.fromfile(N('sfchours',q),'<f4') for q in (h,h+1)]; s=a_.copy(); q=4+nx+ny+1; s[q:]=(1-m/60)*a_[q:]+m/60*b_[q:]; s.tofile(N('sfc',h,m))
    return n,h,int(u),int(v),round(float(r),2)
if __name__=='__main__':
    H=sorted(int(f[11:13]) for f in os.listdir('c404/raw') if f.startswith(day) and f.endswith('.npz') and 'tmp' not in f)
    if job=='hours':
        [os.makedirs(B+d,exist_ok=True) for d in ('hours','sfchours')]
        with Pool(6) as P: [print(s) for s in P.map(hour,H)]
        for n,k in (('64',32),('96',48)):
            X=(np.arange(-k-2,k+3))*D
            with open('c404/terrain_%s%s.txt'%(n,TF),'w') as o: o.write('%d\n%d\n'%(len(X),len(X))); o.write('\n'.join('%f'%v for v in np.r_[X,X])+'\n'+'0.000000\n'*len(X)**2)
        print('model top %.3f m, levels at'%zn[-1],zc[:3].round(1),zc[-2:].round(0))
    else:
        assert H==list(range(13)),H; [os.makedirs(B+d,exist_ok=False) for d in ('h1','h3','sfc')]
        with Pool(8) as P: R_=P.map(gap,[(h,3) for h in (0,3,6,9)]+[(h,1) for h in range(12)],chunksize=1)
        for d in ('h1','h3'): [shutil.copy(N('hours',12),N(d,12,m)) for m in (0,5)]
        [shutil.copy(N('sfchours',12),N('sfc',12,m)) for m in (0,5)]
        for n in (1,3): print('every %d h, moves at (u, v, mismatch left):'%n,[(h,u,v,r) for q,h,u,v,r in R_ if q==n]); print('  files',len(os.listdir(B+'h%d'%n)))
