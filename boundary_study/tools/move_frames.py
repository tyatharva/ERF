"""Driving files between the hours, with the weather moved along instead of faded (B).
  move_frames.py <hourly 3d dir> <hourly sfc dir> <out dir> <first hour> <last minute> <step, minutes> [--still] [--test]
For each hour, ONE velocity for all levels and fields: the one with which the two hourly files agree best when both are moved to
mid-time.  A file at a fraction s of the hour is (1-s) x file 1 moved forward by s + s x file 2 moved back by 1-s.  The hourly
files are copied unchanged.  Points that come from outside the hourly files take their edge.  Surface files are linear in time, as
in the model.  --dry: the files hold MOIST density, P/(Rd T (1+0.608 qv)) (conus404_to_bin.py), and ERF takes it as dry; write the
dry one, P/(Rd T (1+qv Rv/Rd)), in every file, the hourly ones included.
Also with --dry: the winds turned clockwise by twice our grid's convergence, which conus404_to_bin.py takes with the wrong sign; the density at
levels that repeat the source's lowest one (0 m over sea, all levels below ground over land) from the pressure above and the air's weight;
and the sea temperature nearest by in place of land skin temperature in the surface files.  Terrain, coast and the daily cycle do not move with the weather: meant for the ocean case.  --still: velocity zero.
The day in the file names: environment variable DAY, 2020_12_28 unless set."""
import sys,os,glob,shutil,numpy as np
from scipy.ndimage import shift as ndshift
from multiprocessing import Pool
D3,DS,OUT,H0,LAST,STEP=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]); still='--still' in sys.argv; dry='--dry' in sys.argv
X=(-417e3,-129e3); Y=(-117e3,171e3); DAY=os.environ.get('DAY','2020_12_28'); nm=lambda d,m:'%s/ERF_IC_%s_%02d_%02d.bin'%(d,DAY,m//60,m%60)
def frame(p):
    raw=np.fromfile(p,'<f4'); nx,ny,nz,nd=map(int,raw[:4].view('<i4')); o=4+2*nx*ny+nx+ny+nz; x,y,z=np.split(raw[4+2*nx*ny:o].astype('f8'),[nx,nx+ny]); f=raw[o:].reshape(nd,nz,ny,nx)
    if dry:
        q=f[5].astype('f8'); f[0]=f[0]*(1+.608*q)/(1+q*461.505/287); lon=raw[4+nx*ny:4+2*nx*ny].reshape(ny,nx).astype('f8')
        a=2*.5538*np.radians(-119.25-lon); u,v=f[1].astype('f8'),f[2].astype('f8'); f[1],f[2]=u*np.cos(a)+v*np.sin(a),v*np.cos(a)-u*np.sin(a)
        same=np.zeros(f[0].shape,bool); e=(f[4,1:]==f[4,:-1])&(f[5,1:]==f[5,:-1]); same[1:]|=e; same[:-1]|=e; same[0]=True
        th=f[4].astype('f8'); K=287/1004.5; v=1+q*461.505/287; pi=(287*f[0].astype('f8')*th*v/1e5)**(K/(1-K)); thr=th*v/(1+q)
        for k in range(nz-2,-1,-1): pi[k]=np.where(same[k],pi[k+1]+9.81*(z[k+1]-z[k])/(1004.5*.5*(thr[k]+thr[k+1])),pi[k])
        f[0]=np.where(same,1e5/(287*th*v)*pi**((1-K)/K),f[0])
    return raw,o,x,y,z,f
def sea(a):
    if dry:
        from scipy.ndimage import distance_transform_edt as edt
        f=a[4+238+142+1:].reshape(5,142,238); f[0]=f[0][tuple(edt(f[4]>.01,return_distances=False,return_indices=True))]
    return a
def mv(f,dx,dy,cell): return ndshift(f,(dy/cell,dx/cell),order=1,mode='nearest')      # the pattern moves by +dx, +dy
def velocity(A,B,T):
    x,y,z=A[2:5]; c=x[1]-x[0]; box=np.ix_((y>=Y[0])&(y<=Y[1]),(x>=X[0])&(x<=X[1])); L=[np.abs(z-t).argmin() for t in (1000,3000,5500)]
    P=[(A[5][q][k].astype('f8'),B[5][q][k].astype('f8')) for q in (1,2,4,5) for k in L]; S=[p[0][box].var()+p[1][box].var() for p in P]
    J=lambda u,v:np.mean([np.mean((mv(a,u*T/2,v*T/2,c)-mv(b,-u*T/2,-v*T/2,c))[box]**2)/s for (a,b),s in zip(P,S)])
    u,v=min(((J(u,v),u,v) for u in range(-8,33,4) for v in range(-16,29,4)))[1:]
    for st in (2,1): u,v=min(((J(a,b),a,b) for a in (u-st,u,u+st) for b in (v-st,v,v+st)))[1:]
    return u,v,J(u,v)/J(0,0)
def between(A,B,s,T,u,v):
    c=A[2][1]-A[2][0]; a,b=A[5],B[5]; o=np.empty_like(a)
    for q in range(a.shape[0]):
        for k in range(a.shape[1]): o[q,k]=(1-s)*mv(a[q,k],u*s*T,v*s*T,c)+s*mv(b[q,k],-u*(1-s)*T,-v*(1-s)*T,c)
    return o
def hour(h):
    A,B=frame(nm(D3,60*(H0+h))),frame(nm(D3,60*(H0+h+1))); u,v,r=velocity(A,B,3600.); 
    if still: u=v=0
    for m in range(0,60,STEP):
        t=60*(H0+h)+m
        if 60*h+m>LAST: break
        if m==0: A[0].tofile(nm(OUT+'/3d',t)) if dry else shutil.copyfile(nm(D3,t),nm(OUT+'/3d',t)); sea(np.fromfile(nm(DS,t),'<f4')).tofile(nm(OUT+'/sfc',t)); continue
        raw=A[0].copy(); raw[A[1]:]=between(A,B,m/60,3600.,u,v).ravel(); raw.tofile(nm(OUT+'/3d',t))
        a,b=[sea(np.fromfile(nm(DS,60*(H0+h+i)),'<f4')) for i in (0,1)]; n=4+238+142+1; e=a.copy(); assert (len(a)-n)%(238*142)==0,len(a); e[n:]=(1-m/60)*a[n:]+m/60*b[n:]; e.tofile(nm(OUT+'/sfc',t))
    return 'hour %d: weather moves at u %d, v %d m/s; mismatch between the two files falls to %.0f%% (variance)'%(H0+h,u,v,100*r)
def test(h):
    A,C,B=[frame(nm(D3,60*(H0+h+i))) for i in range(3)]; u,v,_=velocity(A,B,7200.); x,y,z=A[2:5]; W=[np.abs(x-X[0]).argmin(),np.abs(x-X[1]).argmin(),np.abs(y-Y[0]).argmin(),np.abs(y-Y[1]).argmin()]
    iy=np.where((y>=Y[0])&(y<=Y[1]))[0]; ix=np.where((x>=X[0])&(x<=X[1]))[0]; K=z<=10000; o=[]
    M=between(A,B,.5,7200.,u,v); Lm=between(A,B,.5,7200.,0,0)
    for q in (1,2,4,5,9):
        g=lambda f:[(f-C[5])[q][K][:,iy][:,:,W[0]],(f-C[5])[q][K][:,iy][:,:,W[1]],(f-C[5])[q][K][:,W[2]][:,ix],(f-C[5])[q][K][:,W[3]][:,ix]]
        o.append([[np.sqrt(np.mean(e.astype('f8')**2)) for e in g(f)] for f in (Lm,M)])
    return u,v,np.array(o)
if __name__=='__main__':
    if '--test' in sys.argv:
        with Pool(3) as P: R=P.map(test,range(3))
        print('velocities',[(r[0],r[1]) for r in R]); m=np.sqrt(np.mean([r[2]**2 for r in R],0)); print('error at the walls below 10 km, 2 h gap: faded -> moved')
        for q,n in enumerate(('u m/s','v m/s','theta K','qv g/kg','qs g/kg')): s=1e3 if q>2 else 1; print('  %-8s'%n+' | '.join('%s %.3f -> %.3f (%+.0f%%)'%(w,s*m[q,0,i],s*m[q,1,i],100*(m[q,1,i]/m[q,0,i]-1)) for i,w in enumerate('WESN')))
        sys.exit()
    for d in ('3d','sfc'): os.makedirs(OUT+'/'+d,exist_ok=False)
    with Pool(4) as P: print('\n'.join(P.map(hour,range(LAST//60+1))))
    print(len(os.listdir(OUT+'/3d')),'files every',STEP,'min')
