"""to_frames.py <big run> <out dir> <first s> <last s> <step s>: the truth's plotfiles as driving files, on its own cell centres (scalars land on the
small domain's centres exactly; winds, plotted at centres, are smoothed over 2 cells going back to faces, in every scheme alike).
Levels at 0 m and 20 km (the reader needs data above the lid) are added with the nearest cell's values and the density the air's weight asks for.  File names carry the truth's clock."""
import sys,os,glob,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50)
R,O,T0,T1,DT=sys.argv[1],sys.argv[2],*map(int,sys.argv[3:6]); V=('density','x_velocity','y_velocity','z_velocity','theta','qv','qc','qrain','qi','qsnow','qgraup')
DAY=os.environ.get('DAY','2020_12_28')
def time(p): return float(open(p+'/Header').read().split('\n')[2+int(open(p+'/Header').read().split('\n')[1])+1])
def one(a):
    p,m=a; d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); nx,ny,nz=d.domain_dimensions; F=[np.asarray(g[('boxlib',n)]).astype('f8').transpose(2,1,0) for n in V]; z=np.asarray(g[('boxlib','z_phys')])[0,0].astype('f8')
    k=287/1004.5; e=461.505/287; r,th,q=F[0][0],F[4][0],F[5][0]; p1=1e5*(287*r*th*(1+e*q)/1e5)**(1/(1-k)); T=th*(p1/1e5)**k; p0=p1*np.exp(9.81*z[0]/(287*T*(1+e*q)/(1+q))); r0=1e5/(287*th*(1+e*q))*(p0/1e5)**(1-k)
    zt=20000.; r9,t9,q9=F[0][-1],F[4][-1],F[5][-1]; p9=1e5*(287*r9*t9*(1+e*q9)/1e5)**(1/(1-k)); T9=t9*(p9/1e5)**k; r9=1e5/(287*t9*(1+e*q9))*(p9*np.exp(-9.81*(zt-z[-1])/(287*T9*(1+e*q9)/(1+q9)))/1e5)**(1-k)
    F=[np.concatenate([f,(r9 if n==0 else 0*f[-1] if n==3 else f[-1])[None]]) for n,f in enumerate(F)]
    F=[np.concatenate([(r0 if n==0 else 0*f[0] if n==3 else f[0])[None],f]) for n,f in enumerate(F)]; x=-441e3+3e3*(np.arange(nx)+.5); y=-138e3+3e3*(np.arange(ny)+.5)
    b=np.fromfile('frames_b3/3d/ERF_IC_2020_12_28_00_00.bin','<f4',2*238*142+238+142,offset=16).astype('f8'); L=b[:2*33796].reshape(2,142,238); xs,ys=np.split(b[2*33796:],[238])
    from scipy.interpolate import RegularGridInterpolator as RI
    lat,lon=[RI((ys,xs),l)(np.stack(np.meshgrid(y,x,indexing='ij'),-1)) for l in L]
    with open('%s/ERF_IC_%s_%02d_%02d.bin'%(O,DAY,m//60,m%60),'wb') as o:
        np.array([nx,ny,nz+2,11],'<i4').tofile(o); [np.asarray(v,'<f4').tofile(o) for v in (lat,lon,x,y,np.r_[0,z,zt])]; [f.astype('<f4').tofile(o) for f in F]
    return m
if __name__=='__main__':
    os.makedirs(O,exist_ok=True); P=[(time(p),p) for p in glob.glob(R+'/plt?????')]; J=[(min(P,key=lambda q:abs(q[0]-t)),t) for t in range(T0,T1+1,DT)]; assert all(abs(q[0]-t)<3. for q,t in J),'a time is missing'; J=[(q[1],t//60) for q,t in J]
    with Pool(6) as q: print(len(q.map(one,J)),'frames')
