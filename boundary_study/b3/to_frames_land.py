"""to_frames_land.py <truth run> <out dir> <start file out>: the truth's plotfiles (terrain-following levels) as driving files at fixed heights.
Start file: whole domain with 8 cells added all round (nearest values).  Driving files every 5 min, only the small box with 8 cells round it: the truth at the hours, blended linearly between
them (as b3/hourly.py); after 04:00 the truth itself.  Heights: 25 m apart to 2400 m, where the ground can be, then the levels over sea and their midpoints.  Between levels linear, density
in its logarithm.  Below a column's lowest cell: its values carried on, and the density the air's weight asks for."""
import sys,os,glob,numpy as np,yt; from multiprocessing import Pool; from scipy.interpolate import RegularGridInterpolator as RI; yt.set_log_level(50)
R,O,S=sys.argv[1:4]; V=('density','x_velocity','y_velocity','z_velocity','theta','qv','qc','qrain','qi','qsnow','qgraup'); X0,Y0=-389768.39,-89294.60; I0,J0,N,G=91,21,48,8
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
P=[(time(p),p) for p in glob.glob(R+'/plt?????')]; k_=287/1004.5; e_=461.505/287
def levels(z):
    s=z.reshape(-1,z.shape[-1])[z[...,0].argmin()]; s=np.r_[s,.5*(s[1:]+s[:-1])]; return np.r_[np.arange(0,2401,25.),np.sort(s[s>2410]),20000.]
def fixed(t,whole):
    p=min(P,key=lambda q:abs(q[0]-t)); assert abs(p[0]-t)<3,(t,p); d=yt.load(p[1]); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda n:np.asarray(g[('boxlib',n)]).astype('f8'); z=A('z_phys'); zo=levels(z)
    c=np.s_[:,:] if whole else np.s_[I0-G:I0+N+G,J0-G:J0+N+G]; z=z[c]; m=z.shape[2]; F=np.stack([A(n)[c] for n in V]); F[0]=np.log(F[0]); out=np.empty((11,len(zo))+z.shape[:2])
    for k,h in enumerate(zo):
        j=np.clip((z<h).sum(2)-1,0,m-2); q=np.take_along_axis; a,b=q(z,j[...,None],2)[...,0],q(z,j[...,None]+1,2)[...,0]; w=np.clip((h-a)/(b-a),0,1); f=q(F,j[None,...,None],3)[...,0]*(1-w)+q(F,j[None,...,None]+1,3)[...,0]*w; out[:,k]=f
        lo=h<z[...,0]; hi=h>z[...,-1]
        if lo.any() or hi.any():
            for bad,l in ((lo,0),(hi,m-1)):
                r,th,qv=np.exp(F[0][...,l]),F[4][...,l],F[5][...,l]; pi=(287*r*th*(1+e_*qv)/1e5)**(k_/(1-k_)); T=th*(1+e_*qv)/(1+qv); pi=pi-9.81*(h-z[...,l])/(1004.5*T); rn=np.log(1e5/(287*th*(1+e_*qv))*np.maximum(pi,1e-3)**((1-k_)/k_)); out[0,k]=np.where(bad,rn,out[0,k])
            out[3,k]=np.where(hi,0,out[3,k]); 
            if k==0: out[3,k]=np.where(lo,0,out[3,k])
    out[0]=np.exp(out[0]); nx,ny=z.shape[:2]; i0,j0=(0,0) if whole else (I0-G,J0-G); return zo,X0+3e3*(i0+np.arange(nx)+.5),Y0+3e3*(j0+np.arange(ny)+.5),out.transpose(0,1,3,2)
def write(path,zo,x,y,F):
    b=np.fromfile('frames_b3/3d/ERF_IC_2020_12_28_00_00.bin','<f4',2*238*142+238+142,offset=16).astype('f8'); L=b[:2*33796].reshape(2,142,238); xs,ys=np.split(b[2*33796:],[238]); lat,lon=[RI((ys,xs),l)(np.stack(np.meshgrid(y,x,indexing='ij'),-1)) for l in L]
    with open(path,'wb') as o: np.array([len(x),len(y),len(zo),11],'<i4').tofile(o); [np.asarray(v,'<f4').tofile(o) for v in (lat,lon,x,y,zo)]; F.astype('<f4').tofile(o)
def late(t): write(O+'/ERF_IC_2020_12_28_%02d_%02d.bin'%(t//60,t%60),*fixed(60*t,False)); return 1
if __name__=='__main__':
    os.makedirs(O,exist_ok=True); zo,x,y,F=fixed(3600,True); F=np.pad(F,((0,0),(0,0),(G,G),(G,G)),mode='edge'); x=np.r_[x[0]-3e3*np.arange(G,0,-1),x,x[-1]+3e3*np.arange(1,G+1)]; y=np.r_[y[0]-3e3*np.arange(G,0,-1),y,y[-1]+3e3*np.arange(1,G+1)]; write(S,zo,x,y,F); print('start file',F.shape,'heights',len(zo))
    with Pool(4) as p: r=[p.apply_async(fixed,(3600*h,False)) for h in (1,2,3,4)]; l=p.map_async(late,range(245,291,5)); H=[a.get() for a in r]; l.get()
    for t in range(60,241,5):
        h,m=t//60,(t%60)/60; f=H[h-1][3] if m==0 else (1-m)*H[h-1][3]+m*H[h][3]; write(O+'/ERF_IC_2020_12_28_%02d_%02d.bin'%(h,t%60),*H[0][:3],f)
    print(len(os.listdir(O)),'driving files')
