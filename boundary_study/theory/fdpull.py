"""fdpull.py: is the density relaxation pulling?  Density less its target (the file, balanced as the start is: file + the start's own correction) by distance from the wall, 20 min, all levels under 10 km."""
import sys; sys.argv=['x','d']; exec(open('theory/fdmass.py').read().split("for h in (0,1):")[0])
def at5(m):   # the driving file at minute m
    import os; p=sorted(glob.glob('c404/2020_12_28/h1/*.bin'))[m//5]; a=np.fromfile(p,'<f4'); nx,ny,nz,nd=map(int,a[:4].view('<i4')); o=4+2*nx*ny+nx+ny+nz; return a[o:].reshape(nd,nz,ny,nx)[:,1:65,30:94,32:96].transpose(0,3,2,1).astype('f8'),os.path.basename(p)
f0,_=at5(0); f1,n=at5(20); z=full('hours',0)[1]; K=z<1e4; E=np.minimum.reduce(np.meshgrid(np.minimum(np.arange(64),63-np.arange(64)),np.minimum(np.arange(64),63-np.arange(64))))
for q in ('off','norm','strong'):
    P=sorted(glob.glob('t/fd_%s/plt?????'%q),key=time); p=min(P,key=lambda p:abs(time(p)-1200)); a=rd(P[0])('density'); b=rd(p)('density'); T=f1[0]+(a-f0[0]); d=(b-T)
    print('%-7s %5.0f s, %s: rms(mean) of density less target, 1e-5 kg/m3, by cell from the wall: %s'%(q,time(p),n,' '.join('%d: %.0f(%+.0f)'%(e,1e5*np.sqrt((d[E==e][:,K]**2).mean()),1e5*d[E==e][:,K].mean()) for e in (0,1,2,3,4,5,8,20))))
