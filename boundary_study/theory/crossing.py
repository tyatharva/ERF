"""crossing.py: how long air stays in the 64 x 64 box: box width over the mean wind, by layer, from CONUS404's hourly files, hours 0-12."""
import sys,numpy as np; sys.path.insert(0,'c404'); from cases import CASES
for q in 'djg':
    day,_,_,D,_=CASES[q]; o=[]
    for h in range(13):
        a=np.fromfile('c404/%s/hours/ERF_IC_%s_%02d_00.bin'%(day,day,h),'<f4'); nx,ny,nz,nd=map(int,a[:4].view('<i4')); k=4+2*nx*ny+nx+ny; z=a[k:k+nz]; f=a[k+nz:].reshape(nd,nz,ny,nx)[1:3,:,30:94,32:96].astype('f8'); o.append(np.hypot(f[0],f[1]).mean((1,2)))
    v=np.mean(o,0); W=64*D/1e3; print('%s box %.0f km |'%(day,W),' | '.join('%s: %4.1f m/s, %4.1f h'%(n,s,W/3.6/s) for n,s in ((n,np.average(v[(z>a_)&(z<b)],weights=np.gradient(z)[(z>a_)&(z<b)])) for n,a_,b in (('0-1.5 km',0,1500),('1.5-5 km',1500,5000),('5-10 km',5000,1e4),('0-10 km',0,1e4)))))
