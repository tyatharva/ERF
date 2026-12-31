"""fdmass.py: what density and pressure the driving files hold at 1 h in the box and in the rim, raw and balanced as the model balances them, against the 1-h runs of check_fd.sh."""
import sys; sys.argv=['x','d']; exec(open('c404/score.py').read().split("if __name__=='__main__':")[0]); import yt; yt.set_log_level(50)
def full(sub,h):
    a=np.fromfile('c404/%s/%s/ERF_IC_%s_%02d_00.bin'%(DAY['d'],sub,DAY['d'],h),'<f4'); nx,ny,nz,nd=map(int,a[:4].view('<i4')); o=4+2*nx*ny+nx+ny+nz; z=a[o-nz:o].astype('f8'); f=a[o:].reshape(nd,nz,ny,nx); return f[:,1:65,30:94,32:96].transpose(0,3,2,1).astype('f8'),z[1:65],nd
def rd(p): d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return lambda v,d=d:np.asarray(g[('boxlib',v)]).astype('f8')
Rd,cp,p0,g0,ep=287.,1004.5,1e5,9.81,461.505/287.
rim=np.ones((64,64),bool); rim[5:-5,5:-5]=False; at=lambda R,h:min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-3600*h))
for h in (0,1):
    f,z,nd=full('hours',h); r,th,qv=f[0],f[4],f[5]; P=p0*(Rd*r*th*(1+ep*qv)/p0)**(1/(1-Rd/cp)); dz=np.gradient(z); print('\n%d h, %d fields. File: density at 12 m %.5f, p at 12 m %.2f hPa box, %.2f rim; column mass %.1f kg/m2 box, %.1f rim'%(h,nd,r[...,0].mean(),P[...,0].mean()/100,P[...,0][rim].mean()/100,(r*dz).sum(-1).mean(),(r*dz).sum(-1)[rim].mean()))
    hs=(P[...,0]-P[...,30])/100-((r*(1+qv))[...,:31]*np.r_[dz[0]/2,dz[1:30],dz[30]/2]).sum(-1)*g0/100; print('   file: how far from balance between 12 m and level 30: %.3f hPa mean, %.3f rms'%(hs.mean(),hs.std()))
    for n,R in (('tuned, outlet','run_c4_d_davies_h1'),('bare','t/fd_bare'),('full','t/fd_full'),('full, outlet','t/fd_full_outlet'),('full, 240 s','t/fd_full_240s')):
        a=rd(at(R,h)); q=a('density'); p=a('pressure'); d=q-r; print('  %-14s density less the file: box %+.5f rim %+.5f outermost cell %+.5f at 12 m; rms rim, all levels under 10 km %.5f | p less the file, 12 m: box %+.2f rim %+.2f hPa | column mass %+.1f kg/m2'%(n,d[...,0].mean(),d[...,0][rim].mean(),np.r_[d[0,:,0],d[-1,:,0]].mean(),np.sqrt((d[rim][:,z<1e4]**2).mean()),(p-P)[...,0].mean()/100,(p-P)[...,0][rim].mean()/100,(d*dz).sum(-1).mean()))
