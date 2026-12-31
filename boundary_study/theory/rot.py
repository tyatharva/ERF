"""Is the wind in the driving files turned?  Three tests that share no formula with the converter: (1) mass flowing in through the walls of the 96-cell box against the mass the
box gains; (2) angle to the UCSB WRF wind turned to true north with that file's own SINALPHA/COSALPHA, both on our axes by the map Jacobian; before and after the proposed turn."""
import numpy as np,os,netCDF4 as nc; from scipy.spatial import cKDTree
def fr(h):
    a=np.fromfile('frames_dry/3d/ERF_IC_2020_12_28_0%d_00.bin'%h,'<f4',offset=16).astype('f8'); k=238*142; return a[:k].reshape(142,238),a[k:2*k].reshape(142,238),a[2*k:2*k+238],a[2*k+238:2*k+380],a[2*k+380:2*k+426],a[2*k+426:].reshape(11,46,142,238)
F=[fr(h) for h in range(4)]; la,lo,x,y,z,_=F[0]; ix=np.where((x>=-418.5e3)&(x<=-127.5e3))[0]; iy=np.where((y>=-118.5e3)&(y<=172.5e3))[0]; K=z<=16000
def turn(D,on):
    a=2*.5538*np.radians(-119.25-lo) if on else 0*lo; return D[1]*np.cos(a)+D[2]*np.sin(a),D[2]*np.cos(a)-D[1]*np.sin(a)
for on in (0,1):
    o=[]
    for h in range(4):
        D=F[h][5]; u,v=turn(D,on); r=D[0]*(1+D[5]); s=lambda q:np.trapezoid(q[K],z[K],axis=0); fx,fy=s(r*u),s(r*v); A=(x[ix[-1]]-x[ix[0]])*(y[iy[-1]]-y[iy[0]])
        net=np.trapezoid(fx[iy,ix[0]]-fx[iy,ix[-1]],y[iy])+np.trapezoid(fy[iy[0],ix]-fy[iy[-1],ix],x[ix]); o.append(net/A*9.81*36)
    print('turned' if on else 'as is ','net inflow hPa/h at 0-3 h:',' '.join('%+5.1f'%q for q in o))
f=nc.Dataset(os.path.expanduser('~/ERF/wrfout_d02_2020-12-28_00_00_00')); wl,wo=[f[n][0].filled().astype('f8') for n in ('XLAT','XLONG')]; k=np.cos(np.radians(34)); s=np.ix_(iy[::6],ix[::6]); I=cKDTree(np.c_[wl.ravel(),wo.ravel()*k]).query(np.c_[la[s].ravel(),lo[s].ravel()*k])[1]; J,Ii=np.unravel_index(I,wl.shape)
sa,ca=[f[n][0].filled().astype('f8')[J,Ii] for n in ('SINALPHA','COSALPHA')]
dlx,dly=np.gradient(la,x,axis=1)[s].ravel(),np.gradient(la,y,axis=0)[s].ravel(); g=np.arctan2(dlx,dly)      # direction of true north on our axes, clockwise from y
for h in (0,1,2):
    j0,j1,i0,i1=J.min(),J.max()+2,Ii.min(),Ii.max()+2
    U=f['U'][h,:,j0:j1,i0:i1+1].filled().astype('f8'); V=f['V'][h,:,j0:j1+1,i0:i1].filled().astype('f8'); P=(f['PH'][h,:,j0:j1,i0:i1].filled().astype('f8')+f['PHB'][h,:,j0:j1,i0:i1].filled())/9.81
    U=.5*(U[...,1:]+U[...,:-1]); V=.5*(V[:,1:]+V[:,:-1]); Z=.5*(P[1:]+P[:-1]); jj,ii=J-j0,Ii-i0
    for zt in (3000,8400):
        q=np.abs(z-zt).argmin(); uw,vw=[np.array([np.interp(z[q],Z[:,a,b],W[:,a,b]) for a,b in zip(jj,ii)]) for W in (U,V)]; ue,ve=uw*ca-vw*sa,vw*ca+uw*sa; ug,vg=ue*np.cos(g)+ve*np.sin(g),ve*np.cos(g)-ue*np.sin(g); o=[]
        for on in (0,1):
            u,v=[w[q][s].ravel() for w in turn(F[h][5],on)]; d=np.degrees(np.angle(((u+1j*v)*(ug-1j*vg)).sum())); o.append('%+5.2f deg, rms %.2f m/s'%(d,np.sqrt(((u-ug)**2+(v-vg)**2).mean())))
        print('%d h %5.0f m, files against UCSB WRF: as is %s | turned %s'%(h,z[q],*o))
