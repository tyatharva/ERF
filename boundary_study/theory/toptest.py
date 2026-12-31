"""Does the model top send waves back?  A steady wave of a given wavelength in the case's wind and stratification: amplitude returned below the damping layer
(top 5 km, w only, 0.3/s x xi^2, rigid lid), as the model has it, and for other layers.  Hydrostatic-to-nonhydrostatic linear equation, solved in height."""
import numpy as np
exec(open('theory/balance.py').read().split("M=[run(p)")[0].split('"""',2)[2]); R=''
m=run('t/pg_off/plt00000'); z=m['z_phys'][48,48]; th=m['theta'].mean((0,1)); U0=np.hypot(m['x_velocity'].mean((0,1)),m['y_velocity'].mean((0,1)))
def ret(lam,depth,rate,both,ztop=19000.,zi=9000.):
    k=2*np.pi/lam; n=4000; zz=np.linspace(zi,ztop,n); h=zz[1]-zz[0]; N2=np.interp(zz,z,9.81*np.gradient(np.log(th),z)); U=np.interp(zz,z,U0); N2[:]=N2.mean() if False else N2; U=np.maximum(U,5.)
    xi=np.clip((zz-(ztop-depth))/depth,0,1)**2*rate; sw=1j*k*U+xi; sb=1j*k*U+(xi if both else 0)                       # damping on w only, or on w, u, theta
    su=1j*k*U+(xi if both else 0); m2=k*k*(-(N2/(sb*su))-sw/su)                                                            # w'' + m2 w = 0, steady
    w=np.zeros(n,complex); w[-1]=0; w[-2]=1
    for i in range(n-2,0,-1): w[i-1]=2*w[i]-w[i+1]-h*h*m2[i]*w[i]
    a=10; mm=np.sqrt(m2[a].real+0j); d=(w[a+1]-w[a-1])/(2*h); up,dn=.5*(w[a]+d/(1j*mm)),.5*(w[a]-d/(1j*mm)); r=abs(up)/abs(dn); return min(r,1/r)
print('share of wave amplitude sent back down at 9 km (no x damping of the mean wind; damping mean wind is a separate matter)')
print('%8s | %10s %10s %10s %10s | %s'%('wave km','as is','10 km w','5 km all','8 km all','(all: w, u and theta damped)'))
for l in (15,30,60,100,150,300): print('%8d | %10.2f %10.2f %10.2f %10.2f |'%(l,ret(l*1e3,5e3,.3,0),ret(l*1e3,1e4,.3,0),ret(l*1e3,5e3,.01,1),ret(l*1e3,8e3,.01,1)))
