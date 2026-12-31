"""modes_check.py: outgoing_matrix of the model (t/M.bin, from the stand-alone build) against slice_shear.py's projector, on random columns that are hydrostatic, and on a sound wave."""
import numpy as np; z=np.load('t/col.npz'); n=int(z['n']); p,th,al,U,dph,W,P=[z[k] for k in ('p','th','al','U','dph','W','P')]; M=np.fromfile('t/M.bin').reshape(3*n,3*n); rg=np.random.default_rng(1)
ah=.5*(al[1:]+al[:-1]); hh=.5*(th[1:]+th[:-1]); H=lambda f:-(np.diff(f/th)/dph)*hh**2/ah      # theta' between levels from f, by d(f/theta)/dp = -alpha theta'/theta^2
for name in ('random','smooth'):
    g=rg.normal(size=n); g=g if name=='random' else np.convolve(g,np.hanning(21)/10,'same'); thp=g; u=rg.normal(size=n) if name=='random' else np.convolve(rg.normal(size=n),np.hanning(21)/10,'same')*3
    f0=50*rg.normal(); h=np.r_[f0/th[0],f0/th[0]-np.cumsum(dph*ah/hh**2*.5*(thp[1:]+thp[:-1]))]; f=h*th; pp=f/al
    x=np.r_[np.diff(f)/dph,f[0]/al[0],u]; y=P@x; fo=al[0]*y[n-1]+np.r_[0,np.cumsum(y[:n-1]*dph)]; uo=y[n:]; t=H(fo); to=.5*(np.r_[t[0],t]+np.r_[t,t[-1]]); a=.5*(thp[1:]+thp[:-1]); rest=thp-.5*(np.r_[a[0],a]+np.r_[a,a[-1]]); to+=np.where(U>0,rest,0)
    o=M@np.r_[thp,pp,u]; r=lambda a,b:np.abs(a-b).max()/np.abs(b).max(); print('%-7s largest relative difference: theta %.1e, p %.1e, wind %.1e'%(name,r(o[:n],to),r(o[n:2*n],fo/al),r(o[2*n:],uo)))
    if name=='smooth':
        k=slice(None,None,12); print('  outward wind      ',np.round(U[k],1)); print("  theta' in / out   ",np.round(thp[k],2),np.round(o[:n][k],2)); print("  u' in / out       ",np.round(u[k],2),np.round(o[2*n:][k],2))
k=np.arange(n); s=np.r_[np.zeros(n),100*np.sin(np.pi*8*k/n)*np.exp(-k/40),np.zeros(n)]; o=M@s; print("sound standing in the column, p' up to %.0f Pa: wall wind %.4f m/s (old form up to p'/(rho 20) = %.1f)"%(np.abs(s).max(),np.abs(o[2*n:]).max(),(s[n:2*n]*al/20).max()))
f=(200*np.ones(n)); o=M@np.r_[0*th,300/th[0]*th*0+200*th/th[0]/al,0*th]; print('external wave, f = 200 th/th0: wall wind %.3f to %.3f m/s, f/c = %.3f'%(o[2*n:].min(),o[2*n:].max(),200*(th/th[0]*W).sum()/W.sum()/314/2))
print('largest elements: wind from theta %.3f (m/s)/K, wind from p %.2e (m/s)/Pa, theta from wind %.3f K/(m/s), theta from p %.1e K/Pa, p from theta %.1f Pa/K'%(np.abs(M[2*n:,:n]).max(),np.abs(M[2*n:,n:2*n]).max(),np.abs(M[:n,2*n:]).max(),np.abs(M[:n,n:2*n]).max(),np.abs(M[n:2*n,:n]).max()))
