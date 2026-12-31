"""shock.py with the driving pressure taken on its own levels and interpolated as log(p), which is nearly exact between levels."""
import numpy as np
exec(open('theory/top.py').read().split("K=[np.abs")[0].split('"""',2)[2])
d=yt.load('run_B1_wall_only/plt00000'); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); f=lambda n:np.asarray(g[('boxlib',n)]).astype('f8')
p,rho,th,qv=f('pressure'),f('density'),f('theta'),f('qv'); x,y,zz,D=fr[0]; pl=1e5*(287*D[0]*D[4]*(1+D[5]*461.505/287)/1e5)**1.4
print('driving levels, m:',np.round(zz[zz<4000]).astype(int))
# the driving data's own balance between its levels: thickness against weight, layer by layer
Qh=np.stack(np.meshgrid(yc,xc,indexing='ij'),-1); H=lambda a:np.array([RI((y,x),a[k])(Qh).T for k in range(len(zz))]).transpose(1,2,0)
P,Th,Qv,Rh=H(pl),H(D[4]),H(D[5]),H(D[0]); Tv=Th*(P/1e5)**.2857*(1+.608*Qv); lay=np.diff(np.log(P),axis=2)+9.81*np.diff(zz)/(287*.5*(Tv[...,1:]+Tv[...,:-1])); B=np.s_[3:93,3:93]
lp=np.array([[np.interp(z,zz,np.log(P[i,j])) for j in range(96)] for i in range(96)]); dp=p-np.exp(lp)
print('%7s | %9s %9s | %s'%('z','mean dp','uneven dp','push in 10 min m/s: all, features wider than 30 km | driving data itself: pressure std'))
from scipy.ndimage import gaussian_filter as gf
for zt in (100,300,600,1000,1500,2000,3000,5500,8000,10000,12000,14000,16000,18000):
    k=np.abs(z-zt).argmin(); e=dp[...,k]; o=[]
    for q in (e,gf(e,2)): gx,gy=np.gradient(q,3000.); o.append(np.sqrt(((gx**2+gy**2)/rho[...,k]**2)[B].mean())*600)
    print('%7.0f | %9.1f %9.1f | %6.2f %6.2f | %7.1f'%(z[k],e[B].mean(),e[B].std(),*o,np.exp(lp[...,k])[B].std()))
print('imbalance of the driving data layer by layer, as pressure, Pa: mean, uneven')
print(' '.join('%d-%d m: %+.0f %.0f |'%(zz[k],zz[k+1],(lay[...,k]*P[...,k])[B].mean(),(lay[...,k]*P[...,k])[B].std()) for k in range(len(zz)-1) if zz[k]<16000))
# error in density made by linear interpolation in the vertical, against the balanced one
