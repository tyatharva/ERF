"""tempwind.py: what stays at the boundary of a lasting departure with the characteristic scheme (limit 0.5 m/s), all 40 boundaries at 6 h: the wind made by +1 K of virtual potential temperature between 1 and 3 km (pressure from hydrostatic balance, zero at the top), and the share kept of a wind departure of 1 m/s below 2 km."""
from charlib import *
R=[]
for c in C10:
    F,z=read(c,360)
    for w in range(4):
        col=column(F,w); p,th,al,u=col; A,sc,_,_=matrix(*col); P,_,_=project(A,.5); n=64; t=np.where((z>=1000)&(z<3000),1.,0.); d=np.zeros(n)
        for k in range(n-2,-1,-1):      # dp'/dz = -g rho', rho'/rho = p'/(1.4 p) - t/th, in the middle of the two levels
            dz=z[k+1]-z[k]; a=9.81/al[k:k+2].mean(); b=1/(1.4*p[k:k+2].mean()); q=(t[k:k+2]/th[k:k+2]).mean(); d[k]=(d[k+1]*(1+a*b*dz/2)-a*q*dz)/(1-a*b*dz/2)
        f=al*d; s=np.r_[np.diff(f)/np.diff(p),d[0],np.zeros(n)]; y=(P@(s*sc)/sc)[n:]; uu=np.where(z<2000,1.,0.); v=(P@(np.r_[np.zeros(n),uu]*sc)/sc)[n:]; R.append((np.abs(y[z<5000]).max(),y[z<300].mean(),v[z<1500].mean()))
R=np.array(R); print('surface pressure of the last one %.2f hPa'%(d[0]/100)); print('+1 K at 1 to 3 km: largest wind below 5 km %.2f to %.2f m/s, mean %.2f; below 300 m (outward) %.2f to %.2f, mean %.2f'%(R[:,0].min(),R[:,0].max(),R[:,0].mean(),R[:,1].min(),R[:,1].max(),R[:,1].mean())); print('share kept of a wind departure below 2 km: %.2f to %.2f, mean %.2f'%(R[:,2].min(),R[:,2].max(),R[:,2].mean()))
