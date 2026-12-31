"""Departure of the model from the driving data in the centre of the domain (30 or more cells from a wall), by hour and height:
rms, its horizontal mean, the size of the change to be forecast (driving data at that hour against hour 0), and how much is left if the
model's field is moved by the best single displacement (a storm in the wrong place)."""
import sys,numpy as np,yt; yt.set_log_level(50)
from scipy.interpolate import RegularGridInterpolator as RI
from scipy.ndimage import shift as sh
i=np.arange(96); xc=-417e3+3e3*(i+.5); yc=-117e3+3e3*(i+.5); C=np.s_[30:66,30:66]; F='frames_dry/3d/ERF_IC_2020_12_28_0%d_00.bin'; ST=['plt04816','plt09616','plt14416']
def frame(q):
    h=np.fromfile(q,'<i4',4); a=np.fromfile(q,'<f4',offset=16).astype('f8'); nx,ny,nz,nd=map(int,h); k=nx*ny; x,y,z=np.split(a[2*k:2*k+nx+ny+nz],[nx,nx+ny]); return x,y,z,a[2*k+nx+ny+nz:].reshape(nd,nz,ny,nx)
def run(r,p):
    d=yt.load(r+'/'+p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return float(d.current_time)/3600,{n:np.asarray(g[('boxlib',n)]).astype('f8') for n in ('x_velocity','y_velocity','theta','qv','z_phys')}
fr=[frame(F%h) for h in range(4)]; z=run('run_AB_wall_only','plt00000')[1]['z_phys'][48,48]; K=[np.abs(z-t).argmin() for t in (100,1500,3000,5500,9000,14000)]
Q=np.stack(np.meshgrid(z[K],yc,xc,indexing='ij'),-1); G=[[RI((f[2],f[1],f[0]),f[3][c])(Q).transpose(2,1,0) for c in (1,2,4,5)] for f in fr]
print('%-11s %3s %6s | %-34s | %-34s | %-34s | %s'%('run','h','z','wind m/s: rms, change, moved rms','theta K: rms, mean, change','qv g/kg: rms, mean, change','displacement km'))
for r,nm in (('run_AB_wall_only','wall_only'),('run_A6_davies_aug','davies_aug')):
    for h,p in enumerate(['plt00000']+ST):
        t,m=run(r,p); M=[m[n][:,:,K] for n in ('x_velocity','y_velocity','theta','qv')]; D=[a-b for a,b in zip(M,G[h])]; S=[b-a for a,b in zip(G[0],G[h])]
        for q in range(len(K)):
            R=lambda *e:np.sqrt(sum((x[C][...,q]**2).mean() for x in e)); best=min((np.sqrt(sum((sh(M[c][...,q],(a,b),order=1,mode='nearest')-G[h][c][...,q])[C].__pow__(2).mean() for c in (0,1))),a*3,b*3) for a in range(-20,21,2) for b in range(-20,21,2)) if h==3 or (h==1 and q in (1,3)) else (np.nan,0,0)
            if nm=='davies_aug' and h!=3: continue
            print('%-11s %3.0f %6.0f | %6.2f %6.2f %6.2f %13s | %6.2f %+6.2f %6.2f %13s | %6.2f %+6.2f %6.2f %13s | %s'%(nm,t,z[K[q]],R(D[0],D[1]),R(S[0],S[1]),best[0],'',R(D[2]),D[2][C][...,q].mean(),R(S[2]),'',1e3*R(D[3]),1e3*D[3][C][...,q].mean(),1e3*R(S[3]),'','%+d east %+d north'%best[1:] if best[0]==best[0] else '-'))
