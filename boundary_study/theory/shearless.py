"""shearless.py: how often does a run meet unstable air with almost no shear, the state in which MYNN's limiter lets go?  From the hourly output of the CONUS404 runs: cells below 2 km with theta_v falling with height (centred, as in the scheme) and shear S.
Shear has two components, so the share with S < s goes as s^2 near zero: counted below 3e-4 1/s and scaled to the shear at which GM = (L S/q)^2 is the single-precision floor 1.2e-7, for L/q = 100 s: 3.4e-6 1/s.  Times cells and steps: expected number of such states in 12 h."""
import sys,glob,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50)
def one(p):
    d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8'); z=A('z_phys')[2,2]; u,v,t=A('x_velocity'),A('y_velocity'),A('theta')*(1+.61*A('qv')); k=np.where(z<2000)[0][1:]; dz=z[k+1]-z[k-1]
    S=np.hypot(u[...,k+1]-u[...,k-1],v[...,k+1]-v[...,k-1])/dz; B=(t[...,k+1]-t[...,k-1])/dz<0; return B.mean(),(B&(S<3e-4)).mean(),B[0,0].size*S.shape[0]*S.shape[1]
for n,G in (('Gulf','run_c4_g_*_h1'),('December','run_c4_d_*_h1'),('January','run_c4_j_*_h1')):
    P=[p for r in sorted(glob.glob(G)) if 'comb' not in r for p in sorted(glob.glob(r+'/plt?????'))[1:13]]
    with Pool(6) as Q: a=np.array(Q.map(one,P,chunksize=4))
    f=a[:,1].mean()*(3.4e-6/3e-4)**2; print('%-9s %3d snapshots | unstable %4.1f%% of cells below 2 km | unstable and S < 3e-4: %.2e | states with the limiter off in one 12 h run, about %.0f'%(n,len(P),100*a[:,0].mean(),a[:,1].mean(),f*a[0,2]*14400))
