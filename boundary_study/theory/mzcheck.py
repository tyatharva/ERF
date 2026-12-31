import glob,numpy as np,yt; yt.set_log_level(50); V=('x_velocity','y_velocity','theta','qv'); i=np.arange(48); D=np.minimum.reduce(np.meshgrid(np.minimum(i,47-i),np.minimum(i,47-i)))
def g(n): d=yt.load(sorted(glob.glob('t/mz_%s/plt?????'%n))[-1]); c=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return float(d.current_time),{v:np.asarray(c[('boxlib',v)]).astype('f8')[...,:60] for v in V}
R={n:g(n) for n in ('dav_SW','dav_MZ','moist_MZ','wall_MZ')}; print('times',[r[0] for r in R.values()]); f=lambda a,b,v,m:np.sqrt(((R[a][1][v]-R[b][1][v])[m]**2).mean())
print('default off = same: SW - MZ rms u %.4f m/s, theta %.4f K, qv %.2g'%tuple(f('dav_SW','dav_MZ',v,D>=0) for v in ('x_velocity','theta','qv')))
for v,s in zip(V,(1,1,1,1e3)): print('%-10s outer 5 cells: moisture-only against Davies %.4f, against plain wall %.4f | Davies against plain wall %.4f'%(v,s*f('moist_MZ','dav_MZ',v,D<5),s*f('moist_MZ','wall_MZ',v,D<5),s*f('dav_MZ','wall_MZ',v,D<5)))
