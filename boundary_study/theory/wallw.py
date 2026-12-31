"""Where is the strongest vertical wind in the 10-min trial of Domain A: at the walls, and does it matter near the small box (cells i 91-138, j 21-68)?"""
import numpy as np,yt,glob; yt.set_log_level(50); d=yt.load(sorted(glob.glob('t/l_full/plt?????'))[-1]); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); w=np.abs(np.asarray(g[('boxlib','z_velocity')]).astype('f8')); z=np.asarray(g[('boxlib','z_phys')])
i=np.arange(192)[:,None]; j=np.arange(96)[None]; D=np.minimum(np.minimum(i,191-i),np.minimum(j,95-j))
for a,b in ((0,2),(2,5),(5,10),(10,20),(20,48)): m=(D>=a)&(D<b); print('cells from wall %2d-%2d: max w %.2f, rms at 5 km %.3f'%(a,b-1,w[m].max(),np.sqrt((w[...,41][m]**2).mean())))
print('small box: max w %.2f; strongest point at %.0f m'%(w[91:139,21:69].max(),z[4,21,41]))
