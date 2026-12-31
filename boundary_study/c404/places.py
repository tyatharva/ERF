"""places.py: sea areas of CONUS404 for new cases: nearest row and column to a point, whether the 124 x 122 cells of driving data fit, sea share of the 64 x 64 domain and of that block, true cell size."""
import os,numpy as np; I=os.path.expanduser('~/ERF/c404_invariant/'); la,lo,lm=[np.load(I+k) for k in ('XLAT.npy','XLONG.npy','LANDMASK.npy')]; print('grid',la.shape,sorted(os.listdir(I))[:12])
R=6371e3; r=np.radians
for n,a,b in (('Pacific off Oregon',44.5,-128.),('Pacific off Oregon, nearer',44.5,-127.),('Pacific off Baja',30.,-119.5),('Gulf, west',26.,-94.),('Gulf, centre',26.5,-90.),('Atlantic off Carolina',32.,-75.5),('Atlantic off Carolina, nearer',31.5,-77.),('Atlantic off New England',39.5,-69.),('used: Santa Barbara',la[438,118],lo[438,118]),('used: Gulf',la[181,880],lo[181,880])):
    j,i=np.unravel_index(((la-a)**2+((lo-b)*np.cos(r(a)))**2).argmin(),la.shape); fit=i-64>=0 and i+59<la.shape[1] and j-62>=0 and j+59<la.shape[0]
    if not fit: print('%-30s row %d column %d: driving data do not fit'%(n,j,i)); continue
    d=lambda p,q:R*np.hypot(r(la[q]-la[p]),r(lo[q]-lo[p])*np.cos(r(la[p]))); s=lambda k:100*(1-(lm[j-k:j+k,i-k:i+k]>.5).mean()); print('%-30s row %4d column %4d (%.1f N %.1f W) | fits | sea: domain %.0f%%, with margin 59 cells %.0f%% | cell %.0f m'%(n,j,i,la[j,i],-lo[j,i],s(32),s(59),d((j,i),(j,i+1))))
