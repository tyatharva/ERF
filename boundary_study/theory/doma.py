import numpy as np,os,glob
R=os.path.expanduser('~/ERF/refs/')
for n in ('domA_lat','domA_lon','domA_terrain','domA_mrms_h0_h6','domA_d02_h0_h6','domA_c404precip_h0_h6'):
    a=np.load(R+n+'.npy'); print('%-22s'%n,a.shape,'%.2f..%.2f'%(np.nanmin(a),np.nanmax(a)),'missing %d'%np.isnan(a).sum())
a=np.fromfile('frames_dry/3d/ERF_IC_2020_12_28_00_00.bin','<f4',offset=16); k=238*142; x,y=a[2*k:2*k+238],a[2*k+238:2*k+380]; la,lo=a[:k].reshape(142,238),a[k:2*k].reshape(142,238)
print('driving files x %.0f..%.0f y %.0f..%.0f km'%(x[0]/1e3,x[-1]/1e3,y[0]/1e3,y[-1]/1e3)); LA,LO=np.load(R+'domA_lat.npy'),np.load(R+'domA_lon.npy')
from scipy.interpolate import griddata
for i,j in ((0,0),(-1,0),(0,-1),(-1,-1)):
    p=(LA[i,j],LO[i,j]); X,Y=np.meshgrid(x,y); q=griddata(np.c_[la.ravel(),lo.ravel()*.83],np.c_[X.ravel(),Y.ravel()],[(p[0],p[1]*.83)]); print('domain cell',(i,j),'at x %.1f y %.1f km'%tuple(q[0]/1e3))
s=np.fromfile('frames11/sfc/'+sorted(os.listdir('frames11/sfc'))[0],'<f4')[385:].reshape(5,142,238); print('surface file fields min..max',[('%.3g'%f.min(),'%.3g'%f.max()) for f in s])
