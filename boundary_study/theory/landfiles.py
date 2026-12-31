"""Surface files for land runs, every 5 min to 03:20: CONUS404's skin temperature over land, the nearest sea's temperature at sea (no land mixed in), its land mask."""
import numpy as np,os; from scipy.ndimage import distance_transform_edt as edt
S='frames11/sfc/ERF_IC_2020_12_28_%02d_00.bin'; os.makedirs('frames_land_sfc',exist_ok=True)
def rd(h):
    a=np.fromfile(S%h,'<f4'); f=a[385:].reshape(5,142,238); T=f[0].copy(); m=f[4]; s=T[tuple(edt(m>.01,return_distances=False,return_indices=True))]; l=T[tuple(edt(m<.99,return_distances=False,return_indices=True))]; f[0]=np.where(m>.5,l,s); return a
F=[rd(h) for h in range(5)]
for t in range(0,205,5):
    h,w=t//60,(t%60)/60; o=((1-w)*F[h]+w*F[h+1]).astype('<f4'); o[:4]=F[h][:4]; o.tofile('frames_land_sfc/ERF_IC_2020_12_28_%02d_%02d.bin'%(h,t%60))
a=np.fromfile('frames_land_sfc/ERF_IC_2020_12_28_00_00.bin','<f4'); assert (a[:4]==np.fromfile(S%0,'<f4')[:4]).all(); x,y=a[4:242],a[242:384]
for t in ('00','03'):
    f=np.fromfile('frames_land_sfc/ERF_IC_2020_12_28_%s_00.bin'%t,'<f4')[385:].reshape(5,142,238); s=np.ix_((y>-89e3)&(y<199e3),(x>-390e3)&(x<187e3)); T,m=f[0][s],f[4][s]>.5; print('%s UTC: land %.0f%% of Domain A, ground %.1f..%.1f mean %.1f K; sea %.1f..%.1f K'%(t,100*m.mean(),T[m].min(),T[m].max(),T[m].mean(),T[~m].min(),T[~m].max()))
R=os.path.expanduser('~/ERF/refs/'); print('rain 0-3 h over Domain A, mean and max mm:',{n:(lambda q:(round(float(q.mean()),2),round(float(q.max()),1)))(np.load(R+'domA_%s_h0_h6.npy'%n)-np.load(R+'domA_%s_h3_h6.npy'%n)) for n in ('mrms','d02')})
