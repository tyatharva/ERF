"""The hourly files of b3/frames_hr, smoothed in the horizontal to about 30 km, as if from a global model: b3/frames_co.  Box mean over 11 x 11 cells (33 km), twice would be more than
ERA5 does; edges take the nearest value.  Density and theta are smoothed at fixed height, so the smoothed column stays in balance to first order.  Surface files unchanged.  The start file is
the truth's own (the decks keep b3/frames for it)."""
import numpy as np,os,glob; from scipy.ndimage import uniform_filter; from multiprocessing import Pool
os.makedirs('b3/frames_co',exist_ok=True)
def one(p):
    a=np.fromfile(p,'<f4'); nx,ny,nz,nd=a[:4].view('<i4'); n=nx*ny*nz*nd; f=a[-n:].reshape(nd,nz,ny,nx); s=f.std(axis=(2,3)); f[:]=uniform_filter(f,(0,0,11,11),mode='nearest'); a.tofile('b3/frames_co/'+os.path.basename(p)); return (f.std(axis=(2,3))/np.maximum(s,1e-30))[[1,2,3,4,5],20]
with Pool(8) as P: R=P.map(one,sorted(glob.glob('b3/frames_hr/*.bin')))
print(len(R),'files; spread left at level 20 for u v w theta qv:',np.round(np.mean(R,0),2))
