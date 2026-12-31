import numpy as np
n=4+2*238*142+238+142+46
for t in ('00_00','01_35','03_20'):
    A,B=[np.fromfile('%s/3d/ERF_IC_2020_12_28_%s.bin'%(d,t),'<f4')[n:].reshape(11,46,142,238) for d in ('frames_dry_v1','frames_dry')]
    e=np.abs(B[0,1:].astype('f8')/A[0,1:]-1).max(); print('%s other 10 fields same: %s | density above 0 m, largest change %.0e | 0 m density, mean change %+.2f%%'%(t,(A[1:]==B[1:]).all(),e,100*(B[0,0]/A[0,0]-1).mean()))
