import numpy as np
a=np.fromfile('/home/atyagi/ERF-port-runs/frames_dry/sfc/ERF_IC_2020_12_28_01_00.bin','<f4'); nx,ny,nz,nd=a[:4].view('<i4'); print(nx,ny,nz,nd); f=a[4+nx+ny+1:].reshape(nd,ny,nx); x=a[4:4+nx]; y=a[4+nx:4+nx+ny]; s=np.ix_((y>=-117e3)&(y<=171e3),(x>=-417e3)&(x<=-129e3))
for q in range(nd): v=f[q][s]; print('field',q,'min %.4g median %.4g max %.4g'%(v.min(),np.median(v),v.max()))
