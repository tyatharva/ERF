import numpy as np
f=lambda d,h,m:np.fromfile('b3/%s/ERF_IC_2020_12_28_%02d_%02d.bin'%(d,h,m),'<f4')[4:]
for a,b in (('t_faded','frames_hr'),('t_moved','frames_mv')): print(a,b,'largest difference',max(np.abs(f(a,h,m)-f(b,h,m)).max() for h,m in ((1,0),(1,30),(2,25),(3,55))))
