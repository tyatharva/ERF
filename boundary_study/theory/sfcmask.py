import numpy as np
a=np.fromfile('frames_dry/sfc/ERF_IC_2020_12_28_01_00.bin','<f4'); x=a[4:242]; y=a[242:384]; f=a[385:].reshape(5,142,238)
for nm,X0,X1,Y0,Y1 in (('small, now',-417e3,-129e3,-117e3,171e3),('big',-441e3,135e3,-138e3,246e3),('small in big',-297e3,-9e3,-90e3,198e3)):
    s=np.ix_((y>=Y0)&(y<=Y1),(x>=X0)&(x<=X1)); print('%-13s SST %.1f..%.1f K; cells counted as land %.1f%%'%(nm,f[0][s].min(),f[0][s].max(),100*(f[4][s]>.5).mean()))
