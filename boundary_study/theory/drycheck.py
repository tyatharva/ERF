import numpy as np
n=4+2*238*142+238+142+46
for t in ('00_00','01_35','03_00'):
    a,b=[np.fromfile('%s/3d/ERF_IC_2020_12_28_%s.bin'%(d,t),'<f4') for d in ('frames_moved','frames_dry')]; assert len(a)==len(b)
    A,B=[x[n:].reshape(11,46,142,238).astype('f8') for x in (a,b)]; r=A[0]*(1+.608*A[5])/(1+A[5]*461.505/287)
    print(t,'header same',(a[:n]==b[:n]).all(),'| other 10 fields same',(A[1:]==B[1:]).all(),'| density against exact, largest rel. error %.1e'%np.abs(B[0]/r-1).max(),'| mean change near surface %.2f%%'%(100*(B[0]/A[0]-1)[1].mean()))
