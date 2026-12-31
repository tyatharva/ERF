import numpy as np
n=4+2*238*142+238+142+46
def L(d,t): return np.fromfile('%s/3d/ERF_IC_2020_12_28_%s.bin'%(d,t),'<f4')
for t in ('00_00','00_30','03_00'):
    A,B=[L(d,t) for d in ('old/frames_dry_v2','frames_dry')]; a,b=[q[n:].reshape(11,46,142,238).astype('f8') for q in (A,B)]; P=[1e5*(287*f[0,0]*f[4,0]*(1+1.608*f[5,0])/1e5)**1.4/100 for f in (a,b)]; s=np.s_[13:109,13:109]
    print(t,'header same',(A[:n]==B[:n]).all(),'| wind speed change max %.1e m/s'%np.abs(np.hypot(a[1],a[2])-np.hypot(b[1],b[2])).max() if t.endswith('00') else '| 0 m pressure in our box, min and range hPa: before %.1f %.1f, now %.1f %.1f'%(P[0][s].min(),np.ptp(P[0][s]),P[1][s].min(),np.ptp(P[1][s])),'| other fields same',all((a[k]==b[k]).all() for k in range(3,11)) if t.endswith('00') else '')
