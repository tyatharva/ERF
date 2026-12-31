"""fdrim.py: density less its target at 1 h by cell from the wall (target = the file + the correction the start got when it was balanced), runs of check_fd.sh."""
import sys; sys.argv=['x','d']; exec(open('theory/fdmass.py').read().split("for h in (0,1):")[0])
f0,z,_=full('hours',0); f1,_,_=full('hours',1); K=z<1e4; dz=np.gradient(z); i=np.arange(64); E=np.minimum.reduce(np.meshgrid(np.minimum(i,63-i),np.minimum(i,63-i)))
T=f1[0]+(rd(at('t/fd_bare',0))('density')-f0[0]); tz=lambda th,rho:th
for n,R in (('bare','t/fd_bare'),('full','t/fd_full'),('full 240 s','t/fd_full_240s'),('full + outlet','t/fd_full_outlet'),('tuned + outlet','run_c4_d_davies_h1')):
    a=rd(at(R,1)); d=a('density')-T; m=(d*dz).sum(-1); th=a('theta')-f1[4]
    print('%-15s column mass, kg/m2, %s | rms density under 10 km, 1e-5: %s | mean theta departure, K: %s'%(n,' '.join('%d:%+.2f'%(e,m[E==e].mean()) for e in (0,1,2,3,4,8,20)),' '.join('%d:%.0f'%(e,1e5*np.sqrt((d[E==e][:,K]**2).mean())) for e in (0,1,2,3,4,8,20)),' '.join('%d:%+.3f'%(e,th[E==e][:,K].mean()) for e in (0,2,4,20))))
