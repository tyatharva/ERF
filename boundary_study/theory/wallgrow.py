"""How the up- and downdraught in the first cells of the walls starts: wall-mean w, normal-wind departure (outward) and theta departure in cells 0-4."""
import numpy as np,os
exec(open('theory/balance.py').read().split("M=[run(p)")[0].split('"""',2)[2]); R=''
F=[frame('frames_dry/3d/ERF_IC_2020_12_28_0%d_00.bin'%h) for h in range(4)]
P=[('t/ab_wall_only/plt00000',0),('t/ab_wall_only/plt00100',64),('t/ab_nscbc_paper/plt00600',439),('run_AB_wall_only/plt04816',3600),('run_AB_wall_only/plt09616',7200),('run_AB_wall_only/plt14416',10800)]
for p,t in P:
    if not os.path.exists(p): print('no',p); continue
    m=run(p); z=m['z_phys'][48,48]; Q=np.stack(np.meshgrid(z,yc,xc,indexing='ij'),-1); h=min(t//3600,2); s=t/3600-h; I=lambda c:sum(w*RI((f[2],f[1],f[0]),f[3][c])(Q).transpose(2,1,0) for w,f in ((1-s,F[h]),(s,F[h+1])))
    D={'x_velocity':I(1),'y_velocity':I(2),'theta':I(4)}; print(p,'t=%d s'%t)
    for w in 'WS':
        ax=0 if w=='W' else 1; vn='x_velocity' if ax==0 else 'y_velocity'
        for zt in (1000,5500,8000,10000,12000,14000,16000):
            k=np.abs(z-zt).argmin(); q=lambda a:' '.join('%+5.2f'%v for v in np.take(a[...,k],range(5),ax).mean(1-ax))
            print('  %s %5.0f m | w %s | dun %s | dtheta %s'%(w,z[k],q(m['z_velocity']),q(-(m[vn]-D[vn])),q(m['theta']-D['theta'])))
