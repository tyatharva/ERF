"""Near-wall profiles: model minus driving data of the normal wind (outward +) and theta by distance from each wall, at some heights, 1 h."""
import numpy as np,sys
exec(open('theory/balance.py').read().split("M=[run(p)")[0].split('"""',2)[2]); R=''
F=frame('frames_dry/3d/ERF_IC_2020_12_28_01_00.bin'); 
for name in ('run_AB_wall_only','run_A6_davies_aug'):
    m=run(name+'/plt04816'); z=m['z_phys'][48,48]; Q=np.stack(np.meshgrid(z,yc,xc,indexing='ij'),-1); I=lambda c:RI((F[2],F[1],F[0]),F[3][c])(Q).transpose(2,1,0); D={'x_velocity':I(1),'y_velocity':I(2),'theta':I(4)}
    print(name,'| cells from wall 0 1 2 3 5 8 12 18 25'); c=[0,1,2,3,5,8,12,18,25]
    for w in 'WESN':
        ax=0 if w in 'WE' else 1; sg=1 if w in 'EN' else -1; vn='x_velocity' if ax==0 else 'y_velocity'
        for zt in (3000,8000,12000,14000,16000):
            k=np.abs(z-zt).argmin(); f=lambda n:np.take((m[n]-D[n])[...,k],[(q if sg<0 else 95-q) for q in c],ax).mean(1-ax); dn=np.take(D[vn][...,k],[0 if sg<0 else 95],ax).mean()
            print('  %s %5.0f m wind out %+5.1f | dun '%(w,z[k],sg*dn),' '.join('%+5.1f'%(sg*v) for v in f(vn)),'| dtheta',' '.join('%+5.1f'%v for v in f('theta')),'| w',' '.join('%+4.1f'%v for v in np.take(m['z_velocity'][...,k],[(q if sg<0 else 95-q) for q in c],ax).mean(1-ax)))
