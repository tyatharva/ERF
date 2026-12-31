"""At one time: rms departures from the driving data 10+ cells from the walls, by height, and wall-mean w in the first cell. compare1h.py <plt> <hour> LABEL=RUN..."""
import numpy as np,sys
exec(open('theory/balance.py').read().split("M=[run(p)")[0].split('"""',2)[2]); R=''; h=int(sys.argv[2]); G=frame('frames_dry/3d/ERF_IC_2020_12_28_0%d_00.bin'%h)
L=[a.split('=') for a in sys.argv[3:]]; M={n:run(r+'/'+sys.argv[1]) for n,r in L}; z=M[L[0][0]]['z_phys'][48,48]; Q=np.stack(np.meshgrid(z,yc,xc,indexing='ij'),-1); D={n:RI((G[2],G[1],G[0]),G[3][c])(Q).transpose(2,1,0) for n,c in (('x_velocity',1),('y_velocity',2),('theta',4),('qv',5))}
print('rms departure from the driving data, 10+ cells in: '+', '.join(n for n,_ in L)); r=lambda q:np.sqrt((q[B]**2).mean())
for zt in (100,1500,3000,5500,8000,10000,12000,14000,16000,18000):
    k=np.abs(z-zt).argmin(); f=lambda m:(np.hypot(r((m['x_velocity']-D['x_velocity'])[...,k]),r((m['y_velocity']-D['y_velocity'])[...,k])),r((m['theta']-D['theta'])[...,k]),1e3*r((m['qv']-D['qv'])[...,k]),r(m['z_velocity'][...,k])); e=[f(M[n]) for n,_ in L]
    w=lambda m:(m['z_velocity'][0,:,k].mean(),m['z_velocity'][:,0,k].mean(),m['z_velocity'][-1,:,k].mean(),m['z_velocity'][:,-1,k].mean())
    print('%6.0f | wind '%z[k]+' '.join('%5.2f'%q[0] for q in e)+' | theta '+' '.join('%5.2f'%q[1] for q in e)+' | qv '+' '.join('%4.2f'%q[2] for q in e)+' | w '+' '.join('%4.2f'%q[3] for q in e)+' | wall w W S E N: '+' ; '.join('%+5.2f %+5.2f %+5.2f %+5.2f'%w(M[n]) for n,_ in L))
