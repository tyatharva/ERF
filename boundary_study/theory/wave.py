"""The wave aloft: w and theta departure by scale, height and time, from the short checks to 3 h; which way its energy goes (p'w'); map at 14 km."""
import numpy as np
exec(open('theory/balance.py').read().split("M=[run(p)")[0].split('"""',2)[2])
R=''; P=[('t/ab_wall_only/plt00000',0),('t/ab_wall_only/plt00100',64/3600),('t/ab_nscbc_paper/plt00600',439/3600),('run_AB_wall_only/plt04816',1.),('run_AB_wall_only/plt09616',2.),('run_AB_wall_only/plt14416',3.)]
F=[frame('frames_dry/3d/ERF_IC_2020_12_28_0%d_00.bin'%h) for h in range(4)]
from scipy.ndimage import gaussian_filter as gf
z=None; B=np.s_[10:86,10:86]; rms=lambda a:np.sqrt((a[B]**2).mean()); O={}
for p,t in P:
    m=run(p); z=m['z_phys'][48,48] if z is None else z; Q=np.stack(np.meshgrid(z,yc,xc,indexing='ij'),-1); h=min(int(t),2); s=t-h
    I=lambda c:sum(w*RI((f[2],f[1],f[0]),f[3][c])(Q).transpose(2,1,0) for w,f in ((1-s,F[h]),(s,F[h+1])) if w)
    O[t]=(m,I(3),I(4),I(1),I(2))
K=[np.abs(z-t).argmin() for t in (1500,3000,5500,8000,10000,12000,14000,16000,18000)]
print('w rms wider than ~25 km / all: model at 0, 1 min, 7 min, 1h, 2h, 3h | driving data 0h, 1h, 3h | theta departure, same times')
for k in K:
    big=lambda a:gf(a[...,k],3,mode='nearest'); 
    print('%6.0f | '%z[k]+' '.join('%.2f/%.2f'%(rms(big(O[t][0]['z_velocity'])),rms(O[t][0]['z_velocity'][...,k])) for _,t in P)+' | '+' '.join('%.2f/%.2f'%(rms(big(O[t][1])),rms(O[t][1][...,k])) for t in (0,1.,3.))+' | '+' '.join('%5.2f'%rms((O[t][0]['theta']-O[t][2])[...,k]) for _,t in P))
print('energy going up, W/m2 (p departure x w):'); 
for t in (1.,2.,3.):
    m=O[t][0]; pp=m['pressure']-m['pressure'][B].mean((0,1)); pt=gf(m['pressure'],(12,12,0),mode='nearest'); print('  %.0f h '%t,' '.join('%.0fkm %+.1f'%(z[k]/1e3,((m['pressure']-pt)*m['z_velocity'])[...,k][B].mean()) for k in K))
k=np.abs(z-14000).argmin(); print('theta departure at 14 km, 12-cell blocks, x left to right, north on top')
for t in (439/3600,1.,2.):
    e=(O[t][0]['theta']-O[t][2])[...,k]; b=e.reshape(8,12,8,12).mean((1,3)); print(' t=%.2f h'%t); print('\n'.join('   '+' '.join('%+5.1f'%v for v in b[:,j]) for j in range(7,-1,-1)))
e=O[0][2][...,k]; b=(e-e.mean()).reshape(8,12,8,12).mean((1,3)); print(' driving theta itself at 0 h, minus mean'); print('\n'.join('   '+' '.join('%+5.1f'%v for v in b[:,j]) for j in range(7,-1,-1)))
