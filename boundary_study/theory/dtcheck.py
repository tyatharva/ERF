"""One hour, 48 cells, wall only: how far runs differ from s_h, inner 28 x 28 cells: repeat (noise), buoyancy 2, longer steps; and each against the driving data."""
import numpy as np
exec(open('theory/balance.py').read().split("M=[run(p)")[0].split('"""',2)[2]); import glob; R=''
i=np.arange(48); xc=-345e3+3e3*(i+.5); yc=-45e3+3e3*(i+.5); s=np.s_[10:38,10:38]; G=frame('frames_dry/3d/ERF_IC_2020_12_28_01_00.bin'); last=lambda n:sorted(glob.glob('t/%s/plt?????'%n))[-1]
def rn(n): d=yt.load(last(n)); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); o=run(last(n)); o['rain']=np.asarray(g[('boxlib','precip_accum')]).astype('f8')[...,:1]; return float(d.current_time),o
t0,A=rn('s_h'); z=A['z_phys'][5,5]; Q=np.stack(np.meshgrid(z,yc,xc,indexing='ij'),-1); D={n:RI((G[2],G[1],G[0]),G[3][c])(Q).transpose(2,1,0) for n,c in (('x_velocity',1),('y_velocity',2),('theta',4),('qv',5))}; K=z<1.2e4; r=lambda q:np.sqrt((q[s][...,K]**2).mean())
f=lambda a,b:'%6.3f %6.3f %6.3f'%(np.hypot(r(a['x_velocity']-b['x_velocity']),r(a['y_velocity']-b['y_velocity'])),r(a['theta']-b['theta']),1e3*r(a['qv']-b['qv']))
print('%-8s %6s | %-22s | %-22s | rain mm mean, rms from s_h'%('run','time','from s_h: wind theta qv','from driving data'))
for n in ('s_h','s_h2','s_b2','s_dt15','s_dt3'):
    try: t,B=rn(n)
    except IndexError: print(n,'no output'); continue
    print('%-8s %6.0f | %s | %s | %.3f %.3f'%(n,t,f(B,A),f(B,D),B['rain'][s].mean(),np.sqrt(((B['rain']-A['rain'])[s]**2).mean())))
