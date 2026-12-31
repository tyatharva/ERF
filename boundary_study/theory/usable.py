"""Known-answer test, error by distance from the walls, 3 h (and mean of 1-3 h): wind (m/s, 0-10 km), rain 0-3 h: model/truth and rms mm.  Which cells of a 48 x 48 forecast can be used?"""
import sys; sys.argv=['x','run_b3_big']; src=open('b3/score.py').read(); exec(src[:src.index("print('%-16s %4s")])
i=np.arange(48); D=np.minimum.reduce(np.broadcast_arrays(i[:,None],i[None],47-i[:,None],47-i[None])); B=[(0,1),(1,3),(3,5),(5,10),(10,24)]; M=[(D>=a)&(D<b) for a,b in B]; c=lambda q:q[32:80,31:79]; tr=(c(T[3]['precip_accum'])-c(T[0]['precip_accum']))[...,0]
print('%-13s | wind error m/s at 3 h by cells from the wall 0 1-2 3-4 5-9 10-23 | mean of 1 2 3 h | rain model/truth | rain rms mm | cells of 2304 with wind error under 1 m/s'%'')
for n in 'wall_only davies_aug davies_tuned davies_wrf nscbc_hybrid nscbc_modal nscbc_char'.split():
    e=[]
    for h in (1,2,3):
        x0,m=load(at('run_b3_'+n,h*3600)); e.append((((m['x_velocity']-c(T[h]['x_velocity']))**2+(m['y_velocity']-c(T[h]['y_velocity']))**2)[...,K]).mean(-1))
    r=m['precip_accum'][...,0]; f=lambda q:' '.join('%4.2f'%v for v in q); print('%-13s | '%n+' | '.join((f([np.sqrt(e[2][k].mean()) for k in M]),f([np.sqrt(np.mean(e,0)[k].mean()) for k in M]),f([r[k].mean()/tr[k].mean() for k in M]),f([np.sqrt(((r-tr)[k]**2).mean()) for k in M]),'%d'%(np.sqrt(np.mean(e,0))<1).sum())))
