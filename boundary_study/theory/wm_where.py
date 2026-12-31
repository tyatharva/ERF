"""wm_where.py: where the wind-aware wall loses to the plain wall and Davies: error against the known answer by height and by distance from each wall, perfect and moved driving data, hours 1 2 3; and box-mean surface pressure."""
import glob,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50); V=('x_velocity','y_velocity','theta','pressure','z_phys')
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def at(a):
    R,t=a; p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-t)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); q={v:np.asarray(g[('boxlib',v)]).astype('f8') for v in V}; return {v:x[32:80,31:79] for v,x in q.items()} if q['theta'].shape[0]==128 else q
S={'perfect':('b3_davies_tuned','b3_wall_only','b3_nscbc_modal','b3_nscbc_char','wm_a_perfect'),'moved':('b3m_davies_tuned','b3m_wall_only','b3m_flather','wm_a_mv')}
if __name__=='__main__':
    J=[('run_b3_big',3600*(1+h)) for h in (1,2,3)]+[('run_'+r,3600*h) for v in S.values() for r in v for h in (1,2,3)]
    with Pool(8) as P: D=dict(zip(J,P.map(at,J,chunksize=1)))
    z=D[J[0]]['z_phys'][0,0]; B=[(0,1e3),(1e3,3e3),(3e3,6e3),(6e3,1e4),(1e4,1.6e4)]; i=np.arange(48); X,Y=np.meshgrid(i,i,indexing='ij'); Q=np.minimum(np.minimum(X,47-X),np.minimum(Y,47-Y)); mid=Q>=10
    for k,v in S.items():
        for h in (1,3):
            T=D['run_b3_big',3600*(1+h)]; print('%s data, %d h | wind error middle by height km %s | theta middle, same | wind error 0-10 km in the 5 cells at W E S N | mean ps error hPa, W-E, S-N'%(k,h,' '.join('%g-%g'%(a/1e3,b/1e3) for a,b in B)))
            for r in v:
                q=D['run_'+r,3600*h]; e=(q['x_velocity']-T['x_velocity'])**2+(q['y_velocity']-T['y_velocity'])**2; t=(q['theta']-T['theta'])**2; f=lambda a,m,b:np.sqrt(a[m][:,(z>=b[0])&(z<b[1])].mean()); p=(q['pressure']-T['pressure'])[...,0]/100
                print('  %-18s | %s | %s | %s | %+.2f %+.2f %+.2f'%(r,' '.join('%5.2f'%f(e,mid,b) for b in B),' '.join('%4.2f'%f(t,mid,b) for b in B),' '.join('%5.2f'%f(e,m,(0,1e4)) for m in (X<5,X>42,Y<5,Y>42)),p.mean(),p[:5].mean()-p[-5:].mean(),p[:,:5].mean()-p[:,-5:].mean()))
