"""The prediction of note 15 on the 48-cell runs: warm surplus (mean theta departure 1-10 km), and mean rain in the outer 5 cells and the middle; mass drift."""
import numpy as np
exec(open('theory/balance.py').read().split("M=[run(p)")[0].split('"""',2)[2]); R=''; import glob
def T(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
i=np.arange(48); xc=-345e3+3e3*(i+.5); yc=-45e3+3e3*(i+.5); G={h:frame('frames_dry/3d/ERF_IC_2020_12_28_0%d_00.bin'%h) for h in (1,2,3)}; s=np.s_[10:38,10:38]
print('%-14s | mean theta departure 1-10 km, K, 1 2 3 h | rain 0-3 h: outer 5 cells, middle 28 | rms w at 5 km | mean pressure at 100 m from driving, hPa 1 2 3 h'%'')
for n in 'wall_only davies_aug davies_tuned nscbc_hybrid nscbc_modal nscbc_aug davies_wrf nscbc_char nscbc_paper open_outflow'.split():
    o=[];pp=[]
    for h in (1,2,3):
        p=min(glob.glob('run_48_%s/plt?????'%n),key=lambda q:abs(T(q)-3600*h)); m=run(p); z=m['z_phys'][5,5]; Q=np.stack(np.meshgrid(z,yc,xc,indexing='ij'),-1); I=lambda f:RI((G[h][2],G[h][1],G[h][0]),f)(Q).transpose(2,1,0); K=(z>1e3)&(z<1e4); w=m['density'].mean((0,1))[K]*np.gradient(z)[K]; o.append(((m['theta']-I(G[h][3][4]))[s][...,K].mean((0,1))*w).sum()/w.sum())
        F=G[h][3]; pd=I(np.log(1e5*(287*F[0]*F[4]*(1+1.608*F[5])/1e5)**1.4)); k=np.abs(z-100).argmin(); pp.append((m['pressure']-np.exp(pd))[s][...,k].mean()/100)
    d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); r=np.asarray(g[('boxlib','precip_accum')])[...,0]; e=np.ones((48,48),bool); e[5:-5,5:-5]=False; k=np.abs(z-5000).argmin()
    print('%-14s | '%n+' '.join('%+5.2f'%v for v in o)+' | %.2f %.2f | %.2f | '%(r[e].mean(),r[s].mean(),m['z_velocity'][s][...,k].std())+' '.join('%+5.2f'%v for v in pp))
