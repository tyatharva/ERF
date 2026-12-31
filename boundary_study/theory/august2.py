"""The ring of rain in August's Davies: which walls, when, how fast air converges there; and the 13 hPa the August code loses in the first hour: air leaving, or a start out of balance?"""
import glob,os,numpy as np,yt; yt.set_log_level(50); H=os.path.expanduser('~/')
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
for n,R in ({'Aug Davies':H+'ERF/run_M_davies','fixed Davies':'aug/run_davies','fixed NSCBC':'aug/run_nscbc'} if os.path.isdir('aug/run_davies') else {}).items():
    P=sorted(glob.glob(R+'/plt?????'),key=time); r0=0
    for h in range(4):
        d=yt.load(min(P,key=lambda q:abs(time(q)-3600*h))); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8'); z=A('z_phys')[48,48]; e=np.r_[0,.5*(z[1:]+z[:-1]),19002.6]; dz=np.diff(e); rho=A('density')*(1+A('qv')+A('qc')); M=(rho*dz).sum(-1); p=A('pressure'); s=np.s_[10:-10,10:-10]; t=lambda q:q[s].mean()
        r=A('precip_accum' if ('boxlib','precip_accum') in d.field_list else 'rain_accum')[...,0]; dr=r-r0; r0=r; w=A('z_velocity'); k=np.abs(z-1500).argmin()
        W={'W':np.s_[:5,10:-10],'E':np.s_[-5:,10:-10],'S':np.s_[10:-10,:5],'N':np.s_[10:-10,-5:]}
        print('%-10s %d h | column mass %.1f kg/m2 (%.1f hPa) p first cell %.1f, last cell %.1f hPa; first minus last minus weight %+.2f hPa | rain this hour W E S N %s | w at 1.5 km %s m/s'%(n,h,t(M),t(M)*9.81/100,t(p[...,0])/100,t(p[...,-1])/100,(t(p[...,0])-t(p[...,-1])-9.81*t((rho*dz)[...,1:-1].sum(-1)+.5*rho[...,0]*dz[0]+.5*rho[...,-1]*dz[-1]))/100,' '.join('%5.1f'%dr[q].mean() for q in W.values()),' '.join('%+.2f'%w[q][...,k].mean() for q in W.values())))
