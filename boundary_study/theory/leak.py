"""leak.py: how much rain a falling pressure squeezes out by itself.  Each cell of the August start and hour states is taken at NSCBC's and at Davies' domain-mean pressure change in hour 1, theta kept (adiabatic);
vapour above saturation with respect to water falls out, latent heat returned.  Compared with the vapour NSCBC lost against Davies."""
import glob,numpy as np,yt; yt.set_log_level(50)
d=yt.load('aug/run_davies/plt04816'); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8')[10:-10,10:-10]
p,th,q,r=A('pressure'),A('theta'),A('qv'),A('density'); z=A('z_phys')[40,40]; dz=np.gradient(z); cl=A('qc'); K=287/1004.5
def sat(T,p): e=611.2*np.exp(17.67*(T-273.15)/(T-29.65)); return .622*e/(p-e)
def squeeze(f):
    P=p*f; t=th.copy(); w=q.copy()
    T=t*(P/1e5)**K
    for _ in range(8): s=sat(T,P); c=(w-s)/(1+2.5e6**2*s/(1004.5*461.5*T**2)); c=np.maximum(c,0); w-=c; T+=2.5e6/1004.5*c
    return ((q-w)*r*dz).sum(-1).mean()
b=squeeze(1.)
for x in (5,10,14.5,20): print('pressure down %4.1f hPa of 750: %.2f mm of water squeezed out (column mean, cells 10+ in)'%(x,squeeze(1-x/750.)-b))
