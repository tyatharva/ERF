"""Surface and boundary layer against the UCSB WRF run, sea cells of the 76 x 76 interior, hours 1 2 3: what ERF's lowest levels imply and what WRF reports.  ERF's own fluxes are not in
the plotfiles, so bulk values are worked out the same way for both from 10-25 m wind, air and sea temperature (neutral, Charnock), and WRF's own are shown to test that."""
import numpy as np; src=open('theory/rainwater.py').read().split("M={'WRF d02'")[0].split('"""',2)[2]; exec(src.replace("import numpy as np,yt,os,sys","import numpy as np,yt,os,sys"))
sfc=lambda h:np.fromfile('frames_dry/sfc/ERF_IC_2020_12_28_0%d_00.bin'%h,'<f4')[385:].reshape(5,142,238).astype('f8')
qs=lambda T,p:.98*.622*611.2*np.exp(17.67*(T-273.15)/(T-29.65))/(p-611.2*np.exp(17.67*(T-273.15)/(T-29.65)))
def bulk(U,z,th,qv,Ts,p):
    us=.035*U
    for _ in range(8): z0=.0185*us**2/9.81+1.6e-6/np.maximum(us,1e-3); us=.4*U/np.log(z/z0)
    zq=1e-4; c=.4*us/np.log(z/zq); r=p/(287*Ts); return us,1.2e0*0+r*1004.5*c*(Ts*(1e5/p)**.2857-th),r*2.5e6*c*(qs(Ts,p)-qv)
print('%-22s %6s %6s %6s %6s %7s %7s %6s'%('','wind','theta','qv','SST','heat','evap','u*'))
for h in (1,2,3):
    sst=RI((ys,xs),sfc(h)[0])(P); sea=G(np.asarray(f['XLAND'][0][s]).astype('f8'))>1.99; m=lambda a:a[sea].mean()
    d=yt.load('run_PG_wall_only/'+('','plt04816','plt09616','plt14416')[h]); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda n:np.asarray(g[('boxlib',n)]).astype('f8')[10:86,10:86,0]
    U=np.hypot(A('x_velocity'),A('y_velocity')); us,H,E=bulk(U,A('z_phys'),A('theta'),A('qv'),sst,A('pressure')+150); print('%d h ERF   12 m, bulk   %6.2f %6.2f %6.2f %6.2f %7.1f %7.1f %6.3f'%(h,m(U),m(A('theta')),1e3*m(A('qv')),m(sst),m(H),m(E),m(us)))
    u=V('U',h) if 0 else None; pp=f['U'][(h,0,s[0],slice(s[1].start,s[1].stop+1))].filled().astype('f8'); vv=f['V'][(h,0,slice(s[0].start,s[0].stop+1),s[1])].filled().astype('f8'); Uw=G(np.hypot(.5*(pp[:,1:]+pp[:,:-1]),.5*(vv[1:]+vv[:-1]))); z1=G(((V('PH',h)+V('PHB',h))[:2]).mean(0)/9.81); th=G(V('T',h)[0]+300)/(1+1.608*G(V('QVAPOR',h)[0])); q=G(V('QVAPOR',h)[0]); ts=G(V('TSK',h)); ps=G(V('PSFC',h)); us,H,E=bulk(Uw,z1,th,q,ts,ps)
    print('    WRF %4.0f m, bulk   %6.2f %6.2f %6.2f %6.2f %7.1f %7.1f %6.3f'%(z1.mean(),m(Uw),m(th),1e3*m(q),m(ts),m(H),m(E),m(us))); print('    WRF its own fluxes %27s %7.1f %7.1f %6.3f  PBL height %.0f m'%('',m(G(V('HFX',h))),m(G(V('LH',h))),m(G(V('UST',h))),m(G(V('PBLH',h)))))
