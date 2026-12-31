"""why_nscbc.py: where NSCBC's rain is better, and where its water comes from.  96 cells, 0-3 h.  (1) rain by region against radar.  (2) inside 10+ cells: water in the air, rain, and what must have come in
(import + evaporation = rain + change of water in the air).  (3) pressure, temperature and humidity change: rain squeezed out by a falling pressure would show as cooling at unchanged theta."""
import sys,os,glob,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50); H=os.path.expanduser('~/ERF/')
R={'Aug Davies fixed':'aug/run_davies','Aug NSCBC fixed':'aug/run_nscbc','Aug NSCBC plugged':'aug/run_nscbcmass','Aug wall+moist':'aug/run_wall_moist','port Davies':'run_A6_davies_aug','port NSCBC':'run_A6_nscbc_aug','port wall, all fixes':'run_RN_morr'}
for k,v in (('Aug wall fixed','aug/run_wall'),('Aug Davies 5c 90s','aug/run_tuned'),('new Davies tuned','run_96_davies_fl'),('new NSCBC char','run_96_nscbc_char'),('new NSCBC aug','run_96_nscbc_aug'),('new Davies aug','run_96_davies_aug'),('new hybrid','run_96_hybrid'),('new wall 9.4','run_96_wall_fl')):
    if len(glob.glob(v+'/plt?????'))>=4: R[k]=v
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def at(a):
    r,h=a; p=min(glob.glob(r+'/plt?????'),key=lambda p:abs(time(p)-3600*h)); assert abs(time(p)-3600*h)<60,(r,h); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8')
    F=[f[1] for f in d.field_list]; z=A('z_phys')[48,48]; dz=np.gradient(z); rho,q,th,p_=A('density'),A('qv'),A('theta'),A('pressure'); c=sum(A(v) for v in ('qc','qrain','qi','qsnow','qgraup')); T=th*(p_/1e5)**(287/1004.5)
    es=611.2*np.exp(17.67*(T-273.15)/(T-29.65)); rh=q/(.622*es/(p_-es)); s=np.s_[10:-10,10:-10]; k=(z>500)&(z<5000); m=(rho*dz)[s][...,k]; w=lambda x:(x[s][...,k]*m).sum()/m.sum()
    return dict(rain=A('precip_accum' if 'precip_accum' in F else 'rain_accum')[...,0],vap=(rho*q*dz).sum(-1),con=(rho*c*dz).sum(-1),p=w(p_)/100,T=w(T),th=w(th),rh=100*w(rh),mass=(rho*(1+q)*dz).sum(-1)[s].mean())
if __name__=='__main__':
    with Pool(8) as P: D=dict(zip([(n,h) for n in R for h in range(4)],P.map(at,[(r,h) for r in R.values() for h in range(4)])))
    L=np.load; X={n:D[n,3]['rain']-D[n,0]['rain'] for n in R}; X['nested WRF']=L(H+'refs/ocean_d02_h0_h3.npy'); X['radar']=L(H+'refs/ocean_mrms_h0_h3.npy')
    a=np.arange(96); I,J=np.meshgrid(a,a,indexing='ij'); reg={'south quarter':(J<24)&(I<90),'S quarter, 10+ in':(J>=10)&(J<28)&(I>=10)&(I<86),'east wall, lower half':(I>=90)&(J<48),'west 10-19':(I>=10)&(I<20)&(J>=10)&(J<86),'middle 36':(I>=30)&(I<66)&(J>=30)&(J<66),'NE streak':(I>=42)&(I<62)&(J>=66)&(J<86)}
    print('%-22s '%'rain 0-3 h, mm'+' | '.join(reg)+' | area over 12 mm (10+ in)'); 
    for n,x in X.items(): print('%-22s '%n+' | '.join('%6.2f'%x[m].mean() for m in reg.values())+' | %4.1f%%'%(100*(x[10:-10,10:-10]>12).mean()))
    s=np.s_[10:-10,10:-10]; print('\ninside 10+ cells, mm of water by hour (1, 2, 3): rain | change in vapour | change in cloud+rain+snow aloft | so came in (with evaporation)')
    for n in R:
        g=lambda k,h:(D[n,h][k]-D[n,h-1][k])[s].mean(); print('%-22s '%n+' | '.join(' '.join('%+5.2f'%f(h) for h in (1,2,3)) for f in (lambda h:g('rain',h),lambda h:g('vap',h),lambda h:g('con',h),lambda h:g('rain',h)+g('vap',h)+g('con',h)))+' | 3 h total: rain %.2f, came in %.2f'%(sum(g('rain',h) for h in (1,2,3)),sum(g('rain',h)+g('vap',h)+g('con',h) for h in (1,2,3))))
    print('\n0.5-5 km mean, hours 0 1 2 3: pressure hPa | temperature K | theta K | relative humidity %')
    for n in R: print('%-22s '%n+' | '.join(' '.join('%7.2f'%D[n,h][k] for h in range(4)) for k in ('p','T','th','rh')))
