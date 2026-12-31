"""east.py: what happens in the outermost cells of the east wall, lower half (j 5-40), in August's Davies with the buoyancy fixed, against August's NSCBC and the port's Davies with the same settings and files."""
import glob,os,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50); H=os.path.expanduser('~/ERF/')
R={'Aug Davies fixed':'aug/run_davies','Aug NSCBC fixed':'aug/run_nscbc','port Davies same set':'run_A6_davies_aug'}
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def at(a):
    r,h=a; p=min(glob.glob(r+'/plt?????'),key=lambda p:abs(time(p)-3600*h)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); F=[f[1] for f in d.field_list]
    V=['x_velocity','y_velocity','z_velocity','theta','qv','qc','qrain','qsnow','density','pressure','z_phys','precip_accum' if 'precip_accum' in F else 'rain_accum']; return [np.asarray(g[('boxlib',v)]).astype('f4') for v in V]
with Pool(8) as P: D=dict(zip([(n,h) for n in R for h in range(4)],P.map(at,[(r,h) for r in R.values() for h in range(4)])))
s=slice(5,41)
for n in R:
    u,v,w,th,q,qc,qr,qs,rho,p,z,pr=D[n,3]; x=pr[...,0]-D[n,0][-1][...,0]; print('\n== %s | rain mm, cells 88-95: %s'%(n,' '.join('%6.1f'%x[i,s].mean() for i in range(88,96)))); zz=z[48,48]
    print('   by hour in cell 95: '+' '.join('%.1f'%(D[n,h][-1][95,s,0]-D[n,h-1][-1][95,s,0]).mean() for h in (1,2,3)),'| per j (5..40 step 5) %s'%' '.join('%.0f'%x[95,j] for j in range(5,41,5)))
    u,v,w,th,q,qc,qr,qs,rho,p,z,pr=D[n,2]
    print('   2 h, by height: u m/s in cells 85 90 93 94 95 | w cm/s 90 94 95 | theta 90 94 95 | qv g/kg 90 94 95 | cloud+rain g/kg 95 | saturation 95')
    for t in (60,300,700,1500,2500,4000,6000,9000,12000):
        k=np.abs(zz-t).argmin(); m=lambda f,i:f[i,s,k].mean(); T=th[95,s,k]*(p[95,s,k]/1e5)**(287/1004.5); es=611.2*np.exp(17.67*(T-273.15)/(T-29.65)); rh=(q[95,s,k]*(p[95,s,k]-es)/(.622*es)).mean()
        print('   %6.0f m '%zz[k]+' '.join('%6.1f'%m(u,i) for i in (85,90,93,94,95))+' | '+' '.join('%7.1f'%(100*m(w,i)) for i in (90,94,95))+' | '+' '.join('%6.1f'%m(th,i) for i in (90,94,95))+' | '+' '.join('%5.2f'%(1e3*m(q,i)) for i in (90,94,95))+' | %5.2f | %3.0f%%'%(1e3*(m(qc,95)+m(qr,95)),100*rh))
