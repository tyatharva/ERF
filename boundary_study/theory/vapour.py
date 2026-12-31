"""vapour.py: who supplies the water of the false rain in the outermost east column of August's Davies?  Rows 5-40, cells 90-95, at hours 1 2 3, from saved output.  mm an hour, whole column:
rain (from the hourly totals; the hours on both sides of the snapshot) | zone: sum of rho F g (qv of the driving file - qv) dz, F = weight / tau as in realbdy_compute_relaxation, g = 1 - a/2 + a^2/6, a = F dt (three-stage step) |
wind: - rho (u dq/dx + v dq/dy + w dq/dz) dz, upstream | change: vapour in the column, over the hours on both sides.  Balance: rain = zone + wind - change, if the snapshot stands for the hour.
Check of the reader: at hour 0 the model's qv must equal the file's, interpolated here the same way."""
import glob,numpy as np,yt; from multiprocessing import Pool; from scipy.interpolate import RegularGridInterpolator as RI; yt.set_log_level(50)
R=(('August Davies, 10 cells 7.5 s','aug/run_davies','frames11',10,7.5,.75),('no mass controller','aug/run_davies_nomass','frames11',10,7.5,.75),('port, 10 cells 7.5 s','run_96_davies_aug','frames_dry',10,7.5,3.),('port, 5 cells 90 s','run_96_davies_fl','frames_dry',5,90.,3.)); s=slice(5,41); D=3e3; C=range(90,96)
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def one(a):
    (n,r,f,W,tau,dt),h=a; p=min(glob.glob(r+'/plt?????'),key=lambda p:abs(time(p)-3600*h))
    if abs(time(p)-3600*h)>60: return n,h,None
    d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); V=[q[1] for q in d.field_list]; A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8')
    u,v,w,q,rho,Z=[A(k) for k in ('x_velocity','y_velocity','z_velocity','qv','density','z_phys')]; rain=A('precip_accum' if 'precip_accum' in V else 'rain_accum')[...,0]; zp=Z[48,48]; dz=np.gradient(zp)
    b=np.fromfile('%s/3d/ERF_IC_2020_12_28_%02d_00.bin'%(f,h),'<f4',offset=16).astype('f8'); k=238*142; x,y,z=b[2*k:2*k+238],b[2*k+238:2*k+380],b[2*k+380:2*k+426]; F=b[2*k+426:].reshape(11,46,142,238)
    X=-417e3+D*(np.arange(96)+.5); Y=-117e3+D*(np.arange(96)+.5); Q=RI((z,y,x),F[5],bounds_error=False,fill_value=None)(np.stack(np.meshgrid(np.clip(zp,z[0],z[-1]),Y,X,indexing='ij'),-1)).transpose(2,1,0)
    o={}
    for i in C:
        xi=max(0,(W-(95-i)-.5)/W); K=xi*xi/tau; e=K*dt; zone=K*(1-e/2+e*e/6)*rho[i]*(Q[i]-q[i])*dz*3600
        gx=np.where(u[i]>0,q[i]-q[i-1],(q[min(i+1,95)]-q[i]))/D; gy=np.where(v[i]>0,q[i]-np.roll(q[i],1,0),np.roll(q[i],-1,0)-q[i])/D; up=np.gradient(q[i],zp,axis=-1); wind=lambda c:(-rho[i]*c*dz*3600)[s].sum(-1).mean()
        o[i]=(rain[i,s].mean(),zone[s].sum(-1).mean(),wind(u[i]*gx+v[i]*gy),wind(w[i]*up),(rho[i]*q[i]*dz)[s].sum(-1).mean(),np.sqrt(((Q[i]-q[i])[s][:,zp<5e3]**2).mean())*1e3,(zone[s]*(zone[s]>0)).sum(-1).mean(),zone[s].sum(-1))
    return n,h,o
if __name__=='__main__':
    with Pool(8) as P: T={(n,h):o for n,h,o in P.map(one,[(r,h) for r in R for h in range(4)],chunksize=1)}
    for n,*_ in R:
        print('== %s | start: model qv against the file, rms g/kg below 5 km, cells 90 95: %.4f %.4f'%(n,T[n,0][90][5],T[n,0][95][5])); print('   hour cell |  rain | zone | wind sideways, up/down | change | rain - (zone + wind - change) | zone / rain')
        for h in (1,2,3):
            if T[n,h] is None: continue
            for i in (95,94,92):
                a=T[n,h][i]; e=h+1 if T.get((n,h+1)) else h; L=[T[n,k][i] for k in (h-1,h,e)]; m=e-h+1; rn=(L[2][0]-L[0][0])/m; ch=(L[2][4]-L[0][4])/m; print('   %d    %d   | %5.1f | %+6.1f | %+7.1f %+7.1f | %+5.1f | %+6.1f | %s'%(h,i,rn,a[1],a[2],a[3],ch,rn-(a[1]+a[2]+a[3]-ch),'%.2f'%(a[1]/rn) if rn>1 else '-'))
