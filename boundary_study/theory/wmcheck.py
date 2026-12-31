"""wmcheck.py: reads the runs of tools/check_wm.sh and the known answer (run_b3_big, one hour ahead)."""
import glob,numpy as np,yt; yt.set_log_level(50); V=('x_velocity','y_velocity','z_velocity','theta','qv','pressure')
def rd(p,cut=False): d=yt.load(p); c=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); q={v:np.asarray(c[('boxlib',v)]).astype('f8') for v in V}; return float(d.current_time),({v:a[32:80,31:79] for v,a in q.items()} if cut else q)
P=lambda n:sorted(glob.glob('t/wm_%s/plt?????'%n)); rms=lambda a,b,v,m=slice(None):np.sqrt(((a[v]-b[v])[m]**2).mean())
a,b=rd(P('off_SW')[-1]),rd(P('off_WM')[-1]); print('option off, old and new program at %g and %g s: rms wind %.5f m/s, theta %.5f K, largest wind %.4f'%(a[0],b[0],rms(a[1],b[1],'x_velocity'),rms(a[1],b[1],'theta'),np.abs(a[1]['x_velocity']-b[1]['x_velocity']).max()))
big={}
for p in glob.glob('run_b3_big/plt?????'):
    h=open(p+'/Header').read().split('\n'); big[round(float(h[2+int(h[1])+1]))]=p
i=np.arange(48); D=np.minimum.reduce(np.meshgrid(np.minimum(i,47-i),np.minimum(i,47-i))); X={}
for n in ('on_3s','on_3s_free','on_075'):
    for p in P(n):
        t,q=rd(p); X[n,round(t)]=q; T=big.get(round(t+3600)); s='%-11s %5.0f s: largest wind %.0f, w %.1f m/s'%(n,t,np.abs(q['x_velocity']).max(),np.abs(q['z_velocity']).max())
        if T: r=rd(T,True)[1]; s+=' | against the known answer: wind all %.2f, middle %.2f, outer 3 cells %.2f m/s; theta outer 3 cells %.2f K; mean surface pressure %+.2f hPa'%(rms(q,r,'x_velocity'),rms(q,r,'x_velocity',D>=10),rms(q,r,'x_velocity',D<3),rms(q,r,'theta',D<3),(q['pressure'][...,0]-r['pressure'][...,0]).mean()/100)
        print(s)
K=lambda n,t:min((k for k in X if k[0]==n),key=lambda k:abs(k[1]-t)); W=lambda a,b,m=slice(None):np.hypot(rms(a,b,'x_velocity',m),rms(a,b,'y_velocity',m))
for a,b in (('on_3s','on_075'),('on_3s','on_3s_free')):
    for t in (600,1170): x,y=K(a,t),K(b,t); print('%s at %d s against %s at %d s: wind %.4f m/s, outer 3 cells %.4f, theta %.4f K | change of wind in 2 s of the same run for scale %.4f'%(a,x[1],b,y[1],W(X[x],X[y]),W(X[x],X[y],D<3),rms(X[x],X[y],'theta'),W(X[a,0],X[x])/x[1]*2))
