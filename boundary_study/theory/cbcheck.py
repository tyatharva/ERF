"""cbcheck.py: reads the runs of tools/check_cb.sh."""
import glob,numpy as np,yt; yt.set_log_level(50); V=('x_velocity','theta','qv','pressure')
def rd(n): p=sorted(glob.glob('t/cb_%s/plt?????'%n))[-1]; d=yt.load(p); c=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return float(d.current_time),{v:np.asarray(c[('boxlib',v)]).astype('f8') for v in V}
for a,b in (('wind_WM','wind_CB'),('dav_WM','dav_CB')): x,y=rd(a),rd(b); print('%s against %s at %g s: rms wind %.5f m/s, theta %.5f K, qv %.1e'%(a,b,x[0],*[np.sqrt(((x[1][v]-y[1][v])**2).mean()) for v in V[:3]]))
t,q=rd('comb'); print('combined at %g s: largest wind %.0f m/s, mean surface pressure %.2f hPa, all finite %s'%(t,np.abs(q['x_velocity']).max(),q['pressure'][...,0].mean()/100,all(np.isfinite(v).all() for v in q.values())))
