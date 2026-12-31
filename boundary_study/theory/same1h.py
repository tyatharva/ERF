"""same1h.py: does the MYNN fix change an ordinary hour?  December, tuned Davies, 1 h: old program twice, fixed program once; and wind-aware NSCBC, Gulf, 2 h.  Root mean square difference of the wind (vector) and theta below 10 km."""
import glob,numpy as np,yt; yt.set_log_level(50)
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def L(r,h): p=min(glob.glob(r+'/plt?????'),key=lambda p:abs(time(p)-3600*h)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); z=np.asarray(g[('boxlib','z_phys')])[2,2]; return [np.asarray(g[('boxlib',v)]).astype('f8')[...,z<1e4] for v in ('x_velocity','y_velocity','theta')],time(p)
f=lambda a,b:(np.sqrt(((a[0]-b[0])**2+(a[1]-b[1])**2).mean()),np.sqrt(((a[2]-b[2])**2).mean()))
for n,h,R in (('December, tuned Davies',1,('run_c4_d_davies_h1','run_rp_d_davies_CB','run_rp_d_davies_MX')),('Gulf, wind-aware NSCBC',2,('run_c4_g_wind_h1','run_rp_g_wind_CB','run_rp_g_wind_MX'))):
    D=[L(r,h) for r in R]; print(n,h,'h',[round(d[1]) for d in D]); [print('   %-34s wind %.5f m/s, theta %.5f K'%((t,)+f(D[i][0],D[j][0]))) for t,i,j in (('old against old, run twice',0,1),('fixed against old',0,2),('fixed against old, second run',1,2))]
