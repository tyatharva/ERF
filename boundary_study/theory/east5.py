import glob,numpy as np,yt; yt.set_log_level(50)
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
for n,R in (('with controller','aug/run_davies'),('without','aug/run_davies_nomass')):
    o=[]
    for h in (0,1):
        p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-3600*h)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda v:np.asarray(g[('boxlib',v)]).astype('f8'); o.append((A('rain_accum')[...,0],A('pressure'),A('density'),A('z_phys')))
    x=o[1][0]-o[0][0]; m=lambda k:(o[k][2][10:-10,10:-10]*np.gradient(o[k][3][48,48])).sum(-1).mean()
    print('%-16s 1 h at %.0f s | east wall cell 95, j 5-40: rain %.1f mm; next cell %.1f | all cells over 20 mm: %d | box mass change %+.2f%%, mid p change %+.1f hPa'%(n,time(p),x[95,5:41].mean(),x[94,5:41].mean(),(x>20).sum(),100*(m(1)/m(0)-1),(o[1][1]-o[0][1])[10:-10,10:-10,20].mean()/100))
