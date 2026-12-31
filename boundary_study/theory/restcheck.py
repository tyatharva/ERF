"""Still air over mountains: any wind is error.  Largest and rms horizontal wind, largest w, every 10 min, away from the walls (6 cells) and everywhere."""
import sys,glob,numpy as np,yt; yt.set_log_level(50)
for a in sys.argv[1:]:
    for p in sorted(glob.glob('t/%s/plt?????'%a)):
        d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); u,v,w=[np.asarray(g[('boxlib',n+'_velocity')]).astype('f8') for n in 'xyz']; U=np.hypot(u,v); s=np.s_[6:-6,6:-6]
        print('%-12s %5.0f s | inside: wind max %7.3f rms %7.4f, w max %6.3f | everywhere: wind max %7.3f'%(a,float(d.current_time),U[s].max(),np.sqrt((U[s]**2).mean()),np.abs(w[s]).max(),U.max()))
