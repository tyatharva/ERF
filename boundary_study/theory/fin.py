import yt,numpy as np,glob,os; yt.set_log_level(50)
for R in ('aug/run_davies',os.path.expanduser('~/ERF/run_M_davies')):
    for p in sorted(glob.glob(R+'/plt?????')):
        d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); print(p[-25:],{f[1]:int((~np.isfinite(np.asarray(g[f]))).sum()) for f in d.field_list if (~np.isfinite(np.asarray(g[f]))).any()} or 'all finite')
