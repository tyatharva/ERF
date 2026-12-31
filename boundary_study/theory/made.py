import numpy as np,yt; yt.set_log_level(50)
for a in ('Blended_5th6th','WENO3'):
    d=yt.load('t/wm_%s/plt02400'%a); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda n:np.asarray(g[('boxlib',n)]).astype('f8'); z=A('z_phys')[0,0]; m=A('density')*np.diff(np.r_[0,.5*(z[1:]+z[:-1]),19002.6]); print('%-15s %.0f s | rain fallen %.3f mm | column'%(a,float(d.current_time),A('precip_accum')[...,0].mean()),' '.join('%s %.3f'%(n,(A(n)*m).sum(2).mean()) for n in ('qv','qc','qi','qrain','qsnow','qgraup')),'| rain>5mm/h-ish cells %.1f%%'%(100*(A('precip_accum')[...,0]>1.5).mean()))
