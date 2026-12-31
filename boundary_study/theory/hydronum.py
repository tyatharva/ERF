import numpy as np,yt,glob; yt.set_log_level(50)
print('without (0) and with (1) numbers: column rain, snow, graupel, ice, cloud kg/m2; rain fallen mm; rain fallen within 5 cells of the W wall mm')
for a in ('n_0','n_1'):
    for p in sorted(glob.glob('t/%s/plt?????'%a)):
        d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); A=lambda n:np.asarray(g[('boxlib',n)]).astype('f8'); z=A('z_phys')[0,0]; m=A('density')*np.diff(np.r_[0,.5*(z[1:]+z[:-1]),19002.6]); r=A('precip_accum')[...,0]; print('  %s %5.0f s'%(a[-1],float(d.current_time)),' '.join('%.3f'%(A(n)*m).sum(2).mean() for n in ('qrain','qsnow','qgraup','qi','qc')),'| %.3f | %.3f'%(r.mean(),r[:5].mean()))
