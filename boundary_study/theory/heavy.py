"""heavy.py: do the schemes differ in the HEAVIEST rain?  Known-answer tests, whole 48-cell box and by place: wettest 1% and 5% of cells, and the fractions skill (3x3 cells) of the truth's wettest 10%."""
import sys; sys.argv=['x']; exec(open('figs/rain_maps.py').read().split("for w in sys.argv[1:]:")[0]); from scipy.ndimage import uniform_filter as U
b=(-345e3,-45e3); i=np.arange(48); D=np.minimum.reduce(np.meshgrid(np.minimum(i,47-i),np.minimum(i,47-i)))
C={'December 3 h':(rain('run_b3_big',4,1,b),3,dict(Davies_faded='run_b3h_davies_tuned',NSCBC_faded='run_b3h_nscbc_hybrid',wall_faded='run_b3h_wall_only',Davies_moved='run_b3m_davies_tuned',NSCBC_moved='run_b3m_nscbc_hybrid',wall_moved='run_b3m_flather',Davies_5min='run_b3_davies_tuned',NSCBC_5min='run_b3_nscbc_hybrid',wall_5min='run_b3_wall_only')),
 'January 11 h':(rain('run_s2_big',12,1,b),11,dict(Davies_faded='run_s2_davies_tuned_48',NSCBC_faded='run_s2_nscbc_hybrid_48',NSCBC_char_faded='run_s2_nscbc_char_48',wall_9s_faded='run_ring_flather',Davies_moved='run_s2mv_dfl_48',wall_9s_moved='run_s2mv_fl_48'))}
for n,(T,h,R) in C.items():
    q=lambda a,p,m=D>=0:a[m][a[m]>=np.quantile(a[m],1-p)].mean(); c=np.quantile(T,.9); mid=D>=10; print('%s: truth, mean of the wettest 1%% %.1f, 5%% %.1f; middle 5%% %.1f mm; wettest 10%% is above %.1f mm'%(n,q(T,.01),q(T,.05),q(T,.05,mid),c))
    for k,r in R.items():
        a=rain(r,h); f,g=U((a>=c)*1.,3),U((T>=c)*1.,3); print('  %-18s wettest 1%% %5.1f (%+3.0f%%)  5%% %5.1f (%+3.0f%%)  middle 5%% %5.1f (%+3.0f%%) | area above that %4.1f%% (10) | right place, FSS %.2f'%(k,q(a,.01),100*q(a,.01)/q(T,.01)-100,q(a,.05),100*q(a,.05)/q(T,.05)-100,q(a,.05,mid),100*q(a,.05,mid)/q(T,.05,mid)-100,100*(a>=c).mean(),1-((f-g)**2).mean()/((f**2).mean()+(g**2).mean())))
