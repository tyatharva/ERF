"""decks.py: decks/inputs_c4_<day d|j>_<method>_<h1|h3>[_big]: 64 x 64 (or 96 x 96) columns of CONUS404, 64 levels, 12 h, step 3 s.  One base; methods differ in the lines of M only."""
import re,sys,numpy as np; sys.path.insert(0,'c404'); from cases import CASES
b=open('decks/inputs_s2_davies_tuned_48').read(); D=4037.; R=1.0625; zn=25*(R**np.arange(65)-1)/(R-1); zc=.5*(zn[1:]+zn[:-1]); r0=1.035236; z0=25*(r0**np.arange(97)-1)/(r0-1); zo=.5*(z0[1:]+z0[:-1])
o3=[float(v) for v in re.search(r'(?m)^erf.o3vmr = (.*)$',b).group(1).split()]; assert len(o3)==96; o3=np.exp(np.interp(zc,zo,np.log(o3)))
def r(s,k,v):
    s,c=re.subn(r'(?m)^%s\s*=.*$'%re.escape(k),'%s = %s'%(k,v),s); assert c==1,(k,c); return s
for k in ('erf.real_width','erf.bdy_nudge_factor'): b=re.sub(r'(?m)^%s\s*=.*\n'%re.escape(k),'',b)
for k,v in {'erf.o3vmr':' '.join('%.4e'%v for v in o3),'erf.grid_stretching_ratio':'1.0625','amr.max_grid_size_z':'64','erf.real_bdy_mass_tau':'-1','erf.real_bdy_wall_flux_tau':'12.6','erf.plot_per_1':'3600.0'}.items(): b=r(b,k,v)
N='erf.real_width = 0\nerf.nscbc = true\nerf.nscbc_inflow_density = false\nerf.nscbc_modal = true\nerf.nscbc_modal_wind = true\n'
Z='erf.real_width = 5\nerf.bdy_nudge_factor = 30\n'
M={'davies':Z,'wall':'erf.real_width = 0\n','wind':N,'davin':Z+'erf.real_bdy_relax_inflow_only = true\n',   # takes the place of comb, which is unstable in the corner between two outflow walls (theory/corner.py, 2026-12-30 15:14): same trial score, chosen before any score of either here
   'dfull':Z+'erf.use_wrf_bdy_density = true\n',   # the zone as weather services run it: density relaxed too, no outlet (below); needs erf_FD.  Fixed 2026-12-30 16:05, before any run of it
   'comb':N.replace('erf.real_width = 0\n',Z)+'erf.real_bdy_relax_inflow_only = true\n'}   # method 4, frozen 2026-12-30 14:38 by tools/trial.sh: zone 1.074, both fixes 1.075, slow part alone 1.094
if __name__=='__main__':
    for q in sys.argv[1:]:                                             # letters of the cases to write
        day,_,_,D,_=CASES[q]
        for m,l in M.items():
            for h in ('h1','h3'):
                for n,k in (('',32),('_big',48)):
                    if n and (m!='davies' or h!='h1'): continue
                    s=b+l
                    for a,v in {'erf.custom_binary.boundary_data_dir':'"../c404/%s/%s"'%(day,h),'erf.custom_binary.surface_data_dir':'"../c404/%s/sfc"'%day,'erf.custom_binary.init_file':'"../c404/%s/hours/ERF_IC_%s_00_00.bin"'%(day,day),'geometry.prob_lo':'%.1f %.1f 0.0'%(-k*D,-k*D),'geometry.prob_hi':'%.1f %.1f %.3f'%(k*D,k*D,zn[-1]),
                                'amr.n_cell':'%d %d 64'%(2*k,2*k),'amr.max_grid_size':'%d'%(64 if k==32 else 48),'start_datetime':'"%s 00:00:00"'%day.replace('_','-'),'stop_datetime':'"%s 12:01:00"'%day.replace('_','-')}.items(): s=r(s,a,v)
                    if q not in 'dj': s=r(s,'erf.rad_t_sfc','302.0' if q=='g' else '%.1f'%np.fromfile('c404/%s/sfchours/ERF_IC_%s_00_00.bin'%(day,day),'<f4')[4+124+122+1:][:124*122].mean()); s=r(s,'erf.real_bdy_wall_flux_tau','%.1f'%(D/320))
                    if m in ('wind','comb','dfull'): s=r(s,'erf.real_bdy_wall_flux_tau','-1')
                    open('decks/inputs_c4_%s_%s_%s%s'%(q,m,h,n),'w').write(s)
    print('model top %.3f'%zn[-1])
