"""Known-answer test (B3).  Truth: 128 x 128 cells from the driving data; small domain: 48 x 48 of them, driven by the truth's own output.
All sea: land points take the nearest sea's temperature and a zero mask.  Writes the surface files, flat terrain and the big deck."""
import os,re,glob,numpy as np
from scipy.ndimage import distance_transform_edt as edt
os.chdir(os.path.expanduser('~/ERF-port-runs')); os.makedirs('b3/sfc',exist_ok=True)
for q in sorted(glob.glob('frames_b3/sfc/*.bin')):
    a=np.fromfile(q,'<f4'); f=a[385:].reshape(5,142,238); land=(f[4]>.01)|(f[0]<280); i=edt(land,return_distances=False,return_indices=True); f[0]=f[0][tuple(i)]; f[4]=0; a.tofile('b3/sfc/'+os.path.basename(q))
print('sea temperature now %.1f..%.1f K, land %d cells'%(f[0].min(),f[0].max(),(f[4]>0).sum()))
def terrain(p,x0,y0,nx,ny):
    X=x0+3e3*np.arange(-2,nx+3); Y=y0+3e3*np.arange(-2,ny+3)
    with open(p,'w') as o: o.write('%d\n%d\n'%(len(X),len(Y))); o.write('\n'.join('%f'%v for v in np.r_[X,Y])+'\n'+'0.000000\n'*(len(X)*len(Y)))
terrain('b3/terrain_big.txt',-441e3,-138e3,128,128); terrain('b3/terrain_small.txt',-345e3,-45e3,48,48)
s=open('decks/inputs_rain_morr').read()
def r(k,v):
    global s; s,c=re.subn(r'(?m)^%s\s*=.*$'%re.escape(k),'%s = %s'%(k,v),s); assert c==1,(k,c)
r('erf.custom_binary.boundary_data_dir','"../frames_b3/3d"'); r('erf.custom_binary.surface_data_dir','"../b3/sfc"'); r('erf.custom_binary.init_file','"../frames_b3/3d/ERF_IC_2020_12_28_00_00.bin"')
r('erf.terrain_file_name','"terrain.txt"'); r('geometry.prob_lo','-441000.00 -138000.00 0.0'); r('geometry.prob_hi','-57000.00 246000.00 19002.6'); r('amr.n_cell','128 128 96'); r('erf.real_width','10'); r('stop_datetime','"2020-12-28 04:50:00"')
r('erf.plot_per_1','300.0'); r('erf.plot_vars_1','density x_velocity y_velocity z_velocity theta qv qc qrain qi qsnow qgraup pressure z_phys rain_accum precip_accum')
for k in ('erf.real_bdy_mass_tau',): assert k in s
open('decks/inputs_b3_big','w').write(s)
