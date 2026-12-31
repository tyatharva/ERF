"""ring_rain.py RUN...: 3 h rain of the December known-answer test by distance from the wall (cells), minus the truth's."""
import sys,glob,numpy as np,yt; yt.set_log_level(50)
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
def rain(R,t):
    p=min(glob.glob(R+'/plt?????'),key=lambda p:abs(time(p)-t)); assert abs(time(p)-t)<5; d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); return np.asarray(g[('boxlib','precip_accum')])[...,0].astype('f8'),np.array([float(v) for v in d.domain_left_edge[:2]])
a,o=rain('run_b3_big',14400); b,_=rain('run_b3_big',3600); i=np.arange(48); D=np.minimum.reduce(np.meshgrid(np.minimum(i,47-i),np.minimum(i,47-i)))
for R in sys.argv[1:]:
    m,x=rain(R,10800); s=[int(round(v)) for v in (x-o)/3e3]; T=(a-b)[s[0]:s[0]+48,s[1]:s[1]+48]; print('%-24s'%R,' '.join('%+5.1f'%(m-T)[D==k].mean() for k in range(0,20)),'| max in middle %.0f (truth %.0f)'%(m[10:38,10:38].max(),T[10:38,10:38].max()))
