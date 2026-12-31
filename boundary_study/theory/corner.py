"""corner.py RUN...: largest |w| at 1 h, in the four corners (5 x 5 cells) and anywhere, and pressure in the NE corner: the crash of method 4."""
import sys,glob,numpy as np,yt; yt.set_log_level(50)
def time(p): h=open(p+'/Header').read().split('\n'); return float(h[2+int(h[1])+1])
for R in sys.argv[1:]:
    P=glob.glob(R+'/plt?????'); 
    if len(P)<2: print(R,'no output yet'); continue
    p=min(P,key=lambda p:abs(time(p)-3600)); d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); w=np.abs(np.asarray(g[('boxlib','z_velocity')])); q=np.asarray(g[('boxlib','pressure')])[...,0]/100; k=np.unravel_index(w.argmax(),w.shape)
    print('%-26s %5.0f s: largest |w| %5.1f at %s | SW %.1f SE %.1f NW %.1f NE %.1f | mean pressure %.2f NE %.2f'%(R,time(p),w.max(),tuple(int(x) for x in k),w[:5,:5].max(),w[-5:,:5].max(),w[:5,-5:].max(),w[-5:,-5:].max(),q.mean(),q[-5:,-5:].mean()))
