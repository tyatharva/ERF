"""gap2.py: gap.py for any pair: LABEL=RUN_A,RUN_B ... (A minus B)."""
import sys; ARG=sys.argv[1:]; src=open('theory/gap.py').read(); exec(src.split("for t,(a,b) in P.items():")[0])
for q in ARG:
    t,ab=q.split('='); a,b=ab.split(','); x,y=[(np.load(H+'refs/ocean_d02_h0_h3.npy') if r=='WRF' else rain(r,3))[10:-10,10:-10] for r in (a,b)]; f=lambda v:np.corrcoef(v.ravel(),M.ravel())[0,1]; o=boot(x,y,2000)
    print('%-44s %.3f and %.3f: gap %+.3f, 90%% range %+.2f to %+.2f, first ahead in %.0f%%'%(t,f(x),f(y),f(x)-f(y),*np.quantile(o,(.05,.95)),100*(o>0).mean()))
