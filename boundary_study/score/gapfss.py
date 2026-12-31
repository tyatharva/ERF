"""gapfss.py: ranges (90%, 36 km blocks) on FSS differences for the pairs that matter, 27 km squares."""
import sys; sys.path.insert(0,'score'); from precip import *
O=np.load(os.path.expanduser('~/ERF/refs/ocean_mrms_h0_h3.npy')); M=inner(O.shape,10); R={}
g=lambda r:R.setdefault(r,rain(r,3))
for n,a,b in (('August fixed: NSCBC - Davies','aug/run_nscbc','aug/run_davies'),('August fixed, no leak: NSCBC - Davies','aug/run_nscbcmass','aug/run_davies'),('new code: NSCBC char - Davies','run_96_nscbc_char','run_96_davies_fl'),('August NSCBC fixed - new Davies','aug/run_nscbc','run_96_davies_fl')):
    print('%-40s'%n+' | '.join('%g mm %+.2f (%+.2f to %+.2f)'%((t,fss(g(a),O,t,9,M)-fss(g(b),O,t,9,M))+diff_range(g(a),g(b),O,t,9,M)[:2]) for t in (1.,2.5,5.,7.5)))
