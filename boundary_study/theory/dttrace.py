"""dttrace.py RUN...: sudden drops (to under 60%) of the step the model could take (log line 'Anelastic dt'), and whether that line is the same, step by step, as in the first run."""
import sys
def T(r):
    s=0; o={}
    for l in open(r+'/run.log',errors='replace'):
        if l.startswith('Coarse STEP') and 'starts' in l: s=int(l.split()[2])
        elif 'Anelastic    dt' in l and 'undefined' not in l: o[s]=l.split(':')[1].split()[0]
    return o
A=None
for r in sys.argv[1:]:
    o=T(r); k=sorted(o); d=[(s,round(float(o[p]),1),round(float(o[s]),1)) for p,s in zip(k,k[1:]) if s>20 and float(o[s])<.6*float(o[p])]; A=A or o; n=next((s for s in k if s in A and o[s]!=A[s]),None); print('%-28s steps %5d | sudden drops: %s | first step that differs from the first run: %s'%(r,k[-1],d or 'none',n))
