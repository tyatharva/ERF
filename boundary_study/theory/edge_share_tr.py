"""edge_share_tr.py: as edge_share.py for the same-model test (22 driving columns outside each boundary, velocities in t/truth_files.txt): share of a moved field at a boundary that comes from beyond the columns, mean over the gap (largest file)."""
import re,sys; sys.path.insert(0,'c404'); from cases import CASES
D={v[0]:v[3] for v in CASES.values()}
for l in open('t/truth_files.txt'):
    d=l[:10]; o=[]
    for n,h,u,v in [tuple(map(int,x)) for x in re.findall(r'\((\d+), (\d+), (-?\d+), (-?\d+), [\d.]+\)',l)]:
        for side,q in (('west',u),('east',-u),('south',v),('north',-v)):
            N=12*n; T=3600*n; w=[(1-m/N) if q>0 and m/N*q*T/D[d]>22.5 else m/N if q<0 and (1-m/N)*-q*T/D[d]>22.5 else 0. for m in range(N)]
            if max(w)>0: o.append('every %d h from %02d %s %.1f%% (%.0f%%)'%(n,h,side,100*sum(w)/N,100*max(w)))
    print(d,o or 'none')
