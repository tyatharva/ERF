"""edge_share_108.py: as edge_share.py for the larger run of the same-model test (108 x 108 columns, hourly data, 6 to 10 driving columns outside): share of a moved field at a boundary that comes from beyond the columns."""
import re,glob,sys; sys.path.insert(0,'c404'); from cases import CASES
R=dict(west=10,east=6,south=8,north=6); D={v[0]:v[3] for v in CASES.values()}; out=[]
F={f:open(f,errors='replace').read() for f in glob.glob('c404/build_*.out')+glob.glob('c404/prep_*.out')+['gulf_prep.out','step1.out']}
seen=set()
for f,t in F.items():
    d=(re.findall(r'(20\d\d_\d\d_\d\d)',f+' '+t) or ['?'])[0]
    for n,L in re.findall(r'every (\d+) h, moves at[^\[]*\[(.*)\]',t):
        n=int(n)
        if n!=1: continue
        T=3600*n; N=12*n
        for h,u,v in [(int(a),int(b),int(c)) for a,b,c in re.findall(r'\((\d+), (-?\d+), (-?\d+),',L)]:
            if (d,n,h) in seen: continue
            seen.add((d,n,h)); cell=D.get(d,4000.)
            for side,c in (('west',u),('east',-u),('south',v),('north',-v)):   # c > 0: this boundary looks beyond the columns for the earlier field, c < 0 for the later one
                w=[]
                for m in range(N):
                    s=m/N; r=R[side]+.5
                    w.append((1-s) if c>0 and s*c*T/cell>r else s if c<0 and (1-s)*-c*T/cell>r else 0.)
                if max(w)>0: out.append((sum(w)/N,max(w),d,n,h,u,v,side))
for a,b,*x in sorted(out,reverse=True)[:16]: print('mean over the gap %.0f%%, largest file %.0f%%'%(100*a,100*b),*x)
print(len(seen),'gaps read')
