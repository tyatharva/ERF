"""Share of a moved file's value at each boundary of the 64 x 64 domain that comes from beyond the driving columns (Section 2.3): mean over the gap and largest single file, from the velocities stored when the files were made."""
import re,glob,sys; sys.path.insert(0,'c404'); from cases import CASES
R=dict(west=32,east=28,south=30,north=28); D={v[0]:v[3] for v in CASES.values()}; out=[]
F={f:open(f,errors='replace').read() for f in glob.glob('c404/build_*.out')+glob.glob('c404/prep_*.out')+['gulf_prep.out','step1.out']}
seen=set()
for f,t in F.items():
    d=(re.findall(r'(20\d\d_\d\d_\d\d)',f+' '+t) or ['?'])[0]
    for n,L in re.findall(r'every (\d+) h, moves at[^\[]*\[(.*)\]',t):
        n=int(n); T=3600*n; N=12*n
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
# the 2- and 6-hourly gaps of the three main cases: the velocities are found again from the files (tools/py.sh theory/edge_share.py x)
if len(sys.argv)>1:
    for c in 'djg':
        day,_,_,cell=CASES[c][:4]; src=open('c404/build.py').read().split("def gap(a):")[0].replace("day,job=sys.argv[1:3]","day,job='%s','hours'"%day); e={}; exec(compile(src,'b','exec'),e); t=e['tools']()
        for n in (2,6):
            for h in range(0,12,n):
                u,v,_=t['velocity'](t['frame'](e['N']('hours',h)),t['frame'](e['N']('hours',h+n)),3600.*n); T=3600*n; o=[]
                for side,q in (('west',u),('east',-u),('south',v),('north',-v)):
                    r=R[side]+.5; w=[(1-m/(12*n)) if q>0 and m/(12*n)*q*T/cell>r else m/(12*n) if q<0 and (1-m/(12*n))*-q*T/cell>r else 0. for m in range(12*n)]; o.append('%s %.0f%% (%.0f%%)'%(side,100*sum(w)/len(w),100*max(w)))
                print(day,'every %d h from %02d, u v %d %d: mean (largest file)'%(n,h,u,v),', '.join(o))
