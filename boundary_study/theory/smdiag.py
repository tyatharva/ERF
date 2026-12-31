"""smdiag.py [run]: from the diagnostic run (erf_MXdiag, MYNN's formula as it was): how often SM ran away, what the fixed formula gives for the same air, and whether the wind is kicked in the same step.
Kick = fall of the step the model could take (log line 'Anelastic dt') from one step to the next.  The printed state is that of step n; its mixing acts in step n, so the kick shows at the start of step n+1."""
import sys,re,numpy as np
R=sys.argv[1] if len(sys.argv)>1 else 'run_rp_g_davies_diag'; s=0; dt={}; ev=[]
P=re.compile(r'SMDIAG (\d+) (\d+) (\d+) GM (\S+) GH (\S+) q (\S+) L (\S+) old SM (\S+) SH (\S+) new SM (\S+) SH (\S+) Kold (\S+) rho (\S+)')
for l in open(R+'/run.log',errors='replace'):
    if l.startswith('Coarse STEP') and 'starts' in l: s=int(l.split()[2])
    elif 'Anelastic    dt' in l and 'undefined' not in l: dt[s]=float(l.split(':')[1].split()[0])
    elif 'SMDIAG' in l:
        m=P.search(l)
        if m: ev.append((s,)+tuple(map(float,m.groups())))
e=np.array(ev); n=max(dt); print(R,'steps',n,'| states with old SM > 1.5:',len(e))
if len(e):
    st,GM,GH,SMo,SMn,K=e[:,0],e[:,4],e[:,5],e[:,8],e[:,10],e[:,12]; print('  shear number GM: largest %.2e (single-precision floor 1.19e-07) | GH %.3f to %.1f | levels %d to %d'%(GM.max(),GH.min(),GH.max(),e[:,3].min(),e[:,3].max()))
    print('  old SM > 10: %d, > 100: %d, > 1000: %d, largest %.3g | fixed formula, same states: largest SM %.3f'%(*[(SMo>t).sum() for t in (10,100,1000)],SMo.max(),SMn.max()))
    r={k:dt[k+1]/dt[k] for k in dt if k+1 in dt and k>20}; v=np.array(list(r.values())); print('  all steps: median change of the possible step %+.3f%%; steps in which it fell by over 10%%: %d'%(100*(np.median(v)-1),(v<.9).sum()))
    print('  the 12 strongest: step, cell, old SM, mixing m2/s, fixed SM, possible step before and after')
    for i in np.argsort(-K)[:12]: k=int(st[i]); print('    %5d (%2d,%2d,%2d) %10.4g %10.4g %6.3f | %6.1f -> %6.1f s'%(k,*map(int,e[i,1:4]),SMo[i],K[i],SMn[i],dt.get(k,np.nan),dt.get(k+1,np.nan)))
    print('  steps that fell by over 10%, and the strongest mixing in the two steps before:'); 
    for k in [k for k in sorted(r) if r[k]<.9][:15]: q=K[(st>=k-1)&(st<=k)]; print('    %5d: %.1f -> %.1f s | %s'%(k,dt[k],dt[k+1],'%.3g m2/s'%q.max() if len(q) else 'none'))
