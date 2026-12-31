"""tables.py: the draft's tables in markdown from c404/final.npz and c404/final/*.npz (run c404/final.py first)."""
import sys,numpy as np; sys.path.insert(0,'c404'); from cases import CASES
q=np.load('c404/final.npz'); W=dict(zip(q['keys'],q['wind'])); O=dict(zip(q['keys'],q['old'])); R=dict(zip(q['rainkeys'],q['rain'])); NM=dict(q['names']); C=list(NM); STOPPED={('e6','wind_h1'):'stopped at 2.9 h'}; f=lambda c,s:STOPPED[c,s] if (c,s) in STOPPED else '-' if '%s %s'%(c,s) not in W else '%.3f%s'%(W['%s %s'%(c,s)],'*' if O['%s %s'%(c,s)] else '')
T={c:np.load('c404/final/truth_%s.npz'%c) for c in C}; row=lambda *a:print('| '+' | '.join(a)+' |')
def head(*a): row(*a); print('|'+'---|'*len(a))
if O and any(O.values()): print('(* = by an older program)\n')
print('Table 1. Wind error, m/s\n'); LL=dict(d='33.7 N 122.9 W',j='33.7 N 122.9 W',g='27.0 N 90.0 W',e1='44.5 N 128.0 W',e2='44.5 N 128.0 W',e3='26.0 N 94.0 W',e4='26.0 N 94.0 W',e5='32.0 N 75.5 W',e6='32.0 N 75.5 W',e7='39.5 N 69.0 W'); head('Case','Date','Centre','Mean wind, m/s','Rain, mm','Davies','Strong zone','Plain wall','Characteristic','Davies, 3-hourly','Strong zone, 3-hourly','Davies, blended')
mid=np.zeros((64,64),bool); mid[10:54,10:54]=True
for c in C: row(NM[c],CASES[c][0].replace('_','-'),LL[c],'%.1f'%T[c]['wind'],'%.2f'%T[c]['rain'].sum(0)[mid].mean(),*[f(c,s) for s in ('davies_h1','strong_h1','wall_h1','wind_h1','davies_h3','strong_h3','davies_f1')])
print('\nTable 2. Wind error by data interval, moved data, m/s\n'); head('Case','Wall','1 h','2 h','3 h','6 h','1 h, blended','3 h, blended')
for c in 'djg':
    for m,t in (('davies','Davies'),('strong','Strong zone'),('wall','Plain wall'),('wind','Characteristic')): row(NM[c],t,*[f(c,m+'_'+h) for h in ('h1','h2','h3','h6','f1','f3')])
print('\nTable 3. Controls on the zone, hourly data, m/s\n'); head('Case','Tuned Davies','Full Davies','Inflow only','96 x 96 cells','Repeat of Davies')
for c in 'djg': row(NM[c],*[f(c,s) for s in ('davies_h1','dfull_h1','davin_h1','davies_h1_big','davies_h1_s1')])
print('\nTable 4. Rain over 12 h: correlation / amount over CONUS404 / ETS at 2.5 mm / FSS at 2.5 mm and 28 km\n'); S=(('davies_h1','Davies'),('strong_h1','Strong zone'),('wall_h1','Plain wall'),('wind_h1','Characteristic'),('davies_h3','Davies, 3-hourly'),('davies_f1','Davies, blended')); head('Case',*[t for _,t in S])
for c in C: row(NM[c],*[' / '.join('%.2f'%v for v in R['%s %s'%(c,s)]) if '%s %s'%(c,s) in R else '-' for s,_ in S])
print('\nTable 5. Rain amount over that of CONUS404 / correlation in space, 12 h\n'); head('Case',*[t for _,t in S])
for c in C: row(NM[c],*['%.2f / %.2f'%(R['%s %s'%(c,s)][1],R['%s %s'%(c,s)][0]) if '%s %s'%(c,s) in R else '-' for s,_ in S])
