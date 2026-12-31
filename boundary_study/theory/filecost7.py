"""filecost7.py: second test of filecost.py's rule, on the evaluation cases; written 2026-12-30, 22:25, before any of their 3-hourly runs.  E3 = sqrt(E1^2 + (a F)^2): E1 = wind error of tuned Davies with hourly moved data (from the run), F = rms error of the 3-hourly moved files alone over hours 1 to 12 (0 at the known hours),
a = 0.72, the mean of the main cases' five values (0.61 0.68 0.83 0.81 0.65), fixed here.  Right if at least five of the seven E3 come within 0.1 m/s."""
import os,numpy as np; W={}
if os.path.exists('c404/final.npz'): q=np.load('c404/final.npz'); W=dict(zip(q['keys'],q['wind']))
ok=n=0
for c in ['e%d'%i for i in range(1,8)]:
    f='c404/final/truth_%s.npz'%c
    if not os.path.exists(f): print(c,'not ready'); continue
    t=np.load(f); F=np.sqrt((t['h3']**2).mean()); E1=W.get(c+' davies_h1',np.nan); E3=W.get(c+' davies_h3',np.nan); P=np.hypot(E1,.72*F); d=E3-P
    if np.isfinite(d): n+=1; ok+=abs(d)<=.1
    print('%s files alone, 3-hourly %.2f m/s, adds %.2f in quadrature | hourly %.3f | expected 3-hourly %.2f, found %.3f, off by %+.2f'%(c,F,.72*F,E1,P,E3,d))
print('within 0.1: %d of %d'%(ok,n))
