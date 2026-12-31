"""davies83.py: reflection from a relaxation zone, H. C. Davies 1983 (MWR 111, 1002) eqs 29 and 30: r = (1-mu)/(1+mu), mu = 2K1 + 1/(2K2 + 1/(... + 1/(2K_{s-1}))), K_j = K(j) dx/c, j = 1 innermost.
His assumptions: linear waves, all variables relaxed, leapfrog, centred differences, waves well resolved in time. ERF differs in the scheme and does not relax pressure, so this is a guide only."""
import numpy as np
def r(K):
    m=0.
    for k in K[::-1]: m=2*k+(1/m if m else 0)
    return abs((1-m)/(1+m))
g=np.geomspace
print('check, his Fig 4 (constant K): s=2 at K*=0.5: %.3f (0); s=2 at 40: %.2f (near 1)'%(r([.5]),r([40.])))
print('check, his Fig 5: s=3, alpha=0.25 at K*=1: %.3f (0)'%r([.25,1.]))
q=g(.47,47,400); print('check, his Fig 6: s=5, tuned, largest r for 0.47 < K* < 47: %.3f (he says under 0.08)'%max(r(k*np.array([.00919,.0491,.208,1.])) for k in q))
def zone(n,tau,dx,c): x=np.arange(1,n+1)/n; return r(x**2/tau*dx/c)
C=(340,200,100,60,40,30,20,10); print('\nreflected share by wave speed, m/s        '+' '.join('%5d'%c for c in C))
for name,n,tau,dx in (('August Davies: 10 cells, 7.5 s, 3 km',10,7.5,3000.),('tuned Davies: 5 cells, 90 s, 4 km',5,90.,4000.),('tuned Davies: 5 cells, 90 s, 3 km',5,90.,3000.)):
    print('%-42s'%name+' '.join('%5.2f'%zone(n,tau,dx,c) for c in C))
print('%-42s'%'his recipe: 4 cells, K dx/c = 0.5 at 340, 4 km'+' '.join('%5.2f'%r(.5*340/c*np.array([.00919,.0491,.208,1.])) for c in C))
