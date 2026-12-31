"""davies83_u.py: the same zones when only the normal wind is relaxed, not pressure: u_t = -p_x/rho - K u, p_t = -rho c^2 u_x, wind departure 0 at the wall, period T. Layers one cell wide, exact in each. Reflected share at the inner edge.
With both relaxed (the 1983 case) p_t gains -K p. Linear, one dimension, no rotation."""
import cmath,math
def refl(n,tau,dx,c,T,both):
    w=2*math.pi/T; Y=None                       # Y = rho c u / p looking outwards; 0 at the wall
    Y=0j
    for j in range(n,0,-1):
        K=(j/n)**2/tau; a=1+1j*K/w; b=a if both else 1.; k=w/c*cmath.sqrt(a*b); y=cmath.sqrt(b/a); t=cmath.tan(k*dx)
        Y=y*(Y-1j*y*t)/(y-1j*Y*t)               # admittance through a layer, time factor exp(-i w t)
    return abs((1-Y)/(1+Y))
assert abs(refl(5,1e12,4000.,340.,1800.,False)-1)<1e-6   # no zone: all comes back
C=(340,60,30,20,10)
for both in (True,False):
    print('\nrelaxed: '+('wind and pressure' if both else 'wind only')); print('%-40s'%'period 30 min; wave speed, m/s'+' '.join('%5d'%c for c in C))
    for name,n,tau,dx in (('August Davies: 10 cells, 7.5 s, 3 km',10,7.5,3000.),('tuned Davies: 5 cells, 90 s, 4 km',5,90.,4000.)):
        print('%-40s'%name+' '.join('%5.2f'%refl(n,tau,dx,c,1800.,both) for c in C))
