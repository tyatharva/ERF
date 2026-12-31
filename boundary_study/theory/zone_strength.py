"""zone_strength.py: our zones on two published scales. Marbaix et al. 2003: N* = K dx / c at the outermost relaxed point, c = 350 m/s; parabolic ramp, 5 points: about 0.2 best in their model, 0.5 or more noisy beside the zone; good profiles 0.5 to 0.9.
Davies 1976 eq 9, parabolic ramp: a wave of speed c leaves with exp(-N), N = W / (3 tau c)."""
import math
for n,W,tau,dx,cells in (('August Davies',30e3,7.5,3e3,10),('tuned Davies, 4 km',20e3,90.,4e3,5),('tuned Davies, 3 km',15e3,90.,3e3,5),('WRF-like strength, 240 s, 4 km',20e3,240.,4e3,5)):
    k=((cells-.5)/cells)**2/tau; print('%-32s N* nominal %.2f, at the outermost cell centre %.2f | one-way wave left at 340, 60, 30 m/s: %s'%(n,dx/tau/350,k*dx/350,' '.join('%.0f%%'%(100*math.exp(-W/(3*tau*c))) for c in (340,60,30))))
print('tau for N* = 0.2 (nominal) at 4 km: %.0f s, at 3 km: %.0f s'%(4000/(.2*350),3000/(.2*350)))
