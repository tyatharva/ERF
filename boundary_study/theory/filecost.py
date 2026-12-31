"""filecost.py: does the error of the driving files alone (hidden hours, no model) predict what sparse data costs the forecast?  Tuned Davies, wind, middle, m/s.  Model: E^2 = E1^2 + (a F)^2, E1 = error with hourly moved data, F = rms error of the files over hours 1 to 12
(0 at the known hours), a fitted per case on the 3-hourly runs, moved and blended.  Then E for 2 and 6 h, before those runs."""
import numpy as np
E1={'December':1.204,'January':1.660,'Gulf':.742}; K={('December','moved'):1.487,('December','blended'):1.936,('January','moved'):2.283,('January','blended'):2.514,('Gulf','moved'):.967}
F={('December',2):(1.56,2.33),('December',3):(1.74,2.75),('December',6):(2.49,3.73),('January',2):(1.68,2.39),('January',3):(2.31,2.84),('January',6):(3.11,3.82),('Gulf',2):(.95,.96),('Gulf',3):(1.16,1.14),('Gulf',6):(1.57,1.54)}; H={2:6/12,3:8/12,6:10/12}; T={'December':2.4,'January':2.1,'Gulf':15.2}
f=lambda c,n,k:F[c,n][k]*H[n]**.5
for c in E1:
    a=[np.sqrt(v**2-E1[c]**2)/f(c,3,('moved','blended').index(w)) for (d,w),v in K.items() if d==c]; m=np.mean(a); print('%-9s crossing %4.1f h | 3-hourly costs %+.3f (%2.0f%%) | a: %s | expected, moved: every 2 h %.2f, every 6 h %.2f'%(c,T[c],K[c,'moved']-E1[c],100*(K[c,'moved']/E1[c]-1),' '.join('%.2f'%x for x in a),*[np.hypot(E1[c],m*f(c,n,0)) for n in (2,6)]))
