"""Absolute errors, middle 28 x 28 cells, 0-10 km: small domains against the truth (walls alone), beside the real case against its driving data (walls + physics + data)."""
import sys; sys.argv=['x','run_b3_big']; src=open('b3/score.py').read(); exec(src[:src.index("print('%-16s %4s")])
import os
for n in ('wall_only','davies_aug','davies_tuned','nscbc_hybrid','nscbc_modal'):
    R='run_b3_'+n; o=[]
    for h in (1,2,3):
        try: x0,m=load(at(R,h*3600))
        except Exception: break
        c=lambda q:q[42:70,41:69]; f=lambda v,k:np.sqrt(sum(((m[q][10:38,10:38]-c(T[h][q]))[...,k]**2).mean() for q in v)); o.append('%5.2f m/s %5.2f K %5.2f g/kg'%(f(('x_velocity','y_velocity'),K),f(('theta',),K),1e3*f(('qv',),K5)))
    if len(o)==3: print('%-13s'%n,' | '.join(o))
c=lambda q:q[42:70,41:69]; print('truth change  ',' | '.join('%5.2f m/s %5.2f K %5.2f g/kg'%(np.sqrt(sum(((c(T[h][q])-c(T[0][q]))[...,K]**2).mean() for q in ('x_velocity','y_velocity'))),np.sqrt(((c(T[h]['theta'])-c(T[0]['theta']))[...,K]**2).mean()),1e3*np.sqrt(((c(T[h]['qv'])-c(T[0]['qv']))[...,K5]**2).mean())) for h in (1,2,3)))
