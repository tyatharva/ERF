import numpy as np
exec(open('theory/centre_error.py').read().split("def run(")[0].split('"""',2)[2])
x,y,z,D=frame('frames_dry/3d/ERF_IC_2020_12_28_00_00.bin'); s=np.ix_(range(6),(y>=-117e3)&(y<=171e3),(x>=-417e3)&(x<=-129e3)); r,th,q=[D[c][s] for c in (0,4,5)]; e=461.505/287
P=1e5*(287*r*th*(1+e*q)/1e5)**1.4; T=P/(287*r*(1+q)); g=9.81
for k in range(4): dzt=np.log(P[k]/P[k+1])*287*.5*(T[k]+T[k+1])/g; print('level %3.0f to %3.0f m: pressure says they are %.1f m apart (spread %.1f); theta step %.3f K, qv step %.1e'%(z[k],z[k+1],dzt.mean(),dzt.std(),(th[k+1]-th[k]).mean(),(q[k+1]-q[k]).mean()))
p0=P[1]*np.exp(g*(z[1]-z[0])/(287*T[1])); print('pressure at 0 m: file %.1f Pa, from the 58 m level %.1f Pa, difference %+.0f'%(P[0].mean(),p0.mean(),(P[0]-p0).mean()))
