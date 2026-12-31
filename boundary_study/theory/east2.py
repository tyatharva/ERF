import sys; src=open('theory/east.py').read().split("s=slice(5,41)")[0]; exec(src); s=slice(5,41)
for n in R:
    for h in (0,1,2):
        u,v,w,th,q,qc,qr,qs,rho,p,z,pr=D[n,h]; zz=z[48,48]; print('%-20s %d h | pressure minus that of cell 90, hPa, cells 92 93 94 95: '%(n,h)+' | '.join('%5.0f m: '%zz[k]+' '.join('%6.1f'%((p[i,s,k]-p[90,s,k]).mean()/100) for i in (92,93,94,95)) for k in [np.abs(zz-t).argmin() for t in (60,1500,5000)])+' | column mass 95 against 90: %+.2f%%'%(100*(((rho[95,s]-rho[90,s])*np.gradient(zz)).sum(-1).mean()/(rho[90,s]*np.gradient(zz)).sum(-1).mean())))
