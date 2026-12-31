"""trapped.py <plt> <hour> LABEL=RUN...: is the 85 m/s mode a uniform offset (heat that cannot leave), and does it match the heating?  Domain-mean theta departure by height,
share of each mode's pressure energy that is the domain mean, and the warming the model's own rain implies (L P / cp column mass)."""
import sys; av=sys.argv[:]; sys.argv=['x',av[2],av[1]]
exec(open('theory/reflect.py').read().split("Gr=[")[0].split('"""',2)[2])
for a in av[3:]:
    n,r=a.split('='); d=yt.load(r+'/'+av[1]); m=run(r+'/'+av[1]); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); pr=np.asarray(g[('boxlib','precip_accum')])[...,0]; x0,y0=[float(v) for v in d.domain_left_edge[:2]]; z=m['z_phys'][5,5]
    D=[q-w for q,w in zip(dep(m,z,x0,y0,G_[1]),dep(run(r+'/plt00000'),z,x0,y0,G_[0]))]; c,E,W=modes(m,z); H=np.einsum('ijk,k,km->ijm',D[2],W,E)/c; s=np.s_[10:-10,10:-10]
    print(n,'| share of pressure energy that is the domain mean: '+' '.join('mode %d %.0f%%'%(k,100*H[s][...,k].mean()**2/(H[s][...,k]**2).mean()) for k in range(6)))
    K=[np.abs(z-t).argmin() for t in (500,1500,3000,5000,7000,9000,11000,13000,15000,17000)]; print('   mean theta departure K: '+' '.join('%.0fkm %+.2f'%(z[k]/1e3,D[3][s][...,k].mean()) for k in K)); rho=m['density'].mean((0,1)); dz=np.gradient(z); q=D[3][s].mean((0,1))*(m['pressure'].mean((0,1))/1e5)**.2857
    print('   column heat surplus against the driving data, 0-12 km %.2f MJ/m2; heat released by the model rain so far (%.2f mm) %.2f MJ/m2'%(1004.5*(rho*q*dz)[z<12e3].sum()/1e6,pr[s].mean(),2.5*pr[s].mean()))
