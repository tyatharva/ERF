"""perturb_ic.py <in.bin> <out dir>: copies of a custom binary initial file with random changes to theta,
uniform within +-0.01 K at every point, seeds 1 to 4 (B2, the noise level). Nothing else is changed."""
import sys,os,numpy as np
src,out=sys.argv[1:3]; raw=open(src,'rb').read(); nx,ny,nz,nd=np.frombuffer(raw,'<i4',4); n=int(nx)*int(ny)*int(nz)
h=len(raw)-4*n*int(nd); assert nd in (8,11) and h==16+4*(2*nx*ny+nx+ny+nz),(nx,ny,nz,nd,h,len(raw))
ax=np.frombuffer(raw,'<f4',int(nx+ny+nz),16+8*int(nx*ny)); x,y,z=ax[:nx],ax[nx:nx+ny],ax[nx+ny:]
print('nx ny nz fields',nx,ny,nz,nd,'| x %.0f..%.0f km, y %.0f..%.0f km, z top %.0f m'%(x.min()/1e3,x.max()/1e3,y.min()/1e3,y.max()/1e3,z.max()))
o=h+4*4*n; th=np.frombuffer(raw,'<f4',n,o); print('theta %.1f..%.1f K'%(th.min(),th.max())); assert 230<th.min()<th.max()<900
os.makedirs(out,exist_ok=True)
for s in (1,2,3,4):
    t=(th+np.random.default_rng(s).uniform(-.01,.01,n)).astype('<f4'); b=raw[:o]+t.tobytes()+raw[o+4*n:]; assert len(b)==len(raw)
    open('%s/seed%d.bin'%(out,s),'wb').write(b); print(' seed',s,'rms change %.4f K'%np.sqrt(((t-th).astype('f8')**2).mean()))
