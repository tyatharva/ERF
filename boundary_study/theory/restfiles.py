"""Still, dry, horizontally uniform air (the mean theta profile of the 00 UTC driving file), in balance: driving files every 5 min to 00:40 for the test 'does air over mountains
stay still'.  Also a flat summary of the land terrain file, and a 48 x 48 cut-out of it as a terrain file."""
import numpy as np,os
a=np.fromfile('frames_dry/3d/ERF_IC_2020_12_28_00_00.bin','<f4'); nx,ny,nz=238,142,46; o=4+2*nx*ny; x,y,z=a[o:o+nx],a[o+nx:o+nx+ny],a[o+nx+ny:o+nx+ny+nz].astype('f8'); h=o+nx+ny+nz; f=a[h:].reshape(11,nz,ny,nx)
th=f[4].astype('f8').mean((1,2)); th=np.maximum.accumulate(th); pi=np.zeros(nz); pi[0]=(101500/1e5)**(287/1004.5)
for k in range(1,nz): pi[k]=pi[k-1]-9.81*(z[k]-z[k-1])/(1004.5*.5*(th[k]+th[k-1]))
r=1e5*pi**(1004.5/287)/(287*th*pi); g=np.zeros_like(f); g[0]=r[:,None,None]; g[4]=th[:,None,None]; b=a.copy(); b[h:]=g.ravel(); os.makedirs('t/rest3d',exist_ok=True)
for m in range(0,45,5): b.tofile('t/rest3d/ERF_IC_2020_12_28_00_%02d.bin'%m)
print('files x %.0f..%.0f y %.0f..%.0f km'%(x[0]/1e3,x[-1]/1e3,y[0]/1e3,y[-1]/1e3))
v=np.array(open(os.path.expanduser('~/ERF/Exec/CanonicalTests/ChannelIslands/terrain_3km_192x96_domA.txt')).read().split(),float); n,m=int(v[0]),int(v[1]); X,Y=v[2:2+n],v[2+n:2+n+m]; Z=v[2+n+m:].reshape(n,m); print('terrain',n,m,'x %.0f..%.0f y %.0f..%.0f km, highest %.0f m, land %.0f%%'%(X[0]/1e3,X[-1]/1e3,Y[0]/1e3,Y[-1]/1e3,Z.max(),100*(Z>1).mean()),'steepest %.2f'%(np.abs(np.diff(Z,axis=0)).max()/3000))
sx=np.abs(np.diff(Z,axis=0)).max()/(X[1]-X[0]); I,J=np.unravel_index(Z.argmax(),Z.shape); i0=int(np.clip(I-72,0,n-145)); j0=int(np.clip(J-72,0,m-145)); q=Z[i0:i0+145,j0:j0+145]
print('LO %.2f %.2f'%(X[i0],Y[j0]),'highest %.0f m, land %.0f%%, steepest at 1 km %.2f, at 3 km %.2f'%(q.max(),100*(q>1).mean(),sx,max(np.abs(np.diff(q[::3,::3],axis=0)).max(),np.abs(np.diff(q[::3,::3],axis=1)).max())/3000))
open('t/terrain_mtn.txt','w').write('145\n145\n'+'\n'.join('%f'%w for w in np.r_[X[i0:i0+145],Y[j0:j0+145],q.ravel()])+'\n')
