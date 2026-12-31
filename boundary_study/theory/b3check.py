"""Do the driving files give the truth back at the start of the small domain?"""
import numpy as np; exec(open('b3/score.py').read().split("V=(")[0].split('"""',2)[2].replace("yt.set_log_level(50)","yt.set_log_level(50)")); 
d=yt.load('run_b3_big/'+sorted(__import__('os').listdir('run_b3_big'))[0]) if 0 else None
a=np.fromfile('b3/frames/ERF_IC_2020_12_28_01_00.bin','<f4',offset=16).astype('f8'); nx,ny,nz=128,128,98; o=2*nx*ny+nx+ny+nz; f=a[o:].reshape(11,nz,ny,nx); r,th,q=f[0],f[4],f[5]; z=a[2*nx*ny+nx+ny:o]; e=461.505/287
p=1e5*(287*r*th*(1+e*q)/1e5)**1.4; T=p/(287*r*(1+e*q)); L=(np.diff(np.log(p),axis=0)+9.81*np.diff(z)[:,None,None]/(287*.5*((T*(1+e*q)/(1+q))[1:]+(T*(1+e*q)/(1+q))[:-1])))*.5*(p[1:]+p[:-1])
print('layers in balance, Pa rms: lowest %.1f, middle %.1f, top %.1f | rain in files kg/kg max %.1e'%(np.sqrt((L[0]**2).mean()),np.sqrt((L[40]**2).mean()),np.sqrt((L[-1]**2).mean()),f[7].max()))
