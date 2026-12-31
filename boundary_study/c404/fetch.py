"""fetch.py YYYY-MM-DDTHH...: CONUS404 on its own grid, 124 x 122 columns round the test box, as it comes (no interpolation): c404/raw/<stamp>.npz.  Winds on its own faces; rain of the hour before.  W only for the first hour of a day."""
import sys,os,datetime as dt,numpy as np; sys.path.insert(0,'c404'); from net import dods,BASE; from cases import BYDAY; _,JC,IC,_,_=BYDAY[sys.argv[1][:10].replace('-','_')]; I0,I1,J0,J1=IC-64,IC+59,JC-62,JC+59; nx,ny=I1-I0+1,J1-J0+1; S='[%d:1:%d][%d:1:%d]'
for a in sys.argv[1:]:
    t=dt.datetime.strptime(a,'%Y-%m-%dT%H'); st=t.strftime('%Y-%m-%d_%H:00:00').replace(':','%3A'); mo='wy%d/'%(t.year+(t.month>9))+t.strftime('%Y%m'); f='c404/raw/%s.npz'%t.strftime('%Y_%m_%d_%H')
    if os.path.exists(f): print(a,'there already'); continue
    g=lambda v,nl=50,ex=0,ey=0: dods('%s/%s/wrf3d_d01_%s.nc.dods?%s[0:1:0][0:1:%d]'%(BASE,mo,st,v,nl-1)+S%(J0,J1+ey,I0,I1+ex),(1,nl,ny+ey,nx+ex))[0].astype('f4')
    D={v:g(v) for v in ('TK','P','QVAPOR','QCLOUD','QRAIN','QICE','QSNOW','QGRAUP')}; D['U']=g('U',ex=1); D['V']=g('V',ey=1); D['Z']=g('Z',51)
    if t.hour==0: D['W']=g('W',51)
    for v in ('SST','TSK','PREC_ACC_NC'): D[v]=dods('%s/%s/wrf2d_d01_%s.nc.dods?%s[0:1:0]'%(BASE,mo,st,v)+S%(J0,J1,I0,I1),(1,ny,nx))[0].astype('f4')
    np.savez(f+'.tmp.npz',**D); os.rename(f+'.tmp.npz',f); print(a,'ok, %.0f MB, rain mean %.2f mm, wind max %.0f m/s'%(os.path.getsize(f)/1e6,D['PREC_ACC_NC'].mean(),np.abs(D['U']).max()),flush=True)
