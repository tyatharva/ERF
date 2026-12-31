"""The truth's hourly files with the weather moved along between them (tools/move_frames.py, between()), a file every 5 min: b3/frames_mv. After 04:00 the truth's own files, as in b3/hourly.py.
Prints how far each filling is from the truth on the small box's four walls, below 10 km."""
import sys,os,shutil,numpy as np; from multiprocessing import Pool
sys.argv=['x','b3/frames','x','x','1','0','5']; exec(open('tools/move_frames.py').read().split("if __name__=='__main__':")[0])
os.makedirs('b3/frames_mv',exist_ok=True); N='b3/%s/ERF_IC_2020_12_28_%02d_%02d.bin'
def hr(h):
    A,B=frame(N%('frames',h,0)),frame(N%('frames',h+1,0)); u,v,r=velocity(A,B,3600.); x,y,z=A[2:5]; ix=[np.abs(x-c).argmin() for c in (-345e3,-201e3)]; iy=[np.abs(y-c).argmin() for c in (-45e3,99e3)]; K=z<1e4; o=[]
    for m in range(0,60,5):
        raw=A[0].copy()
        if m: raw[A[1]:]=between(A,B,m/60,3600.,u,v).ravel()
        raw.tofile(N%('frames_mv',h,m))
        if m==30:
            T=frame(N%('frames',h,m))[5]; L=frame(N%('frames_hr',h,m))[5]; M=raw[A[1]:].reshape(T.shape)
            for q in (1,2,4,5): w=lambda d:np.sqrt(np.mean(np.concatenate([(d[q][K][:,iy[0]:iy[1],i].ravel()) for i in ix]+[(d[q][K][:,j,ix[0]:ix[1]].ravel()) for j in iy]).astype('f8')**2)); o.append((w(L-T),w(M-T)))
    return u,v,r,o
if __name__=='__main__':
    with Pool(3) as P: R=P.map(hr,(1,2,3))
    for t in range(240,291,5): shutil.copy(N%('frames',t//60,t%60),N%('frames_mv',t//60,t%60))
    for h,(u,v,r,o) in zip((1,2,3),R): print('hour %d: moves at %d, %d m/s; half past, error at the walls blended -> moved: '%(h,u,v)+'  '.join('%s %.3g -> %.3g'%(n,*[s*c for c in e]) for (n,s),e in zip((('u',1),('v',1),('theta',1),('qv g/kg',1e3)),o)))
    print(len(os.listdir('b3/frames_mv')),'files')
