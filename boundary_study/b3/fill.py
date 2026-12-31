"""fill.py <dir with the truth's files every hour (or oftener)> <day> <first hour> <last hour> <out faded> <out moved>: the hours filled to every 5 min both ways, by the same code (move_frames.py between(), velocity 0 for faded).
The last hour is written again 5 min later, for the run's last minute."""
import sys,os,shutil,numpy as np; from multiprocessing import Pool
I,D,H0,H1,OF,OM=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),sys.argv[5],sys.argv[6]
sys.argv=['x',I,'x','x','1','0','5']; exec(open('tools/move_frames.py').read().split("if __name__=='__main__':")[0]); N=lambda d,h,m:'%s/ERF_IC_%s_%02d_%02d.bin'%(d,D,h,m)
def hr(h):
    A,B=frame(N(I,h,0)),frame(N(I,h+1,0)); u,v,r=velocity(A,B,3600.)
    for o,a,b in ((OF,0,0),(OM,u,v)):
        for m in range(0,60,5):
            raw=A[0].copy()
            if m: raw[A[1]:]=between(A,B,m/60,3600.,a,b).ravel()
            raw.tofile(N(o,h,m))
    return h,u,v,r
if __name__=='__main__':
    for o in (OF,OM): os.makedirs(o,exist_ok=False)
    with Pool(4) as P: R=P.map(hr,range(H0,H1))
    for o in (OF,OM):
        for m in (0,5): shutil.copy(N(I,H1,0),N(o,H1,m))
    print('moves at',[(q[1],q[2]) for q in R],'| files',len(os.listdir(OF)),len(os.listdir(OM)))
