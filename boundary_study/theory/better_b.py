"""Hide an hour, predict it from its neighbours (2 h gap), compare at the four walls of the 48-cell domain and over it, below 12 km.  Ways to fill the gap:
fade: linear in time. one: one pattern velocity (B now). level: a velocity per height (smoothed), from u,v,theta,qv together.
local: per height and in 5 x 4 overlapping patches (smooth field of velocities). Search is on the outer hours only."""
import sys,glob,os,numpy as np; from multiprocessing import Pool; from scipy.ndimage import shift as sh,map_coordinates as mc,gaussian_filter1d as g1,gaussian_filter as gf
Dd=os.path.expanduser('~/ERF/pod_data_hourly_ice/CONUS404Data_3D/'); FS=sorted(glob.glob(Dd+'*.bin')); FQ=(1,2,4,5); T=7200.
def rd(p): a=np.fromfile(p,'<f4',offset=16); k=238*142; return a[2*k:2*k+238],a[2*k+238:2*k+380],a[2*k+380:2*k+426],a[2*k+426:].reshape(11,46,142,238).astype('f8')
x,y,z,_=rd(FS[0]); c=3e3; KZ=np.where(z<=12000)[0]; ix=np.where((x>=-345e3)&(x<=-201e3))[0]; iy=np.where((y>=-45e3)&(y<=99e3))[0]
def cost(a,b,u,v,box): # mismatch at mid-time after moving both, normalised
    s=(v*T/2/c,u*T/2/c); r=0
    for p,q in zip(a,b): d=(sh(p,s,order=1,mode='nearest')-sh(q,(-s[0],-s[1]),order=1,mode='nearest'))[box]; r+=(d**2).mean()/(p[box].var()+q[box].var()+1e-12)
    return r
def search(a,b,box,u0=12,v0=-2,far=True):
    R=[(cost(a,b,u,v,box),u,v) for u in range(-8,45,6) for v in range(-20,33,6)] if far else [(cost(a,b,u0,v0,box),u0,v0)]; _,u,v=min(R)
    for st in (3,1): _,u,v=min((cost(a,b,p,q,box),p,q) for p in (u-st,u,u+st) for q in (v-st,v,v+st))
    return u,v
big=np.s_[14:128,24:200]
def level(j):
    k,A,B=j; a=[A[q] for q in range(4)]; b=[B[q] for q in range(4)]; return search(a,b,big)
def patch(j):
    k,A,B,u0,v0=j; o=np.zeros((4,5,2)); 
    for m in range(4):
        for n in range(5):
            cy,cx=20+34*m,30+44*n; box=np.s_[max(0,cy-26):cy+26,max(0,cx-34):cx+34]; o[m,n]=search(list(A),list(B),box,u0,v0,False)
    return o
def move(A,B,U,V): # U,V m/s fields (ny,nx) or numbers; weights half
    Y,X=np.mgrid[0:142,0:238].astype('f8'); dx,dy=U*T/2/c,V*T/2/c; return .5*mc(A,[Y-dy,X-dx],order=1,mode='nearest')+.5*mc(B,[Y+dy,X+dx],order=1,mode='nearest')
if __name__=='__main__':
    names=['fade','one','level','local']; E={n:[] for n in names}; S=[]; hrs=range(0,len(FS)-2)
    with Pool(26) as P:
        for h in hrs:
            A,C,B=[rd(FS[h+i])[3] for i in range(3)]; pick=[np.abs(z-t).argmin() for t in (1000,3000,5500)]
            u1,v1=search([A[q][k] for q in FQ for k in pick],[B[q][k] for q in FQ for k in pick],big); lv=np.array(P.map(level,[(k,A[list(FQ),k],B[list(FQ),k]) for k in KZ],chunksize=1),float); ls=g1(lv,1.5,axis=0,mode='nearest')
            pt=np.array(P.map(patch,[(k,A[list(FQ),k],B[list(FQ),k],int(round(ls[i,0])),int(round(ls[i,1]))) for i,k in enumerate(KZ)],chunksize=1)); pt=g1(pt,1.5,axis=0,mode='nearest'); Y,X=np.mgrid[0:142,0:238]; pc=[(Y-20)/34.,(X-30)/44.]
            jobs=[]; 
            for i,k in enumerate(KZ):
                loc=[mc(pt[i,...,w],pc,order=1,mode='nearest') for w in (0,1)]
                for q in FQ+(9,): jobs+=[(A[q,k],B[q,k],0*Y+0.,0*Y+0.),(A[q,k],B[q,k],u1+0.*Y,v1+0.*Y),(A[q,k],B[q,k],ls[i,0]+0.*Y,ls[i,1]+0.*Y),(A[q,k],B[q,k],*loc)]
            M=np.array(P.starmap(move,jobs,chunksize=8)).reshape(len(KZ),5,4,142,238)
            for j,n in enumerate(names):
                e=M[:,:,j]-np.stack([C[q,KZ] for q in FQ+(9,)],1); r=lambda d:(d**2).mean((0,2)) if d.ndim==3 else (d**2).mean((0,2,3)); E[n].append([sum(r(d) for d in (e[:,:,iy,ix[0]],e[:,:,iy,ix[-1]],e[:,:,iy[0]][:,:,ix],e[:,:,iy[-1]][:,:,ix]))/4,r(e[:,:,iy][:,:,:,ix])])
            S.append((os.path.basename(FS[h+1])[7:20],u1,v1,ls[[8,21,33],0].round().tolist(),ls[[8,21,33],1].round().tolist()))
    print('hour hidden: one velocity; velocity at %d %d %d m'%tuple(z[[8,21,33]])); print('\n'.join('  %s (%d,%d) u %s v %s'%s for s in S))
    for w,nm in ((0,'four walls'),(1,'whole 48-cell area')):
        print(nm+', rms error over %d hidden hours: u v (m/s) theta (K) qv qs (g/kg)'%len(S)); f=np.sqrt(np.mean([e[w] for e in E['fade']],0))
        for n in names: r=np.sqrt(np.mean([e[w] for e in E[n]],0)); print('  %-6s'%n,' '.join('%6.3f (%+3.0f%%)'%(v*s,100*(v/b-1)) for v,b,s in zip(r,f,(1,1,1,1e3,1e3))))
