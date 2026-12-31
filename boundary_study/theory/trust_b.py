"""trust_b.py: moved weather (B) where it earns it.  B shifts both hourly files with one velocity to the time wanted; it is worse than fading where the weather stands still (January, east wall).
Here each place is given a weight for moved, w = Jf^p/(Jf^p+Jm^p): Jf = how much the two files differ in place, Jm = how much they differ after both are moved to mid-time, each smoothed over L km.
Only the two outer files are used.  Test: hide an hour, predict it (2 h gap), rms error at the four walls of the 48-cell box below 10 km.
'map' = one weight for all heights and fields; 'level' = one per height."""
import sys,glob,os,numpy as np; from multiprocessing import Pool; from scipy.ndimage import shift as sh,gaussian_filter as gf
S={'December':sorted(glob.glob(os.path.expanduser('~/ERF/pod_data_hourly_ice/CONUS404Data_3D/*.bin'))),'January':sorted(glob.glob('storm2/raw/3d/*.bin'))}; Q=(1,2,4,5,9); T=7200.; c=3e3
def rd(p): a=np.fromfile(p,'<f4',offset=16); k=238*142; return a[2*k:2*k+238],a[2*k+238:2*k+380],a[2*k+380:2*k+426],a[2*k+426:].reshape(11,46,142,238)[list(Q)].astype('f8')
mv=lambda f,u,v,s:np.stack([[sh(k,(v*T*s/c,u*T*s/c),order=1,mode='nearest') for k in q] for q in f]); OPT=[(m,L,p) for m in ('map','level') for L in (30,60,120) for p in (1,2,4)]
def one(a):
    n,h=a; F=S[n]; (x,y,z,A),(_,_,_,C),(_,_,_,B)=[rd(F[h+i]) for i in range(3)]; big=np.s_[14:128,24:200]; pk=[np.abs(z-t).argmin() for t in (1000,3000,5500)]; P=[(A[q][k],B[q][k]) for q in range(4) for k in pk]; V=[p[big].var()+q[big].var()+1e-12 for p,q in P]
    J=lambda u,v:np.mean([((sh(p,(v*T/2/c,u*T/2/c),order=1,mode='nearest')-sh(q,(-v*T/2/c,-u*T/2/c),order=1,mode='nearest'))[big]**2).mean()/w for (p,q),w in zip(P,V)])
    _,u,v=min((J(u,v),u,v) for u in range(-8,33,4) for v in range(-16,29,4))
    for st in (2,1): _,u,v=min((J(p,q),p,q) for p in (u-st,u,u+st) for q in (v-st,v,v+st))
    K=z<=10000; A,B,C=A[:,K],B[:,K],C[:,K]; Am,Bm=mv(A,u,v,.5),mv(B,u,v,-.5); fade,move=.5*(A+B),.5*(Am+Bm); sd=np.sqrt((A[:4]-A[:4].mean((2,3),keepdims=True)).var((2,3),keepdims=True))+1e-12
    jf,jm=[(((a-b)[:4]/sd)**2).mean(0) for a,b in ((A,B),(Am,Bm))]; X=[np.abs(x-t).argmin() for t in (-345e3,-201e3)]; Y=[np.abs(y-t).argmin() for t in (-45e3,99e3)]; ix=slice(X[0],X[1]+1); iy=slice(Y[0],Y[1]+1)
    e=lambda f:[[(((f-C)[q][...,iy,X[0]] if w==0 else (f-C)[q][...,iy,X[1]] if w==1 else (f-C)[q][...,Y[0],ix] if w==2 else (f-C)[q][...,Y[1],ix])**2).mean() for w in range(4)] for q in range(5)]
    R={'fade':e(fade),'moved':e(move)}; W={}
    for m,L,p in OPT:
        s=L/3.; g=(lambda j:gf(j.mean(0),s)[None]) if m=='map' else (lambda j:np.stack([gf(k,s) for k in j])); f_,m_=g(jf)**p,g(jm)**p; w=(f_/(f_+m_+1e-30))[None]; R[m,L,p]=e(w*move+(1-w)*fade); W[m,L,p]=[float(w[0,0][iy,X[0]].mean()),float(w[0,0][iy,X[1]].mean())]
    return n,h,(u,v),R,W
if __name__=='__main__':
    J=[(n,h) for n in S for h in range(len(S[n])-2)]
    with Pool(12) as P: O=P.map(one,J,chunksize=1)
    tot={}
    for n in S:
        o=[r for r in O if r[0]==n]; E={k:np.sqrt(np.mean([r[3][k] for r in o],0)) for k in o[0][3]}; f=E['fade']; print('\n%s, %d hidden hours. change of error against fading, %%: u v theta qv (mean of 4) at W E S N | all walls u v theta qv snow'%(n,len(o)))
        for k in E:
            r=100*(E[k]/f-1); aw=100*(np.sqrt((E[k]**2).mean(1))/np.sqrt((f**2).mean(1))-1); tot[n,k]=aw[:4].mean(); 
            if k in ('fade','moved') or k[2]==2 or k[1:]==(60,4): print('  %-18s '%str(k).replace("'",'')+' '.join('%+4.0f'%v for v in r[:4].mean(0))+' | '+' '.join('%+4.0f'%v for v in aw)+' | mean %+.1f'%aw[:4].mean())
    for a,b in (('December','January'),('January','December')): k=min(OPT,key=lambda k:tot[a,k]); print('best on %s: %s (%+.1f%%); on %s it gives %+.1f%%, plain moved %+.1f%%'%(a,k,tot[a,k],b,tot[b,k],tot[b,'moved']))
