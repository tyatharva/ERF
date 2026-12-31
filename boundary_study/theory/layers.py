"""Moved filling between hourly files: one velocity for all levels and fields (now) against one per layer, and per layer for wind+theta and for moisture apart. Error on the small box's walls below 10 km, all 11 five-minute
times of hours 1-3, December truth."""
import sys,numpy as np; from multiprocessing import Pool
sys.argv=['x','b3/frames','x','x','1','0','5']; exec(open('tools/move_frames.py').read().split("if __name__=='__main__':")[0]); N='b3/frames/ERF_IC_2020_12_28_%02d_%02d.bin'; T=3600.
C=[(0,1000),(1000,2500),(2500,4500),(4500,7000),(7000,10001)]
def fit(A,B,Q,zs):
    x,y,z=A[2:5]; c=x[1]-x[0]; box=np.ix_((y>=Y[0])&(y<=Y[1]),(x>=X[0])&(x<=X[1])); P=[(A[5][q][k].astype('f8'),B[5][q][k].astype('f8')) for q in Q for k in [np.abs(z-t).argmin() for t in zs]]; S=[p[0][box].var()+p[1][box].var()+1e-20 for p in P]
    J=lambda u,v:np.mean([np.mean((mv(a,u*T/2,v*T/2,c)-mv(b,-u*T/2,-v*T/2,c))[box]**2)/s for (a,b),s in zip(P,S)]); u,v=min(((J(u,v),u,v) for u in range(-8,41,4) for v in range(-20,33,4)))[1:]
    for st in (2,1): u,v=min(((J(a,b),a,b) for a in (u-st,u,u+st) for b in (v-st,v,v+st)))[1:]
    return u,v
def one(h):
    A,B=frame(N%(h,0)),frame(N%(h+1,0)); x,y,z=A[2:5]; c=x[1]-x[0]; F={'blend':lambda q,k:(0,0)}; g=fit(A,B,(1,2,4,5),(1000,3000,5500)); F['one']=lambda q,k:g
    L=[fit(A,B,(1,2,4,5),np.linspace(a,b,3)) for a,b in C]; W=[fit(A,B,(1,2,4),np.linspace(a,b,3)) for a,b in C]; M=[fit(A,B,(5,),np.linspace(a,b,3)) for a,b in C]; i=lambda k:min(sum(z[k]>=b for a,b in C),4); F['layers']=lambda q,k:L[i(k)]; F['layers, moisture apart']=lambda q,k:(M if q>4 else W)[i(k)]
    ix=[np.abs(x-c_).argmin() for c_ in (-345e3,-201e3)]; iy=[np.abs(y-c_).argmin() for c_ in (-45e3,99e3)]; K=np.where(z<1e4)[0][::3]; E={n:np.zeros(6) for n in F}
    for m in (15,30,45):
        s=m/60; t=frame(N%(h,m))[5]
        for n,f in F.items():
            for a,q in enumerate((1,2,4,5,7,9)):
                for k in K: u,v=f(q,k); d=(1-s)*mv(A[5][q,k],u*s*T,v*s*T,c)+s*mv(B[5][q,k],-u*(1-s)*T,-v*(1-s)*T,c)-t[q,k]; E[n][a]+=np.mean(np.r_[d[iy[0]:iy[1],ix[0]],d[iy[0]:iy[1],ix[1]],d[iy[0],ix[0]:ix[1]],d[iy[1],ix[0]:ix[1]]].astype('f8')**2)/len(K)/3
    return g,L,M,E
with Pool(3) as P: R=P.map(one,(1,2,3))
for r in R: print('one',r[0],'layers',r[1],'moisture',r[2])
b=np.sqrt(sum(r[3]['blend'] for r in R)/3)
for n in R[0][3]: e=np.sqrt(sum(r[3][n] for r in R)/3); print('%-24s error as share of blending: '%n+'  '.join('%s %.2f'%(f,v) for f,v in zip(('u','v','theta','qv','rain','snow'),e/b)))
