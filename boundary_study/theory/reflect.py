"""reflect.py <hour> <plt> LABEL=RUN...: the model's departure from the driving data, split into vertical modes.  (1) share of its energy in each group of modes, 10+ cells
from the walls, and how much of each is u,v rather than pressure.  (2) at each wall, 3-6 cells in: outgoing (un + f/c) and incoming (un - f/c) amplitude, where f = p'/rho.
The departure at the start, which is all interpolation, is taken off.  Nothing should come in: incoming/outgoing near 1 means the wall sends waves back (or that the departures are not waves at all, which have both alike)."""
import sys,numpy as np
from scipy.linalg import eigh
exec(open('theory/balance.py').read().split("M=[run(p)")[0].split('"""',2)[2]); R=''; h=int(sys.argv[1]); G_=[frame('frames_dry/3d/ERF_IC_2020_12_28_0%d_00.bin'%q) for q in (0,h)]; e_=461.505/287
def dep(m,z,x0,y0,G):
    n=m['theta'].shape[0]; X=x0+3e3*(np.arange(n)+.5); Y=y0+3e3*(np.arange(n)+.5); Q=np.stack(np.meshgrid(z,Y,X,indexing='ij'),-1); I=lambda f:RI((G[2],G[1],G[0]),f)(Q).transpose(2,1,0); F=G[3]
    pd=np.exp(I(np.log(1e5*(287*F[0]*F[4]*(1+e_*F[5])/1e5)**(1/(1-287/1004.5))))); return m['x_velocity']-I(F[1]),m['y_velocity']-I(F[2]),(m['pressure']-pd)/(m['density']*(1+m['qv'])),m['theta']-I(F[4])
def modes(m,z):
    p,th=m['pressure'].mean((0,1)),m['theta'].mean((0,1)); al=1/(m['density']*(1+m['qv'])).mean((0,1)); n=len(p); dp=-np.diff(p); S=np.maximum((al[1:]+al[:-1])/(th[1:]+th[:-1])*np.diff(th)/dp,1e-9); K=np.zeros((n,n)); W=.5*(np.r_[p[0],p[:-1]]-np.r_[p[1:],p[-1]])
    for k in range(n-1): q=1/(S[k]*dp[k]); K[k,k]+=q; K[k+1,k+1]+=q; K[k,k+1]-=q; K[k+1,k]-=q
    K[0,0]+=1/al[0]; ev,E=eigh(K,np.diag(W)); return 1/np.sqrt(ev),E,W
Gr=[('mode 0 (289)',0,1),('1 (85)',1,2),('2-4 (41-22)',2,5),('5-9',5,10),('10+',10,96)]
for a in sys.argv[3:]:
    n,r=a.split('='); d=yt.load(r+'/'+sys.argv[2]); m=run(r+'/'+sys.argv[2]); x0,y0=[float(v) for v in d.domain_left_edge[:2]]; z=m['z_phys'][5,5]; D1,D0=dep(m,z,x0,y0,G_[1]),dep(run(r+'/plt00000'),z,x0,y0,G_[0]); print('   (interpolation alone, taken off: f rms %.1f of %.1f m2/s2)'%tuple(np.sqrt((q[2]**2).mean()) for q in (D0,D1))); u,v,f,t=[a_-b_ for a_,b_ in zip(D1,D0)]; c,E,W=modes(m,z); P=lambda q:np.einsum('ijk,k,km->ijm',q,W,E); U,V,H=P(u),P(v),P(f)/c; s=np.s_[10:-10,10:-10]
    ke=(U[s]**2+V[s]**2).mean((0,1)); pe=(H[s]**2).mean((0,1)); tot=(ke+pe).sum(); print('%s, hour %d: rms wind %.2f m/s (mass mean); share of energy: '%(n,h,np.sqrt(ke.sum()/W.sum()))+' | '.join('%s %.0f%% (wind part %.0f%%)'%(g,100*(ke+pe)[i:j].sum()/tot,100*ke[i:j].sum()/(ke+pe)[i:j].sum()) for g,i,j in Gr))
    for w,q,un in (('W',np.s_[3:7,10:-10],-U),('E',np.s_[-7:-3,10:-10],U),('S',np.s_[10:-10,3:7],-V),('N',np.s_[10:-10,-7:-3],V)):
        o,i_=(un+H)[q],(un-H)[q]; A=lambda y,i,j:np.sqrt((y[...,i:j]**2).sum(-1).mean()/W.sum()); print('   %s wall, outgoing / incoming m/s: '%w+' | '.join('%s %.2f/%.2f = %.2f'%(g,A(o,i,j),A(i_,i,j),A(i_,i,j)/A(o,i,j)) for g,i,j in Gr[:4]))
