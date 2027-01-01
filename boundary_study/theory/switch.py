"""switch.py: what is special about the boundary where the characteristic scheme failed (Carolina summer, west)?  Every 10 min (the renewals), 10 cases, 4 boundaries, 12 h: number of waves slower than 0.5 m/s; and the share of a departure of the wind at a level that the boundary gives back at that level (diagonal of P, 0 = driving data, 1 = copy of the inside), lowest six levels: how often it jumps by more than 0.5 between renewals, without and with the limit of 0.5 m/s."""
from charlib import *; from multiprocessing import Pool
def one(a):
    c,t=a; F,z=read(c,t); o=[]
    for w in range(4): col=column(F,w); A,sc,_,_=matrix(*col); P0,e,_=project(A,0.); P5,_,_=project(A,.5); o.append(np.r_[(abs(e)<.5).sum(),np.diag(P0)[64:70],np.diag(P5)[64:70],col[3][:6].mean()])
    return a,o
if __name__=='__main__':
    with Pool(8) as P: X=dict(P.map(one,[(c,t) for c in C10 for t in range(0,720,10)],chunksize=4))
    A={c:np.array([X[c,t] for t in range(0,720,10)]) for c in C10}; np.savez('t/switch.npz',**A); print('boundaries with a jump or 30 slow waves and more: most slow waves, hours with 30 or more | jumps without, with the limit, 12 h | the same in the first 170 min | largest mean outward wind of the six levels in the first 3 h')
    for c in C10:
        for w in range(4):
            a=A[c][:,w]; j=[(abs(np.diff(a[:,k:k+6],axis=0)).max(1)>.5) for k in (1,7)]
            if j[0].any() or j[1].any() or a[:,0].max()>=30: print('  %-3s %-5s %3d, %4.1f h | %2d %2d | %2d %2d | %+.2f'%(c,SIDE[w],a[:,0].max(),(a[:,0]>=30).sum()/6,j[0].sum(),j[1].sum(),j[0][:17].sum(),j[1][:17].sum(),a[:18,13].max()))
    a=A['e6'][:18,0]; print('failed boundary, lowest level, share given back every 10 min:\n  without the limit',a[:,1].round(2),'\n  with             ',a[:,7].round(2),'\n  slow waves',a[:,0].astype(int),'\n  mean outward wind, six levels',a[:,13].round(2))
