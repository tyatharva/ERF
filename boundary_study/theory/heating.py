"""Steady rain heating (a 30 km wide storm, 10 mm/h, sin profile 1-10 km) in the slice of slice.py, 48 and 96 cells, against a 1200-cell domain.
Error after 1, 2, 3 h in the middle 28 cells: mean theta 1-10 km (K), mean sinking between 1 and 10 km outside the storm (cm/s; truth in brackets), rms wind and theta error."""
import sys; sys.argv=['x']; src=open('theory/slice.py').read().split("S=['davies_aug'")[0]
a="dpsi=-adv(psi,Uh)-Sg[:,None]*oh;"; assert src.count(a)==1; src=src.replace(a,"dpsi=-adv(psi,Uh)-Sg[:,None]*oh+SRC(psi.shape[1]);")
exec(src); zc=run_z=np.asarray(g[('boxlib','z_phys')])[48,48].astype('f8'); zh=.5*(zc[1:]+zc[:-1]); prof=np.where((zh>1e3)&(zh<1e4),np.sin(np.pi*(zh-1e3)/9e3),0); pi=(p/1e5)**.2857; pih=.5*(pi[1:]+pi[:-1]); rh=.5*(rho[1:]+rho[:-1])
Qk=prof*(2.5e6*10/3600.)/(1004.5*(rh*prof*np.diff(zc)).sum())/pih       # K/s of theta: 10 mm/h of rain
alh,thh=.5*(al[1:]+al[:-1]),.5*(th[1:]+th[:-1])
def SRC(N): x=(np.arange(N)-N/2+.5)*dx; return np.outer(-alh/thh*Qk,np.exp(-(x/15e3)**2))
def zero(N): return np.zeros((n-1,N)),np.zeros((1,N)),np.zeros((n,N+1))
S=['davies_aug','davies_wrf','wall_only','open','nscbc_sound','sound_all','modal50','modal20','modal12']
if __name__=='__main__':
    T=3*3600.; J=[('wall_only',1200)]+[(s,N) for N in (48,96) for s in S]
    with Pool(20) as P: R=dict(zip(J,P.map(run,[(s,N,T,zero(N)) for s,N in J],chunksize=1)))
    mid=lambda q,N:(q[0][:,N//2-14:N//2+14],q[1],.5*(q[2][:,1:]+q[2][:,:-1])[:,N//2-14:N//2+14]); th_=lambda q:-q[0]*(thh/alh)[:,None]; tr=(zh>1e3)&(zh<1e4); w_=dph[tr]/dph[tr].sum()
    for N in (48,96):
        print('%d cells | mean theta 1-10 km, K, 1 2 3 h | rms theta error K | rms wind error m/s'%N)
        for s in ['truth']+S:
            o=[[],[],[]]
            for h in (2,4,6):
                t=mid(R['wall_only',1200][h],1200); q=t if s=='truth' else (None if R[s,N] is None else mid(R[s,N][h],N))
                if q is None: [v.append(np.nan) for v in o]; continue
                o[0].append((th_(q)[tr].mean(1)*w_).sum()); o[1].append(np.sqrt((((th_(q)-th_(t))[tr]**2).mean(1)*w_).sum())); lo=zc<1e4; ww=W[lo]/W[lo].sum(); o[2].append(np.sqrt((((q[2]-t[2])[lo]**2).mean(1)*ww).sum()))
            print('  %-12s'%s,' | '.join(' '.join('%6.2f'%v for v in c) for c in o))
