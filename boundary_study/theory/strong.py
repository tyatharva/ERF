"""strong.py [case...]: does a too strong zone dig a pressure hole at outflow in the fixed program?  Written 2026-12-30, 22:05, before any strong-zone run.  Runs run_m_<c>_strong_h1 (10 cells, 7.5 s) and tuned Davies, main cases, each hour.
At each wall where the files' wind blows out on average (mass-weighted, 0.5 to 5 km): du = the model's outward wind less the files', mean over the zone; hole = (p - p of the files) in the outermost cell less that 10 cells in, mean 0.5 to 5 km, rows 10 to 53; rule = - rho du W / (3 tau).
Judged so: a hole shows if the strong zone's is at least 1 hPa deeper than the tuned one's on average over the outflow walls of a case; the rule is an upper bound if |hole| <= |rule| in most of them."""
import sys,os,glob,numpy as np,yt; from multiprocessing import Pool; yt.set_log_level(50); sys.path.insert(0,'c404'); from cases import CASES; import score as S
def truth(c,h):
    d=CASES[c][0]; a=np.fromfile('c404/%s/hours/ERF_IC_%s_%02d_00.bin'%(d,d,h),'<f4'); nx,ny,nz,nd=map(int,a[:4].view('<i4')); o=4+2*nx*ny+nx+ny+nz; z=a[o-nz:o].astype('f8')[1:65]; f=a[o:].reshape(nd,nz,ny,nx); r,u,v,th,q=[f[k,1:65,30:94,32:96].transpose(2,1,0).astype('f8') for k in (0,1,2,4,5)]
    return u,v,1e5*(r*287*th*(1+q*461.505/287)/1e5)**(1004.5/717.5),r,z
def one(a):
    c,s,r,h=a; p=min(glob.glob(r+'/plt?????'),key=lambda p:abs(S.time(p)-3600*h)); assert abs(S.time(p)-3600*h)<=30; d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); u,v,P=[np.asarray(g[('boxlib',n)]).astype('f8') for n in ('x_velocity','y_velocity','pressure')]
    U,V,Q,rho,z=truth(c,h); K=np.gradient(z)*((z>500)&(z<5000)); K/=K.sum(); W,tau=((10,7.5) if s=='strong' else (5,90.)); o=[]
    for n,(m,t,sg,fl) in dict(west=(u,U,-1,lambda x:x),east=(u,U,1,lambda x:x[::-1]),south=(v,V,-1,lambda x:x.transpose(1,0,2)),north=(v,V,1,lambda x:x.transpose(1,0,2)[::-1])).items():
        m,t,dp,R=[fl(x)[:,10:54] for x in (m,t,P-Q,rho)]; out=(sg*t[:10]*K).sum(-1).mean()
        if out>0: du=(sg*(m-t)[:W]*K).sum(-1).mean(); x=(dp*K).sum(-1).mean(1); o.append((n,h,out,du,(x[0]-x[10])/100,-(R[:W]*K).sum(-1).mean()*du*W*CASES[c][3]/(3*tau)/100))
    return c,s,o
if __name__=='__main__':
    J=[]
    for c in sys.argv[1:] or 'djg':
        for s in ('davies','strong'):
            r=next((r for r in ('run_m_%s_%s_h1'%(c,s),'run_c4_%s_%s_h1'%(c,s)) if os.path.isdir(r+'/plt14416') or len(glob.glob(r+'/plt?????'))>12),None)
            if r: J+=[(c,s,r,h) for h in range(1,13)]
    with Pool(12) as Po: X=Po.map(one,J,chunksize=1)
    for c,s in dict.fromkeys((x[0],x[1]) for x in X):
        o=[q for x in X if x[:2]==(c,s) for q in x[2]]; print('%s %-7s mean over %d outflow walls and hours: hole %+.2f hPa, rule %+.2f, du %+.2f m/s; |hole| within |rule| in %d'%(c,s,len(o),np.mean([q[4] for q in o]),np.mean([q[5] for q in o]),np.mean([q[3] for q in o]),sum(abs(q[4])<=abs(q[5]) for q in o)))
        for n in dict.fromkeys(q[0] for q in o): w=[q for q in o if q[0]==n]; print('   %-6s hole '%n+' '.join('%+5.1f'%q[4] for q in w)+' | rule '+' '.join('%+5.1f'%q[5] for q in w))
