"""truth.py: the same-model test.  ERF on 108 x 108 columns (gentle zone, hourly moved CONUS404 data) gives both the driving data of the 64 x 64 runs and the reference they are scored against, so that no difference between two models is in the score.
  truth.py deck <case>...    the deck of the larger run and those of the small ones (decks/inputs_tr_<case>_<scheme>_<h1|h3>)
  truth.py files <case>      its hourly plotfiles as driving files on the 108 columns, moved fields every 5 min from data every 1 and 3 h: c404/<day>/Thours, Th1, Th3 (as build.py)
  truth.py score <case>...   wind, theta, vapour errors against the larger run, mean of hours 1 to 12, middle and outer cells: c404/truth.npz"""
import sys,os,re,glob,shutil,numpy as np; from multiprocessing import Pool; sys.path[:0]=['c404','score']; from cases import CASES
M,V=54,('density','x_velocity','y_velocity','z_velocity','theta','qv','qc','qrain','qi','qsnow','qgraup')
SCH=('davies','strong','wall','slow'); SLOW='erf.nscbc_modal_wind_slow = 0.5\n'; RUN=lambda c:'run_tr_%s_truth'%c; N=lambda day,d,h,m=0:'c404/%s/%s/ERF_IC_%s_%02d_%02d.bin'%(day,d,day,h,m)
def r(s,k,v): s,c=re.subn(r'(?m)^%s\s*=.*$'%re.escape(k),lambda _:'%s = %s'%(k,v),s); assert c==1,(k,c); return s
def deck(c):
    day,_,_,D,_=CASES[c]; s=open('decks/inputs_c4_%s_davies_h1'%c).read(); t=s
    for k,v in {'geometry.prob_lo':'%.1f %.1f 0.0'%(-M*D,-M*D),'geometry.prob_hi':re.sub(r'^\S+ \S+','%.1f %.1f'%(M*D,M*D),re.search(r'(?m)^geometry.prob_hi = (.*)$',s).group(1)),'amr.n_cell':'%d %d 64'%(2*M,2*M),'amr.max_grid_size':'%d'%(2*M),'amr.blocking_factor':'4'}.items(): t=r(t,k,v)
    open('decks/inputs_tr_%s_truth'%c,'w').write(t); X=np.arange(-M-2,M+3)*D
    with open('c404/terrain_108_%s.txt'%c,'w') as o: o.write('%d\n%d\n'%(len(X),len(X))); o.write('\n'.join('%f'%v for v in np.r_[X,X])+'\n'+'0.000000\n'*len(X)**2)
    for m in SCH:
        s=open('decks/inputs_c4_%s_%s_h1'%(c,'wind' if m=='slow' else m)).read()+(SLOW if m=='slow' else '')
        for h in ('h1','h3'): open('decks/inputs_tr_%s_%s_%s'%(c,m,h),'w').write(r(r(s,'erf.custom_binary.boundary_data_dir','"../c404/%s/T%s"'%(day,h)),'erf.custom_binary.init_file','"../%s"'%N(day,'Thours',0)))
def one(a):
    c,h=a; import yt; yt.set_log_level(50); import score as S; day,_,_,D,_=CASES[c]; p=min(glob.glob(RUN(c)+'/plt?????'),key=lambda p:abs(S.time(p)-3600*h)); assert abs(S.time(p)-3600*h)<30,(p,h)
    d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); F=[np.asarray(g[('boxlib',n)]).astype('f8').transpose(2,1,0) for n in V]
    a=np.fromfile(N(day,'hours',0),'<f4'); nx,ny,nz=map(int,a[:3].view('<i4')); L=a[4:4+2*nx*ny].reshape(2,ny,nx)[:,62-M:62+M,64-M:64+M]; z=a[4+2*nx*ny+nx+ny:][:nz].astype('f8'); zc=z[1:65]; assert abs(np.asarray(g[('boxlib','z_phys')])[0,0]-zc).max()<1
    k=287/1004.5; e=461.505/287
    def ext(k0,zt):                                          # density that the weight of the air asks for at height zt, theta and vapour of level k0
        q,th=F[5][k0],F[4][k0]; P=1e5*(287*F[0][k0]*th*(1+e*q)/1e5)**(1/(1-k)); T=th*(P/1e5)**k; p=P*np.exp(-9.81*(zt-zc[k0])/(287*T*(1+e*q)/(1+q))); return 1e5/(287*th*(1+e*q))*(p/1e5)**(1-k)
    F=[np.concatenate([(ext(0,z[0]) if n==0 else 0*f[0] if n==3 else f[0])[None],f]+[(ext(-1,t) if n==0 else 0*f[-1] if n==3 else f[-1])[None] for t in z[65:]]) for n,f in enumerate(F)]; x=(np.arange(-M,M)+.5)*D
    with open(N(day,'Thours',h),'wb') as o: np.array([2*M,2*M,nz,11],'<i4').tofile(o); [np.asarray(v,'<f4').tofile(o) for v in (L,x,x,z)]; [f.astype('<f4').tofile(o) for f in F]
def gap(a):
    c,h,n=a; day,_,_,D,_=CASES[c]; sys.argv=['x','x','x','x','1','0','5']; e={}; exec(open('tools/move_frames.py').read().split("if __name__=='__main__':")[0],e); e['X']=e['Y']=(-32*D,32*D)
    A,C=e['frame'](N(day,'Thours',h)),e['frame'](N(day,'Thours',h+n)); u,v,q=e['velocity'](A,C,3600.*n)
    for m in range(0,60*n,5):
        raw=A[0].copy()
        if m: raw[A[1]:]=e['between'](A,C,m/(60*n),3600.*n,u,v).ravel()
        raw.tofile(N(day,'Th%d'%n,h+m//60,m%60))
    return n,h,int(u),int(v),round(float(q),2)
def err(a):
    import score as S
    c,s,h=a; R='run_tr_%s_%s'%(c,s)
    if not os.path.isdir(R): return a,None
    x,t=S.run((R,h)),S.run((RUN(c),h)); return a,None if x is None else S.err(x[0],t[0],S.frame(c,'hours',h)[1])+[x[1],t[1]]
if __name__=='__main__':
    job,cs=sys.argv[1],sys.argv[2:]
    if job=='deck': [deck(c) for c in cs]; print('decks written')
    elif job=='files':
        for c in cs:
            day=CASES[c][0]; [os.makedirs('c404/%s/%s'%(day,d),exist_ok=False) for d in ('Thours','Th1','Th3')]
            with Pool(8) as P: P.map(one,[(c,h) for h in range(13)],chunksize=1); G=P.map(gap,[(c,h,3) for h in (0,3,6,9)]+[(c,h,1) for h in range(12)],chunksize=1)
            [shutil.copy(N(day,'Thours',12),N(day,d,12,m)) for d in ('Th1','Th3') for m in (0,5)]; print(day,[(d,len(os.listdir('c404/%s/%s'%(day,d)))) for d in ('Thours','Th1','Th3')],'moves (every, from, u, v, mismatch left):',G)
    else:
        SET=[m+'_'+h for h in ('h1','h3') for m in SCH]
        with Pool(8) as P: X=dict(P.map(err,[(c,s,h) for c in cs for s in SET for h in range(1,13)],chunksize=4))
        ok=lambda c,s:all(X[c,s,h] is not None for h in range(1,13)); W={(c,s):np.array([X[c,s,h][:6] for h in range(1,13)]) for c in cs for s in SET if ok(c,s)}
        for q,n in ((0,'wind, m/s, middle'),(1,'theta, K, middle'),(2,'vapour, g/kg, middle'),(3,'wind, m/s, outer ten cells')):
            print('\n%s\n%-4s'%(n,'')+' '.join('%10s'%s for s in SET)+' |      range   interval'); 
            for c in cs: v={s:W[c,s][:,q].mean() for s in SET if (c,s) in W}; a=[v[m+'_h1'] for m in SCH if m+'_h1' in v]; print('%-4s'%c+' '.join('%10.3f'%v.get(s,np.nan) for s in SET)+' | %10.3f %10.3f'%(np.ptp(a) if a else np.nan,v.get('davies_h3',np.nan)-v.get('davies_h1',np.nan)))
        print('\nrain, 12 h, middle: amount over the reference / correlation'); m=S_mid=None; import score as S
        for c in cs: print('%-4s'%c+' '.join('%10s'%('%.2f/%.2f'%(X[c,s,12][6][S.mid].mean()/X[c,s,12][7][S.mid].mean(),np.corrcoef(X[c,s,12][6][S.mid],X[c,s,12][7][S.mid])[0,1]) if ok(c,s) else '-') for s in SET))
        rain=[[X[c,s,12][6][S.mid].mean(),X[c,s,12][7][S.mid].mean(),np.corrcoef(X[c,s,12][6][S.mid],X[c,s,12][7][S.mid])[0,1]] for c,s in W]   # of the run, of the reference, correlation
        np.savez('c404/truth.npz',keys=np.array(['%s %s'%k for k in W]),byhour=np.array(list(W.values())),rain=np.array(rain))
