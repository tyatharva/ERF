"""tblend.py <case>...: Tf3 = the files of truth.py's Th3 (hours 0 3 6 9 12 of the larger ERF run), but blended in time at each point in place of moved, and the deck of the gentle zone that reads them."""
import sys,os,re,shutil,numpy as np; from multiprocessing import Pool; cs=sys.argv[1:]; sys.path[:0]=['c404']; from cases import CASES; from truth import N
def gap(a):
    c,h=a; day,_,_,D,_=CASES[c]; sys.argv=['x','x','x','x','1','0','5']; e={}; exec(open('tools/move_frames.py').read().split("if __name__=='__main__':")[0],e); e['X']=e['Y']=(-32*D,32*D)
    A,C=e['frame'](N(day,'Thours',h)),e['frame'](N(day,'Thours',h+3))
    for m in range(0,180,5):
        raw=A[0].copy()
        if m: raw[A[1]:]=e['between'](A,C,m/180,10800.,0,0).ravel()
        raw.tofile(N(day,'Tf3',h+m//60,m%60))
for c in cs:
    day=CASES[c][0]; d='c404/%s/Tf3'%day; os.makedirs(d,exist_ok=False)
    with Pool(8) as P: P.map(gap,[(c,h) for h in (0,3,6,9)],chunksize=1)
    [shutil.copy(N(day,'Thours',12),N(day,'Tf3',12,m)) for m in (0,5)]
    s=open('decks/inputs_tr_%s_davies_h3'%c).read(); assert s.count(day+'/Th3')==1; open('decks/inputs_tr_%s_davies_f3'%c,'w').write(s.replace(day+'/Th3',day+'/Tf3'))
    r=lambda q,h,m:np.fromfile(N(day,q,h,m),'<f4'); a=r('Thours',6,0); nx,ny,nz=map(int,a[:3].view('<i4')); o=4+2*nx*ny+nx+ny+nz; mid=(a.astype('f8')+r('Thours',9,0))[o:]/2
    print(day,len(os.listdir(d)),'files | hour 6 as Thours:',np.array_equal(r('Tf3',6,0),a),'| halfway against the mean of the two, largest gap over the largest value %.1e'%(abs(r('Tf3',7,30)[o:]-mid).max()/abs(mid).max()),'| moved file differs:',not np.array_equal(r('Tf3',7,30),r('Th3',7,30)))
