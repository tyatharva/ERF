"""thvel.py <case>...: as hvel.py for the same-model test: Tv3 = the files of truth.py's Th3, moved with the mean of the three hourly velocities of each gap (t/truth_files.txt); and the deck of the gentle zone that reads them."""
import sys,os,re,shutil,numpy as np; from multiprocessing import Pool; cs=sys.argv[1:]; sys.path[:0]=['c404']; from cases import CASES; from truth import N
V={(l[:10],int(n),int(h)):(int(u),int(v)) for l in open('t/truth_files.txt') for n,h,u,v in re.findall(r'\((\d+), (\d+), (-?\d+), (-?\d+),',l)}
def gap(a):
    c,h=a; day,_,_,D,_=CASES[c]; sys.argv=['x','x','x','x','1','0','5']; e={}; exec(open('tools/move_frames.py').read().split("if __name__=='__main__':")[0],e); e['X']=e['Y']=(-32*D,32*D)
    A,C=e['frame'](N(day,'Thours',h)),e['frame'](N(day,'Thours',h+3)); u,v=np.mean([V[day,1,h+k] for k in range(3)],0)
    for m in range(0,180,5):
        raw=A[0].copy()
        if m: raw[A[1]:]=e['between'](A,C,m/180,10800.,u,v).ravel()
        raw.tofile(N(day,'Tv3',h+m//60,m%60))
    return h,V[day,3,h],(round(float(u),1),round(float(v),1))
for c in cs:
    day=CASES[c][0]; d='c404/%s/Tv3'%day; os.makedirs(d,exist_ok=False)
    with Pool(8) as P: G=P.map(gap,[(c,h) for h in (0,3,6,9)],chunksize=1)
    [shutil.copy(N(day,'Thours',12),N(day,'Tv3',12,m)) for m in (0,5)]
    s=open('decks/inputs_tr_%s_davies_h3'%c).read(); assert s.count(day+'/Th3"')==1; open('decks/inputs_tr_%s_davies_v3'%c,'w').write(s.replace(day+'/Th3"',day+'/Tv3"'))
    r=lambda q,h,m:np.fromfile(N(day,q,h,m),'<f4'); print(c,day,len(os.listdir(d)),'files | hour 6 as Th3:',np.array_equal(r('Tv3',6,0),r('Th3',6,0)),'| between the hours differs:',not np.array_equal(r('Tv3',7,30),r('Th3',7,30)),'| gap, velocity found, used:',G,flush=True)
