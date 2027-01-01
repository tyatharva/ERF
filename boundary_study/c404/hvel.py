"""hvel.py <case>...: v3 = the files of build.py's h3 (hours 0 3 6 9 12 of CONUS404), but moved with the mean of the three hourly velocities of each gap (from the logs of build.py) in place of the one found from the two states; and the deck of the gentle zone that reads them."""
import sys,os,re,glob,shutil,numpy as np; from multiprocessing import Pool; cs=sys.argv[1:]; sys.path[:0]=['c404']; from cases import CASES
N=lambda day,d,h,m=0:'c404/%s/%s/ERF_IC_%s_%02d_%02d.bin'%(day,d,day,h,m); V={}
for f in glob.glob('c404/build_*.out')+glob.glob('c404/prep_*.out')+['gulf_prep.out']:
    t=open(f,errors='replace').read(); d=(re.findall(r'(20\d\d_\d\d_\d\d)',f+' '+t) or ['2021_07_01'])[0]
    for n,L in re.findall(r'every (\d+) h, moves at[^\[]*\[(.*)\]',t):
        for h,u,v in re.findall(r'\((\d+), (-?\d+), (-?\d+),',L): V.setdefault((d,int(n),int(h)),(int(u),int(v)))
def gap(a):
    c,h=a; day,_,_,D,_=CASES[c]; sys.argv=['x','x','x','x','1','0','5']; e={}; exec(open('tools/move_frames.py').read().split("if __name__=='__main__':")[0],e); e['X']=e['Y']=(-32*D,32*D)
    A,C=e['frame'](N(day,'hours',h)),e['frame'](N(day,'hours',h+3)); u,v=np.mean([V[day,1,h+k] for k in range(3)],0)
    for m in range(0,180,5):
        raw=A[0].copy()
        if m: raw[A[1]:]=e['between'](A,C,m/180,10800.,u,v).ravel()
        raw.tofile(N(day,'v3',h+m//60,m%60))
    return h,V[day,3,h],(round(float(u),1),round(float(v),1))
for c in cs:
    day=CASES[c][0]; d='c404/%s/v3'%day; os.makedirs(d,exist_ok=False)
    with Pool(8) as P: G=P.map(gap,[(c,h) for h in (0,3,6,9)],chunksize=1)
    [shutil.copy(N(day,'hours',12),N(day,'v3',12,m)) for m in (0,5)]
    s=open('decks/inputs_c4_%s_davies_h3'%c).read(); assert s.count(day+'/h3"')==1; open('decks/inputs_c4_%s_davies_v3'%c,'w').write(s.replace(day+'/h3"',day+'/v3"'))
    r=lambda q,h,m:np.fromfile(N(day,q,h,m),'<f4'); print(c,day,len(os.listdir(d)),'files | hour 6 as h3:',np.array_equal(r('v3',6,0),r('h3',6,0)),'| between the hours differs:',not np.array_equal(r('v3',7,30),r('h3',7,30)),'| gap, velocity found, used:',G,flush=True)
