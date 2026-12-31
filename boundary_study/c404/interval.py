"""interval.py <day>: h2, h6 = driving files as build.py's h1 and h3 (moved, one velocity per gap), from every 2nd and every 6th hour only.  Same code (build.gap); surface files stay the hourly ones."""
import sys,os,shutil,numpy as np; from multiprocessing import Pool
sys.path.insert(0,'c404'); sys.argv=['x',sys.argv[1],'interval']; import build as b; N=b.N
if __name__=='__main__':
    for d in ('h2','h6'): os.makedirs(b.B+d,exist_ok=False)
    with Pool(4) as P: R=P.map(b.gap,[(0,6),(6,6)]+[(h,2) for h in range(0,12,2)],chunksize=1)
    for n in (2,6):
        [shutil.copy(N('hours',12),N('h%d'%n,12,m)) for m in (0,5)]; same=all(np.array_equal(np.fromfile(N('h%d'%n,h,0),'<f4'),np.fromfile(N('hours',h,0),'<f4')) for h in range(0,13,n)); print(b.day,'h%d'%n,len(os.listdir(b.B+'h%d'%n)),'files | known hours the same:',same,'| moves (hour, u, v, mismatch left):',[r[1:] for r in R if r[0]==n])
