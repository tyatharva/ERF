"""fileerr.py: error of the driving files alone at the hours they were not given, wind, middle, as score.py: from data every 2, 3, 6 h, moved (the files used) and blended (straight line in time).  No model."""
import sys,os,numpy as np; from multiprocessing import Pool; sys.path.insert(0,'c404'); import score as S
def one(a):
    d,n,h=a; t,z=S.frame(d,'hours',h); m=S.frame(d,'h%d'%n,h)[0]; k=h//n*n; A,B=S.frame(d,'hours',k)[0],S.frame(d,'hours',k+n)[0]; w=(h-k)/n; return d,n,h,S.err(m,t,z)[0],S.err([(1-w)*x+w*y for x,y in zip(A,B)],t,z)[0]
if __name__=='__main__':
    J=[(d,n,h) for d in 'djg' for n in (2,3,6) for h in range(1,12) if h%n]
    with Pool(8) as P: R=P.map(one,J,chunksize=1)
    print('wind error of the files, m/s, mean over the hidden hours')
    for d,nm in (('d','December'),('j','January'),('g','Gulf')): print('  %-9s'%nm,' | '.join('every %d h: moved %.2f, blended %.2f'%(n,*[np.mean([r[i] for r in R if r[0]==d and r[1]==n]) for i in (3,4)]) for n in (2,3,6)))
