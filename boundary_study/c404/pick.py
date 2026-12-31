"""pick.py: applies the rule of scan.py and writes c404/gulf_day.txt."""
import glob,os,numpy as np
T=[]
for f in sorted(glob.glob('c404/scan/*.npz')): d=np.load(f); T.append((os.path.basename(f)[:-4],np.hypot(*d['w'].mean(0)),d['r'].mean()))
print('%d nights read; %d with 0.1 mm/h or more'%(len(T),sum(t[2]>=.1 for t in T))); C=sorted([t for t in T if t[2]>=.1],key=lambda t:t[1]); [print('  %s steering %.1f m/s, rain %.2f mm/h'%t) for t in C[:6]]; assert len(T)>=28,'too few nights read'
print('all nights: steering %.1f to %.1f, median %.1f m/s'%(min(t[1] for t in T),max(t[1] for t in T),np.median([t[1] for t in T]))); open('c404/gulf_day.txt','w').write(C[0][0].replace('-','_')); print('picked',C[0][0])
