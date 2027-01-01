"""same.py <run a> <run b> <hour>...: largest and rms difference of the fields of two runs at the given hours: is one program's forecast the other's?"""
import sys,glob,numpy as np; sys.path[:0]=['c404','score']; A,B,*H=sys.argv[1:]; sys.argv=sys.argv[:1]; import score as S
for h in map(float,H):
    a,b=S.run((A,h)),S.run((B,h)); print('hour %g:'%h,', '.join('%s largest %.2e rms %.2e'%(n,np.abs(x-y).max(),np.sqrt(((x-y)**2).mean())) for n,x,y in zip(('u','v','theta','qv'),a[0],b[0])),'| rain %.2e'%np.abs(a[1]-b[1]).max())
