"""The truth's files at the hour only, blended linearly in between, as hourly driving data would be used: b3/frames_hr, still one file per 5 min so that the decks differ in
nothing else.  After 04:00 the true files (only the last 10 min of the runs, not scored)."""
import numpy as np,os,shutil
os.makedirs('b3/frames_hr',exist_ok=True); N='b3/%s/ERF_IC_2020_12_28_%02d_%02d.bin'; F={h:np.fromfile(N%('frames',h,0),'<f4') for h in range(1,5)}; e=[]
for t in range(60,291,5):
    h,m=t//60,t%60
    if h<4: q=((1-m/60)*F[h]+m/60*F[h+1]).astype('<f4') if m else F[h].copy(); q[:4]=F[h][:4]; q.tofile(N%('frames_hr',h,m)); e.append((m,np.abs(q[-1-5*128*128*98:]-np.fromfile(N%('frames',h,m),'<f4')[-1-5*128*128*98:]).max()))
    else: shutil.copy(N%('frames',h,m),N%('frames_hr',h,m))
print(len(os.listdir('b3/frames_hr')),'files; header same:',all((np.fromfile(N%('frames_hr',h,30),'<f4')[:4].view('<i4')==[128,128,98,11]).all() for h in (1,2,3)),'; difference zero on the hour:',max(v for m,v in e if m==0)==0)
