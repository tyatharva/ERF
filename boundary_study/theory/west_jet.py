"""Carolina summer, characteristic scheme, the repeat with output every 10 min: wind through the western boundary near the ground, by row, against the driving data.  Is the fatal growth rough from cell to cell or a smooth jet?"""
import sys,glob,numpy as np,yt; yt.set_log_level(50); sys.path[:0]=['c404','score']; import score as S
P=sorted(glob.glob('run_dg_e6_wind_A/plt?????'),key=S.time); sys.argv=sys.argv[:1]
T0=S.frame('e6','hours',2)[0][0]; T1=S.frame('e6','hours',3)[0][0]
print('time h | outermost column, lowest level, m/s inward: largest and its row; rows above half of it | rms difference between neighbours / rms of the departure | mean of the driving wind there | mean over the whole boundary')
for p in P:
    t=S.time(p)/3600
    if t<.6: continue
    d=yt.load(p); g=d.covering_grid(0,d.domain_left_edge,d.domain_dimensions); u=np.asarray(g[('boxlib','x_velocity')])[0,:,:].astype('f8'); w=min(max(t-2,0),1); D=((1-w)*T0+w*T1)[0,:,:]; q=u[:,0]-D[:,0]; j=int(np.abs(q).argmax()); near=[k for k in range(64) if abs(q[k])>abs(q[j])/2 and np.sign(q[k])==np.sign(q[j])]
    r=np.sqrt((np.diff(q)**2).mean())/np.sqrt((q**2).mean()); z=S.frame('e6','hours',2)[1]; k=int((np.abs(u[j]-D[j])>abs(q[j])/2).sum()); print('%.2f | %6.1f at row %2d; %d rows (%d to %d), %d levels | %.2f | %.2f | %.2f'%(t,u[j,0],j,len(near),min(near),max(near),k,r,D[near,0].mean(),D[:,0].mean()))
