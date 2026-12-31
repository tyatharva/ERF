"""scan.py day...: choosing the weak-wind case.  Gulf of Mexico box (64 x 64 columns round row 181, column 880), nights of July 2021, 00 to 12 UTC.  Steering wind: box mean of the wind at 06 UTC on three of CONUS404's levels (about 1.5, 3, 5.5 km), vector mean over them, every 4th column.
Rain: box mean of PREC_ACC_NC in the hours before 02, 05, 08, 11 UTC, every 2nd column.  RULE, set before any of it was read: of the nights whose four hours average 0.1 mm/h or more, the one with the weakest steering wind."""
import sys,os,datetime as dt,numpy as np; sys.path.insert(0,os.path.expanduser('~/ERF/Exec/CanonicalTests/ChannelIslands')); from conus404_to_bin import dods,BASE
J,I,H=181,880,32; q=lambda s:'[%d:%d:%d][%d:%d:%d]'%(J-H,s,J+H-1,I-H,s,I+H-1); L=(12,18,25)
for a in sys.argv[1:]:
    f='c404/scan/%s.npz'%a
    if os.path.exists(f): continue
    try:
        d=dt.datetime.strptime(a,'%Y-%m-%d'); st=lambda h:(d+dt.timedelta(hours=h)).strftime('%Y-%m-%d_%H:00:00').replace(':','%3A'); u='%s/wy2021/%s/'%(BASE,d.strftime('%Y%m')); n=16
        w=[[dods(u+'wrf3d_d01_%s.nc.dods?%s[0:1:0][%d:1:%d]'%(st(6),v,k,k)+q(4),(1,1,n,n)).mean() for v in 'UV'] for k in L]; r=[dods(u+'wrf2d_d01_%s.nc.dods?PREC_ACC_NC[0:1:0]'%st(h)+q(2),(1,32,32)).mean() for h in (2,5,8,11)]
        np.savez(f,w=np.array(w),r=np.array(r)); print(a,'steering %.1f m/s, levels %s, rain %s mm/h, mean %.2f'%(np.hypot(*np.mean(w,0)),' '.join('%.1f'%np.hypot(*x) for x in w),' '.join('%.2f'%x for x in r),np.mean(r)),flush=True)
    except Exception as e: print(a,'failed',str(e)[:80],flush=True)
