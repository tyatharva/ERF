import numpy as np,glob
for a,b,d in (('frames_b3','frames_b3f','2020_12_28'),('storm2/moved','storm2/faded','2021_01_28')):
    A,B=[len(glob.glob(x+'/3d/*.bin')) for x in (a,b)]; f=lambda x,h,m:np.fromfile('%s/3d/ERF_IC_%s_%02d_%02d.bin'%(x,d,h,m),'<f4'); on=[np.array_equal(f(a,h,0),f(b,h,0)) for h in (0,2,4)]; p,q,r,s=f(b,2,0),f(b,3,0),f(b,2,30),f(a,2,30); n=4+2*238*142+238+142+46
    print(b,'files',A,B,'| on the hour the same:',on,'| half past = mean of the hours: max off %.2g'%np.abs(r[n:]-.5*(p[n:]+q[n:])).max(),'| differs from moved: rms u %.2f m/s'%np.sqrt(((r-s)[n+238*142*46:n+2*238*142*46]**2).mean()),'| header',r[:4].view('<i4'))
