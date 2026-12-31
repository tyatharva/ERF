import numpy as np,pyproj,sys; I=sys.argv[1]; la,lo=np.load(I+'/XLAT.npy'),np.load(I+'/XLONG.npy'); print('domain A box',np.load(I+'/bbox_domA.npy'))
x,y=pyproj.Transformer.from_crs(4326,"+proj=lcc +lat_1=32.041667 +lat_2=35.208333 +lat_0=33.625 +lon_0=-119.25 +datum=WGS84 +units=m +no_defs",always_xy=True).transform(lo,la)
k=np.argwhere((x>-435e3)&(x<-111e3)&(y>-135e3)&(y<189e3)); b=np.r_[k.min(0),k.max(0)]; b=np.array([b[0],b[2],b[1],b[3]]); np.save('c404rain/bbox.npy',b); print('ocean box',b,'cells',(b[1]-b[0]+1)*(b[3]-b[2]+1))
