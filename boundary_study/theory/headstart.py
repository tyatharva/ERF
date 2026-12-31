"""headstart.py: do WRF and HRRR beat us from the start or later?  December, 96 cells, 10+ in.  Rain water near 500 m, to the power 1.14, against radar's rain of the hour around it, at 0 1 2 3 h: WRF d02 and HRRR (its 3 h file) as well as CONUS404 and us (source.py).
Hour 3 rain by itself for all.  And what share of the box's air at rain level has come through the walls since the start."""
import os; src=open('theory/source.py').read(); exec(src.split("band=lambda a")[0].split('"""',2)[2]); import netCDF4 as nc,pyproj,pygrib,warnings; from scipy.ndimage import distance_transform_edt as edt,map_coordinates as mc; warnings.filterwarnings('ignore')
band=lambda a:gf(a,4)-gf(a,10); tr=pyproj.Transformer.from_crs('EPSG:4326',"+proj=lcc +lat_1=32.041667 +lat_2=35.208333 +lat_0=33.625 +lon_0=-119.25 +datum=WGS84 +units=m +no_defs",always_xy=True)
def grid(lat,lon,v):
    x,y=tr.transform(np.where(lon>180,lon-360,lon),lat); i,j=np.floor((x+417e3)/3e3),np.floor((y+117e3)/3e3); k=(i>=0)&(i<96)&(j>=0)&(j<96); s=np.zeros((96,96)); n=s.copy(); np.add.at(s,(i[k].astype(int),j[k].astype(int)),v[k]); np.add.at(n,(i[k].astype(int),j[k].astype(int)),1); o=s/np.maximum(n,1); h=n==0
    return o[tuple(edt(h,return_distances=False,return_indices=True))] if h.any() else o
d=nc.Dataset(os.path.expanduser('~/ERF/wrfout_d02_2020-12-28_00_00_00')); la,lo=np.asarray(d['XLAT'][0]),np.asarray(d['XLONG'][0]); I=np.s_[:]
z=(np.asarray(d['PH'][0,:12,400,20])+np.asarray(d['PHB'][0,:12,400,20]))/9.81; l=np.abs(.5*(z[1:]+z[:-1])-500).argmin(); W={h:grid(la,lo,np.asarray(d['QRAIN'][h,l])) for h in range(4)}; wr={h:grid(la,lo,np.asarray(d['RAINNC'][h])) for h in range(4)}
g=pygrib.open(os.path.expanduser('~/ERF/hrrr/hrrr.t00z.wrfprsf03.grib2')); hr={}
for m in g:
    if m.shortName=='tp': hr[m.stepRange]=m
    if m.shortName=='rwmr' and m.typeOfLevel=='isobaricInhPa' and m.level==950: q=m
a,b=q.latlons(); HQ=grid(a,b,np.asarray(q.values)); H3={k:grid(a,b,np.asarray(m.values)) for k,m in hr.items()}; print('HRRR rain sums in its 3 h file:',list(H3),'| start of that forecast',q.analDate)
pw=lambda x:np.maximum(x*1e3,0)**1.14; f=lambda x,h:'%.2f/%+.2f'%(c(x,O[h]),c(band(x),band(O[h])))
print('rain water against radar, all scales / bands of 24-60 km, at 0 1 2 3 h')
print('  CONUS404       ','  '.join(f(pw(files(h)),h) for h in range(4))); print('  WRF d02        ','  '.join(f(pw(W[h]),h) for h in range(4))); print('  HRRR at 3 h     '+' '*33+f(pw(HQ),3))
R={'Davies tuned':'run_96_davies_fl','NSCBC grav-wave':'run_96_hybrid'}
for n,r in R.items(): print('  %-15s'%n,'  '.join(f(pw(run(r,h)),h) for h in range(4)))
import sys; sys.path.insert(0,'score'); import precip as P; o3=m3-m2; M=P.inner((96,96),10); print('rain of hour 3 alone: match, bands, amount, FSS 27 km at 1 and 2.5 mm')
X={'WRF d02':wr[3]-wr[2],**{n:P.rain(r,3)-P.rain(r,2) for n,r in R.items()}}
if '2-3' in H3: X['HRRR']=H3['2-3']
for n,x in X.items(): print('  %-16s %.2f  %+.2f  %.2f  %.2f %.2f'%(n,c(x,o3),c(band(x),band(o3)),x[s].mean()/o3[s].mean(),P.fss(x,o3,1.,9,M),P.fss(x,o3,2.5,9,M)))
# air at 1.5 and 3 km followed back from hour h to the start with our own hourly wind
def wind(r,h):
    p=min(glob.glob(r+'/plt?????'),key=lambda p:abs(time(p)-3600*h)); y=yt.load(p); G=y.covering_grid(0,y.domain_left_edge,y.domain_dimensions); z=np.asarray(G[('boxlib','z_phys')])[5,5]; return [[np.asarray(G[('boxlib',v)]).astype('f8')[...,np.abs(z-k).argmin()] for v in ('x_velocity','y_velocity')] for k in (1500,3000,5000)]
Q=[wind(R['Davies tuned'],h) for h in range(4)]
for n,k in enumerate((1.5,3,5)):
    t=[]
    for h in (1,2,3):
        i,j=np.meshgrid(np.arange(96.),np.arange(96.),indexing='ij'); out=np.zeros((96,96),bool)
        for st in range(h*60,0,-1):
            w=st/60; lo_=min(int(w),2); u,v=[(1-(w-lo_))*Q[lo_][n][e]+(w-lo_)*Q[lo_+1][n][e] for e in (0,1)]; i,j=i-mc(u,[i,j],order=1,mode='nearest')*60/3e3,j-mc(v,[i,j],order=1,mode='nearest')*60/3e3; out|=(i<0)|(i>95)|(j<0)|(j>95)
        t.append(out[s].mean())
    print('air at %.1f km that came in through a wall since the start, share of the scored cells at 1 2 3 h: %s'%(k,' '.join('%.0f%%'%(100*v) for v in t)))
