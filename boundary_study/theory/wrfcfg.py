import sys
try: import netCDF4 as nc
except ImportError: import h5netcdf.legacyapi as nc
f=nc.Dataset(sys.argv[1]); g=lambda k:getattr(f,k,None)
for ks in (('TITLE','START_DATE','SIMULATION_START_DATE','GRID_ID','PARENT_ID','DX','DY','DT','PARENT_GRID_RATIO','I_PARENT_START','J_PARENT_START'),('WEST-EAST_GRID_DIMENSION','SOUTH-NORTH_GRID_DIMENSION','BOTTOM-TOP_GRID_DIMENSION','HYBRID_OPT','ETAC'),
 ('MP_PHYSICS','CU_PHYSICS','SHCU_PHYSICS','BL_PBL_PHYSICS','SF_SFCLAY_PHYSICS','SF_SURFACE_PHYSICS','RA_LW_PHYSICS','RA_SW_PHYSICS','SF_URBAN_PHYSICS','SF_OCEAN_PHYSICS'),('DIFF_OPT','KM_OPT','DAMP_OPT','DAMPCOEF','ZDAMP','KHDIF','KVDIF','DIFF_6TH_OPT','DIFF_6TH_FACTOR','W_DAMPING','MOIST_ADV_OPT','SCALAR_ADV_OPT','USE_THETA_M'),
 ('GRID_FDDA','OBS_NUDGE_OPT','FEEDBACK','SMOOTH_OPTION','AERCU_OPT','PREC_ACC_DT','MMINLU','NUM_LAND_CAT','CEN_LAT','CEN_LON','MAP_PROJ')): print(' | '.join('%s=%s'%(k,g(k)) for k in ks if g(k) is not None))
print('times',len(f.dimensions['Time']),b''.join(f['Times'][0]).decode(),b''.join(f['Times'][-1]).decode()); print('fields:',' '.join(sorted(k for k in f.variables if k[0] in 'QRSGHP' or 'PREC' in k or 'NC' in k)))
