"""refs_start.py: how the nested WRF run and HRRR were started, from their own files."""
import netCDF4 as nc,os,glob
d=nc.Dataset(os.path.expanduser('~/ERF/wrfout_d02_2020-12-28_00_00_00'))
for k in ('TITLE','SIMULATION_START_DATE','START_DATE','DX','DT','GRID_ID','PARENT_GRID_RATIO','PARENT_ID','WEST-EAST_GRID_DIMENSION','SOUTH-NORTH_GRID_DIMENSION','BOTTOM-TOP_GRID_DIMENSION','MP_PHYSICS','CU_PHYSICS','GRID_FDDA','FGDT','DAMPCOEF','DIFF_6TH_OPT','MOIST_ADV_OPT'): print(k,getattr(d,k,None))
print({k:v.shape for k,v in d.variables.items() if k in ('Times','QRAIN','RAINNC','QVAPOR','U','T','PH','REFL_10CM','XLAT')}); print(len(d.variables),'variables:',' '.join(sorted(d.variables))[:900])
