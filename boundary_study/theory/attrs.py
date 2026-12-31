import netCDF4 as nc,sys
f=nc.Dataset(sys.argv[1]); print({k:getattr(f,k) for k in f.ncattrs() if any(s in k.upper() for s in ('TITLE','HIST','INST','SOURCE','AUTHOR','USER','CONTACT','COMMENT','CONVEN','SIMULATION','GRIDTYPE'))}); print('odd vars:',[k for k in f.variables if k in ('SST_INPUT','FNDSOILW','QKE')])
