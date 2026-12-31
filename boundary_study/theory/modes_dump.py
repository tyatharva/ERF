"""modes_dump.py out.bin ref.npy: the column of slice.py for the stand-alone test of outgoing_matrix (ERF_ModalNSCBC.cpp): writes n, p, theta, alpha, U and the projector P of slice_shear.py."""
import sys; o,r=sys.argv[1:3]; sys.argv=['x','48','3']; import numpy as np
s=open('theory/slice_shear.py').read(); exec(s.split("body=src[")[0].split('"""',2)[2])
with open(o,'wb') as f:
    np.int32(n).tofile(f); [np.asarray(v,'f8').tofile(f) for v in (p,th,al,U)]
np.savez(r,P=PR['proj_shear'][0],Pw=projectors(-U)[0],n=n,p=p,th=th,al=al,U=U,dph=dph,W=W)
