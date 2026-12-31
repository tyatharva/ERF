"""Water carried through the four walls of the small domain by the driving data (hours 0-3), as mm over the domain,
and how far inland falling water drifts before it lands. Every boundary scheme sets the condensed part to zero at inflow."""
import numpy as np
F='frames11/3d/ERF_IC_2020_12_28_0%d_00.bin'; X=(-417e3,-129e3); Y=(-117e3,171e3); A=(X[1]-X[0])*(Y[1]-Y[0])
def frame(p):
    h=np.fromfile(p,'<i4',4); a=np.fromfile(p,'<f4',offset=16).astype('f8'); nx,ny,nz,nd=map(int,h); n=nx*ny
    x,y,z=np.split(a[2*n:2*n+nx+ny+nz],[nx,nx+ny]); return x,y,z,a[2*n+nx+ny+nz:].reshape(nd,nz,ny,nx)
S=['qv','qc','qr','qi','qs','qg']; VT={'qr':5.,'qs':1.,'qg':2.5}; tot={}; dr={k:[0,0] for k in VT}
for h in range(4):
    x,y,z,d=frame(F%h); w=(.5 if h in (0,3) else 1)*3600; dz=np.gradient(z)*(z<=19000)
    ix=(x>=X[0])&(x<=X[1]); iy=(y>=Y[0])&(y<=Y[1]); dxs=np.gradient(x)[ix]; dys=np.gradient(y)[iy]
    for wall,sl,c,sg,ds in (('W',np.s_[:,iy,np.abs(x-X[0]).argmin()],1,1,dys),('E',np.s_[:,iy,np.abs(x-X[1]).argmin()],1,-1,dys),
                            ('S',(slice(None),np.abs(y-Y[0]).argmin(),ix),2,1,dxs),('N',(slice(None),np.abs(y-Y[1]).argmin(),ix),2,-1,dxs)):
        r=d[0][sl]; un=sg*d[c][sl]; m=r*un*dz[:,None]*ds[None]*w/A
        for i,s in enumerate(S):
            f=m*d[5+i][sl]; k=(wall,s); t=tot.setdefault(k,[0,0]); t[0]+=f[f>0].sum(); t[1]+=f[f<0].sum()
            if s in VT: p=f>0; dr[s][0]+=(f*np.maximum(un,0)*z[:,None]/VT[s])[p].sum(); dr[s][1]+=f[p].sum()
print('mm over the domain in 3 h, in through each wall (out in brackets)'); print('%-5s'%''+''.join('%17s'%s for s in S))
for wl in 'WESN': print('%-5s'%wl+''.join('%9.2f (%5.1f)'%tuple(tot[(wl,s)]) for s in S))
I=lambda s:sum(tot[(k,s)][0] for k in 'WESN'); O=lambda s:sum(tot[(k,s)][1] for k in 'WESN')
print('%-5s'%'all'+''.join('%9.2f (%5.1f)'%(I(s),O(s)) for s in S)); print('condensed water in: %.2f mm; net vapour: %.2f mm'%(sum(I(s) for s in S[1:]),I('qv')+O('qv')))
print('flux-weighted drift before landing, km (assumed fall speeds, m/s):',{k:(VT[k],round(a/b/1e3)) for k,(a,b) in dr.items()})
m=np.load('/home/atyagi/ERF/refs/ocean_mrms_h0_h3.npy'); print('observed rain, whole domain: %.2f mm'%np.nanmean(m))
