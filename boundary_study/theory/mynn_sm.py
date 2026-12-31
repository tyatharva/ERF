"""mynn_sm.py: can MYNN 2.5's momentum stability function SM (capped at 1e18 = not at all) become huge?  The code of ERF_ComputeDiffusivityMYNN25.cpp and ERF_MYNNStruct.H, in single (f4) and double (f8) precision,
on 2e7 random unstable states: L 1-200 m, q 0.02-2 m/s, N2 = -buoyancy gradient 1e-7 to 1e-3, shear 1e-8 to 1e-1 1/s.  Reported by GM = (L S / q)^2 against the floor eps that calc_Rf puts under it."""
import numpy as np
def fun(T,S2,B,L,q,fix=False):
    f=T; A1,A2,B1,B2,C1,C2,C3,C5=map(f,(1.18,.665,24,15,.137,.75,.352,.2)); eps=np.finfo(T).eps; g1=f(.235); one=f(1)
    g2=(2*A1*(3-2*C2)+B2*(one-C3))/B1; F1=B1*(g1-C1)+2*A1*(3-2*C2)+3*A2*(one-C2)*(one-C5); F2=B1*(g1+g2)-3*A1*(one-C2); Rf1=B1*(g1-C1)/F1; Rf2=B1*g1/F2; Rfc=g1/(g1+g2); Ri1=f(.5)*A2*F2/(A1*F1); Ri2=f(.5)*Rf1/Ri1; Ri3=(2*Rf2-Rf1)/Ri1
    r=L*L/(q*q); GM=r*S2; GH=r*B; Ri=-GH/np.maximum(np.abs(GM),eps); Rf=Ri1*(Ri+Ri2-np.sqrt(Ri*Ri-Ri3*Ri+Ri2*Ri2)); SH2=3*A2*(g1+g2)*(Rfc-Rf)/(one-Rf); SM2=A1*F1/(A2*F2)*(Rf1-Rf)/(Rf2-Rf)*SH2
    qe2=B1*L*L*SM2*(one-Rf)*(np.maximum(S2,eps/r) if fix else S2); qe=np.where(qe2<0,f(0),np.maximum(np.sqrt(np.maximum(qe2,0)),eps)); a=np.where(q>=qe,one,q/np.where(qe>0,qe,one)); a2=a*a
    P1=one-3*a2*A2*B2*(one-C3)*GH; P2=one-9*a2*A1*A2*(one-C2)*GH; P3=P1+9*a2*A2*A2*(one-C2)*(one-C5)*GH; P4=P1-12*a2*A1*A2*(one-C2)*GH; P5=6*a2*A1*A1*GM; D=P2*P4+P5*P3
    return GM,GH*a2,a*A1*(P3-3*C1*P4)/D,a*A2*(P2+3*C1*P5)/D
if __name__=='__main__':
    R=np.random.default_rng(1); eps=np.finfo('f4').eps; print('eps in single precision %.2e'%eps)
    for T,fix in ((np.float32,False),(np.float64,False),(np.float32,True)):
        n=0; W={}
        for _ in range(10):
            m=2000000; u=lambda a,b:np.exp(R.uniform(np.log(a),np.log(b),m)).astype(T); S=u(1e-8,1e-1)
            with np.errstate(all='ignore'): GM,x,SM,SH=fun(T,S*S,u(1e-7,1e-3),u(1,200),u(.02,2),fix)
            for nm,k in (('GM < eps',GM<eps),('eps < GM < 1e-5',(GM>=eps)&(GM<1e-5)),('GM > 1e-5',GM>=1e-5)):
                v=W.setdefault(nm,[0,0.,0,0,0,0.]); s=np.maximum(SM[k],0); v[0]+=k.sum(); v[1]=max(v[1],np.nanmax(s)); v[2]+=(s>10).sum(); v[3]+=(s>1000).sum(); v[4]+=(~np.isfinite(SM[k])).sum(); v[5]=max(v[5],np.nanmax(x[k]))
        print(T.__name__,'with the same floor in both lines' if fix else 'as it was'); [print('  %-16s %9d states | largest SM %.3g | SM > 10: %d, > 1000: %d, not finite: %d | largest limited GH %.3g (poles at 0.046, 0.566)'%(k,*v)) for k,v in W.items()]
