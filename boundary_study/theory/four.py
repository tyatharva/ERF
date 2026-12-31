"""better_b.py with four files instead of two: hidden hour from hours -3 -1 +1 +3 (weights -1 9 9 -1 over 16; and half that curvature), still or moving with the one velocity."""
import sys; exec(open('theory/better_b.py').read().split("if __name__=='__main__':")[0].split('"""',2)[2])
def job(h):
    D={i:rd(FS[h+i])[3] for i in (-3,-1,0,1,3)}; pick=[np.abs(z-t).argmin() for t in (1000,3000,5500)]; u,v=search([D[-1][q][k] for q in FQ for k in pick],[D[1][q][k] for q in FQ for k in pick],big); o=[]
    for U,V,w in ((0,0,0),(u,v,0),(0,0,1/16),(u,v,1/32),(u,v,1/16)):
        r=[]
        for q in FQ+(9,):
            m=lambda i:np.array([sh(D[i][q,k],(-V*i*3600/c,-U*i*3600/c),order=1,mode='nearest') for k in KZ]); p=(.5+w)*(m(-1)+m(1))-(w*(m(-3)+m(3)) if w else 0)
            if q==9: p=np.maximum(p,0)
            e=p-D[0][q,KZ]; r.append([np.mean([(f**2).mean() for f in (e[:,iy][:,:,ix[0]],e[:,iy][:,:,ix[-1]],e[:,iy[0]][:,ix],e[:,iy[-1]][:,ix])]),(e[:,iy][:,:,ix]**2).mean()])
        o.append(r)
    return o
if __name__=='__main__':
    with Pool(4) as P: R=np.array(P.map(job,range(3,len(FS)-3)))
    for w,nm in ((0,'four walls'),(1,'whole area')):
        r=np.sqrt(R[...,w].mean(0)); print(nm,'rms error, %d hidden hours: u v theta qv qs'%len(R))
        for n,a in zip(('fade, 2 files (now, stock)','moving, 2 files (B)','fade, 4 files','moving, 4 files, half','moving, 4 files'),r): print('  %-27s'%n,' '.join('%6.3f (%+3.0f%%)'%(t*s,100*(t/b-1)) for t,b,s in zip(a,r[0],(1,1,1,1e3,1e3))))
