"""fig.py OUT wall=10 LABEL=RUN...: CSI, ETS and FSS against radar (December, 0-3 h) as one table of shaded numbers. Labels: _ for a space. A blank run name ('--') draws a gap."""
import sys; sys.path.insert(0,'score'); src=open('score/radar.py').read().split("if __name__=='__main__':")[0]; OUT=sys.argv.pop(1); exec(src)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
if __name__=='__main__':
    with Pool(8) as P: X=[(n.replace('_',' '),x) for (n,_),x in zip(J,P.map(get,[v for _,v in J])) if x is not None]
    O=np.load(H%'mrms'); M=inner(O.shape,w); K=(3,9,15); T=THR
    G=[('CSI',[[table(x,O,t,M)['CSI'] for t in T] for _,x in X],['%g'%t for t in T],1.),('ETS',[[table(x,O,t,M)['ETS'] for t in T] for _,x in X],['%g'%t for t in T],.7)]
    G+=[('FSS, %d km squares'%(3*k),[[fss(x,O,t,k,M) for t in T] for _,x in X],['%g'%t for t in T],1.) for k in K]
    G+=[('Area ratio',[[table(x,O,t,M)['FB'] for t in T] for _,x in X],['%g'%t for t in T],None)]
    f,ax=plt.subplots(1,len(G),figsize=(17,.42*len(X)+1.7),gridspec_kw=dict(wspace=.05))
    for a,(n,v,c,top) in zip(ax,G):
        v=np.array(v); 
        if top: a.imshow(v,cmap='Blues',vmin=0,vmax=top*1.15,aspect='auto')
        else: a.imshow(np.log2(np.clip(v,1/8,8)),cmap='RdBu_r',vmin=-4,vmax=4,aspect='auto')
        for i in range(v.shape[0]):
            for j in range(v.shape[1]):
                s=v[i,j]; b=top and s==np.nanmax(v[:,j]); a.text(j,i,'%.2f'%s if s<9.95 else '%.0f'%s,ha='center',va='center',fontsize=9,color='w' if top and s>.72*top else '#222',fontweight='bold' if b else None)
        a.set_xticks(range(len(c))); a.set_xticklabels(c,fontsize=9); a.set_title(n,fontsize=12); a.set_yticks([]); a.tick_params(length=0); a.set_xlabel('rain at or above, mm',fontsize=9)
        for s in a.spines.values(): s.set_visible(False)
    ax[0].set_yticks(range(len(X))); ax[0].set_yticklabels([n for n,_ in X],fontsize=11)
    f.suptitle('3-hour rain against radar, December, %s'%('10 or more cells from the walls' if w else 'all cells'),fontsize=13,y=1.0); f.savefig(OUT,dpi=150,bbox_inches='tight'); print('wrote',OUT)
