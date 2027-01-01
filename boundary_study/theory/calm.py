"""calm.py: the same-model test with blended 3-hourly fields in the three calm cases (EXPERIMENTS.md, expectations Y1, Y2): wind error of the gentle zone with hourly moved, 3-hourly moved and 3-hourly blended fields, and the range of the four schemes."""
import sys,numpy as np; from multiprocessing import Pool; sys.path[:0]=['c404','score']; from truth import err
q=np.load('c404/truth.npz'); W={k:v[:,0].mean() for k,v in zip(q['keys'],q['byhour'])}; NM=dict(np.load('c404/final.npz')['names'])
if __name__=='__main__':
    C=('g','e4','e6')
    with Pool(6) as P: X=dict(P.map(err,[(c,'davies_f3',h) for c in C for h in range(1,13)]))
    for c in C:
        if any(X[c,'davies_f3',h] is None for h in range(1,13)): print(NM[c],'not complete'); continue
        f=np.mean([X[c,'davies_f3',h][0] for h in range(1,13)]); e=[W['%s %s_h1'%(c,s)] for s in ('davies','strong','wall','slow')]; sq=lambda a,b:np.sign(a-b)*np.sqrt(abs(a*a-b*b))
        print('%-16s hourly %.3f, 3-hourly moved %.3f, blended %.3f | interval moved %.3f, blended %.3f, range %.3f | in squares %.2f %.2f %.2f'%(NM[c],e[0],W[c+' davies_h3'],f,W[c+' davies_h3']-e[0],f-e[0],max(e)-min(e),sq(W[c+' davies_h3'],e[0]),sq(f,e[0]),sq(max(e),min(e))))
