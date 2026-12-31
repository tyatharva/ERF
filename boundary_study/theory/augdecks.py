import sys,re
def rd(f):
    d={}; on=False
    for l in open(f,errors='replace'):
        if 'Inputs File Parameters' in l: on=True; continue
        if on and '=' in l and not l.startswith('==='):
            k,v=l.split('=',1); k=k.strip().lstrip('[').strip()
            if re.match(r'^[\w.]+$',k): d[k]=re.sub(r'[\s"\]]+',' ',v).strip()
    return d
H='/home/atyagi/'; M,N=rd(H+'ERF/run_M_davies/plt00000/job_info'),rd(H+'ERF/run_M_nscbc/plt00000/job_info'); P=rd(H+'ERF-port-runs/run_A6_davies_aug/plt00000/job_info')
print('AUGUST: Davies | NSCBC'); [print('  %-42s %-30s | %s'%(k,str(M.get(k))[:30],str(N.get(k))[:30])) for k in sorted(set(M)|set(N)) if M.get(k)!=N.get(k)]
def num(a,b):
    try: return abs(float(a)-float(b))<1e-5*max(1,abs(float(a)))
    except Exception: return a==b
print('DAVIES: August code | my repeat on the new code (settings August gave that differ or are gone)'); [print('  %-42s %-34s | %s'%(k,M[k][:34],str(P.get(k))[:34])) for k in sorted(M) if not num(M[k],P.get(k)) and not k.startswith(('amrex','amr.plot'))]
