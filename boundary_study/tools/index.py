"""index.py: writes RUNS.md (every run: program, source version, scheme, data, end time) and SCRIPTS.md (first line of every script) for this folder.  python3 tools/index.py"""
import glob,os,re,datetime
def deck(p):
    d={}
    for l in open(p,errors='replace'):
        l=l.split('#')[0]
        if '=' in l: k,v=l.split('=',1); d[k.strip()]=v.strip().strip('"')
    return d
def scheme(d):
    g=lambda k,x='':d.get('erf.'+k,x); on=lambda k:g(k)=='true'; w=int(g('real_width','0') or 0); dt=float(g('fixed_dt','0') or 0); f=float(g('bdy_nudge_factor','0') or 0)
    if on('nscbc_modal_wind'): s='NSCBC wind-aware'+(', limit %g m/s'%float(g('nscbc_modal_wind_slow')) if g('nscbc_modal_wind_slow') else '')
    elif on('nscbc_modal'): s='NSCBC gravity-wave (cut %g)'%float(g('nscbc_modal_cut','20'))
    elif on('nscbc_ghost_cell'): s='NSCBC ghost cells'
    elif on('nscbc_characteristic_outflow'): s='NSCBC sound-wave'
    elif on('nscbc'): s='NSCBC August form' if g('nscbc_inflow_density','true')=='true' else 'NSCBC August form, density of the first cell at inflow (open_outflow)'
    else: s='Davies' if w else 'plain wall'
    if w: s+=', zone %d cells'%w+(' %g s'%(f*dt) if f and dt else '')
    if g('real_bdy_wall_flux_tau').replace('.','',1).isdigit() and 0<float(g('real_bdy_wall_flux_tau'))<100: s+=', %g s outlet'%float(g('real_bdy_wall_flux_tau'))
    return s if on('use_real_bcs') or 'erf.use_real_bcs' not in d and not d.get('erf.hindcast_lateral_forcing') else s
def end(r):
    P=sorted(glob.glob(r+'/plt?????'))
    if not P: return '-'
    try: h=open(P[-1]+'/Header').read().split('\n'); return '%.2f h'%(float(h[2+int(h[1])+1])/3600)
    except Exception: return '?'
def src(r):
    try: return re.search(r'ERF\s+git hash:\s*(\S+)',open(sorted(glob.glob(r+'/plt?????/job_info'))[0],errors='replace').read()).group(1).split('-g')[-1]
    except Exception: return '-'
o=['# Runs','','Made by `tools/index.py` on %s. "dirty" = built before the commit was made; the program is in `bin/`. Runs of August\'s own code are in `aug/` and use its own option names.'%datetime.datetime.now().strftime('%Y-%m-%d %H:%M'),'','| Run | Made | Program | Source | Cells, step | Scheme | Driving data | Start file | Reached |','|---|---|---|---|---|---|---|---|---|']
for r in sorted(glob.glob('run_*')):
    p=r+'/inputs'
    if not os.path.exists(p): o.append('| %s | | | | | no inputs file | | | |'%r); continue
    d=deck(p); b=open(r+'/binary').read().split()[0] if os.path.exists(r+'/binary') else '-'; base=lambda k:'/'.join(d.get('erf.custom_binary.'+k,'-').split('/')[-2:])
    o.append('| %s | %s | %s | %s | %s, %s s | %s | %s | %s | %s |'%(r[4:],datetime.datetime.fromtimestamp(os.path.getmtime(p)).strftime('%m-%d %H:%M'),b,src(r),'x'.join(d.get('amr.n_cell','-').split()[:2]),d.get('erf.fixed_dt','-'),scheme(d),base('boundary_data_dir'),base('init_file'),end(r)))
open('RUNS.md','w').write('\n'.join(o)+'\n')
o=['# Scripts','','Made by `tools/index.py`. The first line of each script, shortened.','']
for D in ('c404','tools','b3','storm2','score','figs','checks','theory','paper'):
    o+=['## %s/'%D,'']
    for p in sorted(glob.glob(D+'/*.py')+glob.glob(D+'/*.sh')):
        t=open(p,errors='replace').read(); m=re.search(r'"""(.*?)(?:"""|\n\n)',t,re.S) if p.endswith('.py') else None
        c=m.group(1) if m else next((l.lstrip('# ') for l in t.split('\n')[1:4] if l.startswith('#')),'one-off check, no description')
        c=re.sub(r'\s+',' ',c).strip(); c=re.sub(r'^%s\S*:?\s*'%re.escape(os.path.basename(p).split('.')[0]),'',c); o.append('- `%s`: %s'%(os.path.basename(p),c[:220]))
    o.append('')
open('SCRIPTS.md','w').write('\n'.join(o))
