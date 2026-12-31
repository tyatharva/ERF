"""swing.py: characteristic wall: how many of the 128 waves leave through each wall, every 10 min (from run.log), and how much the number jumps from one renewal to the next.
Usage: tools/py.sh theory/swing.py run_a ...   Per wall: smallest-largest number leaving, mean |jump|, largest norm."""
import sys,re,numpy as np
print('%-24s'%'run'+''.join('%-26s'%w for w in ('west','east','south','north'))+'(least-most leaving, mean jump, largest norm)')
for r in sys.argv[1:]:
    W=[[] for _ in range(4)]
    for l in open(r+'/run.log',errors='replace'):
        m=re.search(r'modal_wind: wall (\d), outward wind (\S+) to (\S+) m/s: ([\d.]+) of \d+ waves leave, norm (\S+)',l)
        if m: W[int(m[1])].append((float(m[4]),float(m[5])))
    print('%-24s'%r.replace('run_c4_','')+''.join('%-26s'%('%3.0f-%3.0f  %5.1f  %6.2f'%(lambda a:(a[:,0].min(),a[:,0].max(),np.abs(np.diff(a[:,0])).mean(),a[:,1].max()))(np.array(w))) for w in W))
