"""cases.py: the boxes of the CONUS404 test: letter -> day, centre row and column of CONUS404, true cell size (4 km over the map factor there), case of the terrain file.  Gulf day: chosen by c404/scan.py's rule."""
import os
CASES={'d':('2020_12_28',438,118,4037.,''),'j':('2021_01_28',438,118,4037.,'')}
if os.path.exists('c404/gulf_day.txt'): CASES['g']=(open('c404/gulf_day.txt').read().strip(),181,880,3960.,'_g')
for n in range(1,8):                                            # evaluation cases, c404/pick7.py: day, row, column, cell
    if os.path.exists('c404/e%d.txt'%n): v=open('c404/e%d.txt'%n).read().split(); CASES['e%d'%n]=(v[0],int(v[1]),int(v[2]),float(v[3]),'_e%d'%n)
BYDAY={v[0]:v for v in CASES.values()}
