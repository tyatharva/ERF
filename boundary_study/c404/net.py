"""net.py: conus404_to_bin's reader behind a gate.  NCAR's server allows two connections at a time ("max connections reached: 2", 2026-12-30): two lock files in t/ shared by every process here, and patient retries."""
import sys,os,time,fcntl; sys.path.insert(0,os.path.expanduser('~/ERF/Exec/CanonicalTests/ChannelIslands')); from conus404_to_bin import dods as _d,BASE
G=[os.path.expanduser('~/ERF-port-runs/t/conn%d.lock'%k) for k in (1,2)]
def dods(u,shape):
    for k in range(8):
        f=None
        while f is None:
            for p in G:
                h=open(p,'w')
                try: fcntl.flock(h,fcntl.LOCK_EX|fcntl.LOCK_NB); f=h; break
                except OSError: h.close()
            else: time.sleep(.2)
        try: return _d(u,shape,retries=1)
        except Exception as e: err=e
        finally: fcntl.flock(f,fcntl.LOCK_UN); f.close()
        time.sleep(min(60,3*2**k))
    raise err
