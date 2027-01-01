"""Scores of the rebuilt program's run beside those of the scored one (rebuild_check.sh)."""
import sys,numpy as np; sys.path[:0]=['c404','score']; sys.argv=sys.argv[:1]; import score as S
for R in ('run_rb_d_davies_h1','run_m_d_davies_h1','run_m_d_davies_h1_s1'): E=np.array([S.err(S.run((R,h))[0],*S.frame('d','hours',h)) for h in range(1,13)]).mean(0); x=S.run((R,12))[1][S.mid].mean(); print('%-22s'%R,'wind %.4f theta %.4f qv %.4f | outer %.4f %.4f %.4f'%tuple(E),'| rain %.3f mm'%x)
