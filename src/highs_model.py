"""Same integer program as popt.build_model, solved by HiGHS (MIP)."""
import sys, time
import highspy
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from popt import parse_g6


def highs_decide(n, adj, t, time_limit=60.0, threads=1, quiet=True):
    h = highspy.Highs()
    h.setOptionValue('output_flag', not quiet)
    h.setOptionValue('time_limit', float(time_limit))
    h.setOptionValue('threads', threads)
    arcs = [(u, w) for u in range(n) for w in adj[u]]
    A = len(arcs)
    nv = n + n * A
    lb = np.zeros(nv); ub = np.full(nv, float(t)); ub[n:] = max(t - 1, 0)
    h.addVars(nv, lb, ub)
    h.changeColsIntegrality(nv, np.arange(nv, dtype=np.int32), np.full(nv, highspy.HighsVarType.kInteger))
    inf = highspy.kHighsInf
    # sum D = t
    h.addRow(t, t, n, np.arange(n, dtype=np.int32), np.ones(n))
    for r in range(n):
        base = n + r * A
        rows = {v: ([v], [1.0]) for v in range(n)}
        for k, (u, w) in enumerate(arcs):
            rows[w][0].append(base + k); rows[w][1].append(1.0)
            rows[u][0].append(base + k); rows[u][1].append(-2.0)
        for v in range(n):
            idx, val = rows[v]
            h.addRow(1.0 if v == r else 0.0, inf, len(idx), np.array(idx, dtype=np.int32), np.array(val))
        h.addRow(-inf, t - 1, A, np.arange(base, base + A, dtype=np.int32), np.ones(A))
    t0 = time.time()
    h.run()
    ms = h.getModelStatus()
    s = h.modelStatusToString(ms)
    if ms == highspy.HighsModelStatus.kInfeasible:
        return 'NONE', time.time() - t0
    if ms in (highspy.HighsModelStatus.kOptimal,):
        return 'SOLVABLE', time.time() - t0
    return 'UNKNOWN:' + s, time.time() - t0


if __name__ == '__main__':
    g, t, tl = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
    n, adj = parse_g6(g)
    print(g, t, highs_decide(n, adj, t, tl))
