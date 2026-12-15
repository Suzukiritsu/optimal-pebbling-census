"""Time CP-SAT on a random sample: try ceil(n/2)-1 pebbles for each graph, then ceil(n/2) if that fails.
Usage: measure.py FILE.g6 SAMPLE TIMELIMIT"""
import sys, time, random
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from popt import parse_g6, cpsat_decide, certify

path, k, tl = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
lines = open(path).read().split()
random.seed(20261130)
sample = random.sample(lines, min(k, len(lines)))
stats = {}
tt = []
for g in sample:
    n, adj = parse_g6(g)
    h = -(-n // 2)
    t0 = time.time()
    st, D, F = cpsat_decide(n, adj, h - 1, time_limit=tl)
    if st == 'SOLVABLE':
        assert certify(n, adj, D, F); res = 'below'
    else:
        st2, D2, F2 = cpsat_decide(n, adj, h, time_limit=tl)
        res = ('tight' if st == 'NONE' else 'cand') + ('/ub' if st2 == 'SOLVABLE' else '/NO-UB:' + st2)
    dt = time.time() - t0; tt.append(dt)
    stats[res] = stats.get(res, 0) + 1
    if res != 'below': print(g, res, f'{dt:.2f}s', flush=True)
tt.sort()
print(stats, f'mean {sum(tt)/len(tt):.3f}s median {tt[len(tt)//2]:.3f}s max {tt[-1]:.2f}s')
