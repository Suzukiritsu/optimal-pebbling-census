"""Is pi_opt = n/2 for every 2-edge-connected claw-free cubic graph? CP-SAT (approved method) on each such graph:
refute n/2 - 1 pebbles. Usage: clawfree_tight.py TIMELIMIT FILE..."""
import sys, time
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from popt import parse_g6, cpsat_decide
from clawfree import is_claw_free, is_bridgeless
tl = float(sys.argv[1])
for path in sys.argv[2:]:
    for g in open(path):
        g = g.strip(); n, adj = parse_g6(g)
        if not (is_claw_free(adj) and is_bridgeless(n, adj)): continue
        t0 = time.time(); st, D, F = cpsat_decide(n, adj, n // 2 - 1, time_limit=tl)
        print(g, n, 'n/2-1 =', n // 2 - 1, st, f'{time.time()-t0:.1f}s', flush=True)
