"""Sierpinski graphs H_j of [BCCMW] Example 5.10 and CP-SAT runs on them."""
import sys, time
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from popt import cpsat_decide, certify, reachable_set, to_g6

def G(j):
    """Return (n, edge set, corners (x, y, z)) for G_j."""
    if j == 1:
        return 3, {(0, 1), (0, 2), (1, 2)}, (0, 1, 2)
    n0, E0, (x, y, z) = G(j - 1)
    # three copies; then collapse z1~x2, y2~z3, x3~y1
    parent = {}
    def lab(c, v): return c * n0 + v
    def find(a):
        while parent.get(a, a) != a: a = parent[a]
        return a
    for a, b in [(lab(0, z), lab(1, x)), (lab(1, y), lab(2, z)), (lab(2, x), lab(0, y))]:
        parent[find(b)] = find(a)
    reps = sorted({find(lab(c, v)) for c in range(3) for v in range(n0)})
    idx = {r: i for i, r in enumerate(reps)}
    E = set()
    for c in range(3):
        for a, b in E0:
            u, w = idx[find(lab(c, a))], idx[find(lab(c, b))]
            E.add((min(u, w), max(u, w)))
    corners = (idx[find(lab(0, x))], idx[find(lab(2, y))], idx[find(lab(1, z))])
    return len(reps), E, corners

def H(j):
    n, E, (x, y, z) = G(j)
    E = set(E) | {(min(a, b), max(a, b)) for a, b in [(x, y), (y, z), (x, z)]}
    adj = [[] for _ in range(n)]
    for a, b in E: adj[a].append(b); adj[b].append(a)
    return n, adj, sorted(E)

if __name__ == '__main__':
    j, t, tl, w = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    n, adj, E = H(j)
    print('H_%d: n=%d, degrees=%s, g6=%s' % (j, n, sorted(set(len(a) for a in adj)), to_g6(n, E)), flush=True)
    t0 = time.time()
    st, D, F = cpsat_decide(n, adj, t, time_limit=tl, workers=w)
    if st == 'SOLVABLE':
        assert certify(n, adj, D, F)
    print(f't={t}: {st} in {time.time()-t0:.1f}s', 'D=' + ','.join(f'{v}:{c}' for v, c in enumerate(D) if c) if D else '', flush=True)
