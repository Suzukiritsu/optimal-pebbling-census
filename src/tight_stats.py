"""Simple invariants of tight vs below cubic graphs (census output)."""
import sys
from itertools import combinations
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from popt import parse_g6, bfs_dist
from clawfree import is_claw_free, is_bridgeless

def girth(n, adj):
    g = 99
    for s in range(n):
        d = [-1]*n; par = [-1]*n; d[s] = 0; q = [s]
        for u in q:
            for w in adj[u]:
                if d[w] < 0: d[w] = d[u]+1; par[w] = u; q.append(w)
                elif par[u] != w: g = min(g, d[u]+d[w]+1)
    return g

def triangles(adj):
    S = [set(a) for a in adj]
    return sum(1 for v in range(len(adj)) for a, b in combinations(adj[v], 2) if b in S[a]) // 3

def bipartite(n, adj):
    c = [-1]*n; c[0] = 0; q = [0]
    for u in q:
        for w in adj[u]:
            if c[w] < 0: c[w] = 1-c[u]; q.append(w)
            elif c[w] == c[u]: return False
    return True

rows = []
for path in sys.argv[1:]:
    for line in open(path):
        f = line.rstrip('\n').split('\t'); g, verdict = f[0], f[1]
        n, adj = parse_g6(g)
        rows.append((n, verdict, girth(n, adj), triangles(adj), is_bridgeless(n, adj), bipartite(n, adj), max(max(bfs_dist(adj, s)) for s in range(n)), is_claw_free(adj)))
from collections import Counter
for key, name in [(2, 'girth'), (4, 'bridgeless'), (5, 'bipartite'), (6, 'diameter'), (7, 'clawfree')]:
    c = Counter((r[0], r[key], r[1]) for r in rows)
    ns = sorted(set(r[0] for r in rows)); vals = sorted(set(r[key] for r in rows))
    print(f'== {name}: tight/total')
    for n in ns:
        print(f'  n={n}: ' + '  '.join(f'{v}:{c[(n,v,"tight")]}/{c[(n,v,"tight")]+c[(n,v,"below")]}' for v in vals if c[(n,v,"tight")]+c[(n,v,"below")]))
