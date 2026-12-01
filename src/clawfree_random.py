"""Random large test of the claw-free construction: random 2-edge-connected cubic multigraphs H (configuration
model, no loops), random strings of 0-4 diamonds on random edges, G built as in Oum's (iii). For each vertex r we check
that r is reachable using only the pebbles within distance 3 of r (a sufficient check: extra pebbles never hurt)."""
import sys, random
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from popt import reachable_set, bfs_dist
from clawfree import construct, is_claw_free, is_bridgeless

def random_H(k, rng):
    while True:
        pts = [v for v in range(k) for _ in range(3)]
        rng.shuffle(pts)
        E = [(pts[2*i], pts[2*i+1]) for i in range(len(pts)//2)]
        if any(a == b for a, b in E):
            continue
        adj = [[] for _ in range(k)]
        for i, (a, b) in enumerate(E):
            adj[a].append((b, i)); adj[b].append((a, i))
        ok = True
        for i in range(len(E)):  # 2-edge-connected: removing edge i keeps connected
            seen = {0}; st = [0]
            while st:
                x = st.pop()
                for y, j in adj[x]:
                    if j != i and y not in seen:
                        seen.add(y); st.append(y)
            if len(seen) < k:
                ok = False; break
        if ok:
            return E

def build_G(k, E, lengths):
    # triangle vertices: (x, slot) -> id ; each H-vertex x has 3 slots, one per incident edge end
    nid = 0; edges = []; slot = {}; used = [0]*k
    tri = {}
    for x in range(k):
        tri[x] = [nid, nid+1, nid+2]; nid += 3
        edges += [(tri[x][0], tri[x][1]), (tri[x][1], tri[x][2]), (tri[x][0], tri[x][2])]
    for i, (a, b) in enumerate(E):
        va = tri[a][used[a]]; used[a] += 1
        vb = tri[b][used[b]]; used[b] += 1
        prev = va
        for _ in range(lengths[i]):
            p, m1, m2, q = nid, nid+1, nid+2, nid+3; nid += 4
            edges += [(prev, p), (p, m1), (p, m2), (m1, m2), (m1, q), (m2, q)]
            prev = q
        edges.append((prev, vb))
    n = nid
    adj = [[] for _ in range(n)]
    for a, b in edges:
        adj[a].append(b); adj[b].append(a)
    return n, adj

rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
trials = int(sys.argv[2]) if len(sys.argv) > 2 else 200
fails = 0; maxn = 0
for t in range(trials):
    k = rng.choice([2, 4, 6, 8, 10, 12])
    E = random_H(k, rng)
    lengths = [rng.choice([0, 0, 1, 2, 3, 4]) for _ in E]
    n, adj = build_G(k, E, lengths)
    assert all(len(a) == 3 for a in adj) and len(set(map(tuple, map(sorted, adj)))) > 0
    assert is_claw_free(adj)
    if n <= 60: assert is_bridgeless(n, adj)
    D, how = construct(n, adj, matching_index=rng.randrange(1000))
    if sum(D) * 2 != n:
        print('SIZE FAIL', n, sum(D)); fails += 1; continue
    for r in range(n):
        d = bfs_dist(adj, r)
        Dl = [D[v] if d[v] <= 3 else 0 for v in range(n)]
        if r not in reachable_set(adj, Dl)[0]:
            print('REACH FAIL', n, r, how); fails += 1; break
    maxn = max(maxn, n)
print(f'random trials {trials}, failures {fails}, largest n {maxn}')
