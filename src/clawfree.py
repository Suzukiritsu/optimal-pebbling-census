"""Test the claw-free construction (proofs/clawfree.md) on every 2-edge-connected claw-free cubic graph in the
census files: decompose G as in Oum's Proposition 1, take a perfect matching of H, build the distribution of
size n/2 described in the proof, and check by exhaustive search that it is solvable.

Usage: clawfree.py FILE.g6 [FILE.g6 ...] [--matchings K]   (tries up to K perfect matchings of H per graph)
"""
import sys
import random
from itertools import combinations

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from popt import parse_g6, reachable_set  # noqa: E402


def is_claw_free(adj):
    S = [set(a) for a in adj]
    for v in range(len(adj)):
        if not any(b in S[a] for a, b in combinations(adj[v], 2)):
            return False
    return True


def is_bridgeless(n, adj):
    for u in range(n):
        for w in adj[u]:
            if u < w:
                seen = {u}
                stack = [u]
                while stack:
                    x = stack.pop()
                    for y in adj[x]:
                        if (x, y) in ((u, w), (w, u)) or y in seen:
                            continue
                        seen.add(y)
                        stack.append(y)
                if w not in seen:
                    return False
    return True


def find_diamonds(n, adj):
    """Diamonds = induced K4 - e: adjacent middles m1, m2 with exactly two common neighbours p, q, p !~ q."""
    S = [set(a) for a in adj]
    ds = []
    used = set()
    for m1 in range(n):
        for m2 in adj[m1]:
            if m1 < m2:
                common = S[m1] & S[m2]
                if len(common) == 2:
                    p, q = sorted(common)
                    if q not in S[p] and not ({m1, m2, p, q} & used):
                        ds.append((p, m1, m2, q))
                        used |= {m1, m2, p, q}
    return ds


def construct(n, adj, rng=None, matching_index=0):
    S = [set(a) for a in adj]
    if n == 4:
        D = [0] * n
        D[0] = 2
        return D, "K4"
    ds = find_diamonds(n, adj)
    in_d = {}
    for i, (p, m1, m2, q) in enumerate(ds):
        for v in (p, m1, m2, q):
            in_d[v] = i
    D = [0] * n
    if len(in_d) == n:  # ring of diamonds
        for (p, m1, m2, q) in ds:
            D[m1] += 2
        return D, "ring"
    # triangles of non-diamond vertices
    tri_of = {}
    tris = []
    for v in range(n):
        if v in in_d or v in tri_of:
            continue
        T = None
        for a, b in combinations(adj[v], 2):
            if b in S[a]:
                T = (v, a, b)
                break
        assert T is not None and not (set(T) & set(in_d)), "not of Oum type (iii)"
        for x in T:
            assert x not in tri_of
            tri_of[x] = len(tris)
        tris.append(T)
    # edges of H: from each triangle vertex, its outside neighbour; follow strings of diamonds
    Hedges = []  # (tx, ty, a_x, a_y, string as list of diamonds oriented from a_x: (p, m1, m2, q))
    seen_ends = set()
    for a in range(n):
        if a not in tri_of or a in seen_ends:
            continue
        T = tris[tri_of[a]]
        (w,) = [x for x in adj[a] if x not in T]
        string = []
        prev = a
        while w in in_d:
            p, m1, m2, q = ds[in_d[w]]
            if w == q:
                p, q = q, p
            assert prev in S[p]
            string.append((p, m1, m2, q))
            (nxt,) = [x for x in adj[q] if x not in (m1, m2)]
            prev, w = q, nxt
        b = w
        assert b in tri_of
        seen_ends |= {a, b}
        Hedges.append((tri_of[a], tri_of[b], a, b, string))
    k = len(tris)
    # perfect matchings of H by backtracking (H small); pick one
    mats = []

    def bt(covered, chosen):
        if len(mats) > 50:
            return
        free = [x for x in range(k) if x not in covered]
        if not free:
            mats.append(list(chosen))
            return
        x = free[0]
        for i, (tx, ty, a_, b_, s_) in enumerate(Hedges):
            if (tx == x and ty not in covered and ty != x) or (ty == x and tx not in covered and tx != x):
                bt(covered | {tx, ty}, chosen + [i])

    bt(frozenset(), [])
    assert mats, "H has no perfect matching?"
    M = set(mats[matching_index % len(mats)] if rng is None else rng.choice(mats))
    for i, (tx, ty, a_x, a_y, string) in enumerate(Hedges):
        if i in M:
            if not string:
                D[a_x] += 2
                D[a_y] += 1
            else:
                D[a_x] += 2
                D[string[0][0]] += 1
                for (p, m1, m2, q) in string[1:]:
                    D[p] += 2
                D[a_y] += 2
        else:
            for (p, m1, m2, q) in string:
                D[m1] += 2
    return D, f"type iii: |V(H)|={k}, diamonds={len(ds)}, matchings tried from {len(mats)}"


if __name__ == "__main__":
    K = 3
    argv = sys.argv[1:]
    if "--matchings" in argv:
        i = argv.index("--matchings")
        K = int(argv[i + 1])
        del argv[i:i + 2]
    args = argv
    rng = random.Random(1)
    total = bad = 0
    for path in args:
        cnt = 0
        for line in open(path):
            g = line.strip()
            if not g:
                continue
            n, adj = parse_g6(g)
            if not (is_claw_free(adj) and is_bridgeless(n, adj)):
                continue
            cnt += 1
            for j in range(K):
                D, how = construct(n, adj, matching_index=j)
                ok = sum(D) * 2 == n and len(reachable_set(adj, D)[0]) == n
                total += 1
                if not ok:
                    bad += 1
                    print("FAIL", g, D, how, flush=True)
        print(f"{path}: {cnt} claw-free 2-edge-connected cubic graphs", flush=True)
    print(f"constructions checked: {total}, failures: {bad}")
