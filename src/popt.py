"""Optimal pebbling: exact decision of pi_opt(G) <= t with CP-SAT, plus small helpers.

Model (exact, see PROBLEM.md section 2): integer pebbles D(v) >= 0 with sum t, and for every target r
integer move counts f_r(u->v) >= 0 on the arcs of G such that every vertex has nonnegative balance
D(v) + in_r(v) - 2 out_r(v) and r has balance >= 1. By the No-Cycle Lemma of Bunde et al. plus
topological ordering, such f_r exists iff r is reachable from D.
"""
from __future__ import annotations

import time
from itertools import combinations

from ortools.sat.python import cp_model


# ---------------------------------------------------------------- graph6
def parse_g6(s: str):
    s = s.strip()
    if s.startswith(">>graph6<<"):
        s = s[10:]
    data = [ord(c) - 63 for c in s]
    if data[0] < 63:
        n = data[0]
        p = 1
    else:  # n >= 63 (not used here)
        n = (data[1] << 12) | (data[2] << 6) | data[3]
        p = 4
    bits = []
    for x in data[p:]:
        for k in range(5, -1, -1):
            bits.append((x >> k) & 1)
    adj = [[] for _ in range(n)]
    idx = 0
    for j in range(1, n):
        for i in range(j):
            if bits[idx]:
                adj[i].append(j)
                adj[j].append(i)
            idx += 1
    return n, adj


def to_g6(n, edges):
    bits = []
    es = set((min(a, b), max(a, b)) for a, b in edges)
    for j in range(1, n):
        for i in range(j):
            bits.append(1 if (i, j) in es else 0)
    while len(bits) % 6:
        bits.append(0)
    out = [chr(n + 63)]
    for k in range(0, len(bits), 6):
        x = 0
        for b in bits[k:k + 6]:
            x = (x << 1) | b
        out.append(chr(x + 63))
    return "".join(out)


def bfs_dist(adj, s):
    n = len(adj)
    d = [-1] * n
    d[s] = 0
    q = [s]
    for u in q:
        for w in adj[u]:
            if d[w] < 0:
                d[w] = d[u] + 1
                q.append(w)
    return d


def eccentricities(adj):
    return [max(bfs_dist(adj, s)) for s in range(len(adj))]


# ---------------------------------------------------------------- exact reachability by search
def reachable_set(adj, D):
    """Set of vertices that can receive a pebble from distribution D (exhaustive search over
    configurations; fine for the small totals used here). Returns (set, parent map)."""
    start = tuple(D)
    seen = {start: None}
    stack = [start]
    reach = set(v for v, c in enumerate(start) if c > 0)
    while stack:
        cfg = stack.pop()
        for u, c in enumerate(cfg):
            if c >= 2:
                for w in adj[u]:
                    nc = list(cfg)
                    nc[u] -= 2
                    nc[w] += 1
                    nc = tuple(nc)
                    if nc not in seen:
                        seen[nc] = (cfg, u, w)
                        reach.add(w)
                        stack.append(nc)
    return reach, seen


# ---------------------------------------------------------------- CP-SAT model
def build_model(n, adj, t, fix=None):
    m = cp_model.CpModel()
    D = [m.NewIntVar(0, t, f"D{v}") for v in range(n)]
    m.Add(sum(D) == t)
    arcs = [(u, w) for u in range(n) for w in adj[u]]
    F = {}
    for r in range(n):
        f = {a: m.NewIntVar(0, max(t - 1, 0), f"f{r}_{a[0]}_{a[1]}") for a in arcs}
        F[r] = f
        inn = [[] for _ in range(n)]
        out = [[] for _ in range(n)]
        for (u, w), x in f.items():
            out[u].append(x)
            inn[w].append(x)
        for v in range(n):
            m.Add(D[v] + sum(inn[v]) - 2 * sum(out[v]) >= (1 if v == r else 0))
        m.Add(sum(f.values()) <= t - 1)
    if fix:
        for v, c in fix.items():
            m.Add(D[v] == c)
    return m, D, F


def cpsat_decide(n, adj, t, time_limit=60.0, workers=1, seed=0):
    """Return (status, D, F) where status in {'SOLVABLE','NONE','UNKNOWN'};
    'NONE' means CP-SAT proved no solvable distribution of size t exists."""
    if t <= 0:
        return ("NONE" if n > 0 else "SOLVABLE"), None, None
    m, Dv, F = build_model(n, adj, t)
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = time_limit
    s.parameters.num_workers = workers
    s.parameters.random_seed = seed
    st = s.Solve(m)
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        D = [s.Value(x) for x in Dv]
        Fv = {r: {a: s.Value(x) for a, x in f.items() if s.Value(x)} for r, f in F.items()}
        return "SOLVABLE", D, Fv
    if st == cp_model.INFEASIBLE:
        return "NONE", None, None
    return "UNKNOWN", None, None


def moves_from_flow(n, D, f, r):
    """Turn move counts f (dict arc->count) for target r into an ordered legal move list:
    cancel cycles, then topological order. Returns list of (u, w) moves."""
    f = {a: c for a, c in f.items() if c > 0}
    # cancel directed cycles (keeps balances valid)
    while True:
        out = {}
        for (u, w) in f:
            out.setdefault(u, []).append(w)
        color = {}
        cyc = None

        def dfs(u, path):
            nonlocal cyc
            color[u] = 1
            path.append(u)
            for w in out.get(u, []):
                if cyc:
                    return
                if color.get(w) == 1:
                    cyc = path[path.index(w):] + [w]
                    return
                if not color.get(w):
                    dfs(w, path)
            path.pop()
            color[u] = 2

        for u in list(out):
            if not color.get(u) and not cyc:
                dfs(u, [])
        if not cyc:
            break
        for a, b in zip(cyc, cyc[1:]):
            f[(a, b)] -= 1
            if f[(a, b)] == 0:
                del f[(a, b)]
    # topological order (Kahn)
    indeg = [0] * n
    for (u, w) in f:
        indeg[w] += 1
    order = [v for v in range(n) if indeg[v] == 0]
    for u in order:
        for (a, b) in list(f):
            if a == u:
                indeg[b] -= 1
                if indeg[b] == 0:
                    order.append(b)
    moves = []
    for u in order:
        for (a, b), c in sorted(f.items()):
            if a == u:
                moves += [(a, b)] * c
    return moves


def replay(adj, D, moves, r):
    cfg = list(D)
    for u, w in moves:
        assert w in adj[u], (u, w)
        assert cfg[u] >= 2, ("illegal move", u, w, cfg)
        cfg[u] -= 2
        cfg[w] += 1
    return cfg[r] >= 1


def certify(n, adj, D, F):
    """Self-check a CP-SAT answer by replaying explicit move sequences."""
    for r in range(n):
        mv = moves_from_flow(n, D, F[r], r)
        if not replay(adj, D, mv, r):
            return False
    return True


# ---------------------------------------------------------------- lazy-target CP-SAT (CEGAR)
def flows_for(n, adj, D, targets, time_limit=10.0):
    """Given a fixed D, find move counts for each target (small CP-SAT per target)."""
    t = sum(D)
    F = {}
    arcs = [(u, w) for u in range(n) for w in adj[u]]
    for r in targets:
        m = cp_model.CpModel()
        f = {a: m.NewIntVar(0, max(t - 1, 0), "") for a in arcs}
        inn = [[] for _ in range(n)]
        out = [[] for _ in range(n)]
        for (u, w), x in f.items():
            out[u].append(x)
            inn[w].append(x)
        for v in range(n):
            m.Add(D[v] + sum(inn[v]) - 2 * sum(out[v]) >= (1 if v == r else 0))
        m.Minimize(sum(f.values()))
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = time_limit
        s.parameters.num_workers = 1
        st = s.Solve(m)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return None
        F[r] = {a: s.Value(x) for a, x in f.items() if s.Value(x)}
    return F


def lazy_decide(n, adj, t, time_limit=60.0, workers=1, seed=0, init_targets=None, hint=None):
    """Exact decision of 'exists solvable D with |D| = t' by lazy target generation.
    Returns (status, D, F, ntargets)."""
    import time as _t
    t_end = _t.time() + time_limit
    m = cp_model.CpModel()
    Dv = [m.NewIntVar(0, t, f"D{v}") for v in range(n)]
    m.Add(sum(Dv) == t)
    arcs = [(u, w) for u in range(n) for w in adj[u]]
    T = []

    def add_target(r):
        f = {a: m.NewIntVar(0, max(t - 1, 0), "") for a in arcs}
        inn = [[] for _ in range(n)]
        out = [[] for _ in range(n)]
        for (u, w), x in f.items():
            out[u].append(x)
            inn[w].append(x)
        for v in range(n):
            m.Add(Dv[v] + sum(inn[v]) - 2 * sum(out[v]) >= (1 if v == r else 0))
        m.Add(sum(f.values()) <= t - 1)
        T.append(r)

    for r in (init_targets or [0]):
        add_target(r)
    if hint:
        for v, x in enumerate(Dv):
            m.AddHint(x, hint[v])
    while True:
        left = t_end - _t.time()
        if left <= 0:
            return "UNKNOWN", None, None, len(T)
        s = cp_model.CpSolver()
        s.parameters.max_time_in_seconds = left
        s.parameters.num_workers = workers
        s.parameters.random_seed = seed
        st = s.Solve(m)
        if st == cp_model.INFEASIBLE:
            return "NONE", None, None, len(T)
        if st not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            return "UNKNOWN", None, None, len(T)
        D = [s.Value(x) for x in Dv]
        reach, _ = reachable_set(adj, D)
        miss = [v for v in range(n) if v not in reach]
        if not miss:
            return "SOLVABLE", D, None, len(T)
        # add the missed target farthest from the pebbles first, plus a couple more
        for r in miss[:3]:
            add_target(r)
