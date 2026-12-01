"""Named graph families with known optimal pebbling numbers (for validating the solver)."""


def adj_from_edges(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in edges:
        if b not in adj[a]:
            adj[a].append(b)
            adj[b].append(a)
    return adj


def path(n):
    return n, [(i, i + 1) for i in range(n - 1)]


def cycle(n):
    return n, [(i, (i + 1) % n) for i in range(n)]


def complete(n):
    return n, [(i, j) for i in range(n) for j in range(i + 1, n)]


def kmn(m, k):
    return m + k, [(i, m + j) for i in range(m) for j in range(k)]


def prism(m):
    """C_m x K_2: vertices i (outer) and m+i (inner)."""
    e = [(i, (i + 1) % m) for i in range(m)] + [(m + i, m + (i + 1) % m) for i in range(m)] + [(i, m + i) for i in range(m)]
    return 2 * m, e


def ladder(m):
    """P_m x K_2."""
    e = [(i, i + 1) for i in range(m - 1)] + [(m + i, m + i + 1) for i in range(m - 1)] + [(i, m + i) for i in range(m)]
    return 2 * m, e


def mobius(m):
    """M_m: 2m-cycle plus chords joining opposite vertices."""
    n = 2 * m
    return n, [(i, (i + 1) % n) for i in range(n)] + [(i, i + m) for i in range(m)]


def petersen():
    e = [(i, (i + 1) % 5) for i in range(5)] + [(5 + i, 5 + (i + 2) % 5) for i in range(5)] + [(i, 5 + i) for i in range(5)]
    return 10, e


def diamond_ring(r):
    """r diamonds (K4 minus an edge) in a ring: diamond i has ends a_i=4i, b_i=4i+3 (the degree-2
    vertices of K4-e) and middles 4i+1, 4i+2; b_i is joined to a_{i+1}. Cubic, n = 4r."""
    e = []
    for i in range(r):
        a, m1, m2, b = 4 * i, 4 * i + 1, 4 * i + 2, 4 * i + 3
        e += [(a, m1), (a, m2), (m1, m2), (m1, b), (m2, b)]
        e.append((b, (4 * (i + 1)) % (4 * r)))
    return 4 * r, e


def known_values():
    """(name, (n, edges), pi_opt, source)."""
    out = []
    for n in range(2, 13):
        out.append((f"P{n}", path(n), -(-2 * n // 3), "BCCMW Thm 4.5"))
    for n in range(3, 13):
        out.append((f"C{n}", cycle(n), -(-2 * n // 3), "BCCMW Thm 4.5"))
    for n in range(1, 8):
        out.append((f"K{n}", complete(n), 1 if n == 1 else 2, "trivial"))
    for m in range(2, 9):
        v = 3 if m == 2 else (6 if m == 5 else m)
        out.append((f"Ladder P{m}xK2", ladder(m), v, "BCCMW Thm 6.6"))
    for m in range(3, 10):
        out.append((f"Prism C{m}xK2", prism(m), m, "BCCMW Thm 6.6"))
        out.append((f"Mobius M{m}", mobius(m), m, "BCCMW Thm 6.6"))
    out.append(("Petersen", petersen(), 4, "diameter 2, no dominating edge (Muntz et al., via CHKP 2018 Sec. 2)"))
    out.append(("K3,3", kmn(3, 3), 3, "hand: no dominating vertex; dominating edge"))
    return out
