"""Validate the CP-SAT decision procedure on graphs with known optimal pebbling numbers,
and cross-check it against exhaustive search on small graphs."""
import sys
import time
from itertools import combinations_with_replacement

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from popt import cpsat_decide, certify, reachable_set  # noqa: E402
from families import known_values, adj_from_edges, diamond_ring  # noqa: E402


def exact_cpsat(n, adj, hi):
    """Smallest t <= hi with a solvable distribution, by CP-SAT; also returns proof status of t-1."""
    t = 1
    while t <= hi:
        st, D, F = cpsat_decide(n, adj, t, time_limit=120)
        if st == "SOLVABLE":
            assert certify(n, adj, D, F)
            return t, D
        if st == "UNKNOWN":
            return None, None
        t += 1
    return None, None


def exact_brute(n, adj, hi):
    for t in range(1, hi + 1):
        for combo in combinations_with_replacement(range(n), t):
            D = [0] * n
            for v in combo:
                D[v] += 1
            if len(reachable_set(adj, D)[0]) == n:
                return t
    return None


ok = True
t0 = time.time()
cases = known_values() + [(f"Diamond ring r={r}", diamond_ring(r), 2 * r, "framing claim (collapse to C_3r)") for r in range(2, 6)]
for name, (n, e), val, src in cases:
    adj = adj_from_edges(n, e)
    got, D = exact_cpsat(n, adj, n)
    brute = exact_brute(n, adj, val) if n <= 10 and val <= 6 else None
    flag = "OK" if got == val and (brute is None or brute == val) else "MISMATCH"
    if flag != "OK":
        ok = False
    print(f"{name:22s} n={n:2d} known={val:2d} cpsat={got} brute={brute} {flag}  D={D}  [{src}]", flush=True)
print("ALL OK" if ok else "SOME MISMATCH", f"{time.time()-t0:.1f}s")
