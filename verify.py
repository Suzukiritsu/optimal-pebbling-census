#!/usr/bin/env python3
"""
verify.py -- independent checker for the optimal-pebbling result files of this repository.

Written from PROBLEM.md (sections 1, 3, 4 and 5) alone; it does not import or read the search code in src/.
Python 3 standard library only.  nauty's `labelg`, if found, is called as an external program for the
isomorphism check.  Every mathematical decision is made in exact integer arithmetic (floating point appears only
in timing and the optional per-graph time limit).

Definitions (PROBLEM.md section 1).  A distribution D gives each vertex a nonnegative number of pebbles.  A
pebbling move v -> u (u a neighbour of v) needs at least 2 pebbles on v, removes 2 from v and adds 1 to u.
r is reachable under D if some (possibly empty) sequence of moves leaves a pebble on r; D is solvable if every
vertex is reachable.

For each result file the checker verifies (PROBLEM.md section 4):
  1. every line parses; the graph6 string is valid and canonical (padding bits zero), so the graph is simple;
     the graph has the stated n, is connected, and has minimum degree >= 3 (class d3), is 3-regular (cubic),
     is 3-regular with girth >= 5, i.e. no triangle and no 4-cycle (cubicg5), or is 4-regular (quartic);
  2. the graph6 strings are pairwise distinct and, when labelg is available, so are their canonical forms
     (the graphs are pairwise non-isomorphic); their number equals the OEIS count, so the file is the class;
  3. D is a distribution (vertices in range, each listed vertex once with a count >= 1) of the stated size s,
     s <= ceil(n/2), 'below' lines have s <= ceil(n/2) - 1 and 'tight' lines have s = ceil(n/2);
  4. D is solvable: for every vertex r the checker finds an explicit pebbling sequence putting a pebble on r and
     replays it move by move from D (each move along an edge, from a vertex holding >= 2 pebbles);
  5. --lower: for tight lines, an exhaustive search shows that no distribution of ceil(n/2) - 1 pebbles is
     solvable (all tight lines, or --max-lower N of them; the output says how many).

Usage:
  python3 verify.py FILE [FILE ...] [--class d3|cubic|cubicg5|quartic] [--n N] [--jobs J] [--lower] [--max-lower N]
                    [--lower-random] [--seed S] [--lower-timeout SEC] [--no-symmetry] [--fail-fast]
                    [--no-labelg] [--quiet]
  python3 verify.py --selftest

  --jobs defaults to the number of CPUs.  --lower checks every tight line unless --max-lower N is given (the first
  N tight lines, or a random sample with --lower-random --seed S); the output says how many were checked.

File names must contain the class and n, e.g. d3_n10.tsv.gz, cubic_n18.tsv or quartic_n14.tsv.gz (or give --class
and --n).
Exit code 0 only if every file (and the self-test, if run) passes.
"""

import argparse
import array
import gzip
import itertools
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zlib

# --------------------------------------------------------------------------------------------------------------
# Class counts (PROBLEM.md section 3; OEIS).  d3 = connected graphs with minimum degree >= 3 (A007111 minus the
# disconnected ones, as listed in PROBLEM.md); cubic = connected 3-regular graphs (A002851); cubicg5 = connected
# 3-regular graphs of girth >= 5 (A014372); quartic = connected 4-regular graphs (A006820).
# --------------------------------------------------------------------------------------------------------------
OEIS = {
    'd3': {4: 1, 5: 3, 6: 19, 7: 150, 8: 2589, 9: 84242, 10: 5203110},
    'cubic': {4: 1, 6: 2, 8: 5, 10: 19, 12: 85, 14: 509, 16: 4060, 18: 41301, 20: 510489},
    'cubicg5': {10: 1, 12: 2, 14: 9, 16: 49, 18: 455, 20: 5783, 22: 90938},
    'quartic': {5: 1, 6: 1, 7: 2, 8: 6, 9: 16, 10: 59, 11: 265, 12: 1544, 13: 10778, 14: 88168},
}
CLASS_DESC = {'d3': 'connected, minimum degree >= 3', 'cubic': 'connected, 3-regular',
              'cubicg5': 'connected, 3-regular, girth >= 5', 'quartic': 'connected, 4-regular'}


def half_up(n):
    """ceil(n/2) for a nonnegative integer n."""
    return (n + 1) // 2


# --------------------------------------------------------------------------------------------------------------
# graph6 (B. McKay, formats.txt, nauty 2.9.3), restricted to 0 <= n <= 62 (one-byte N(n)).
# --------------------------------------------------------------------------------------------------------------
_BIN6 = [format(v, '06b') for v in range(64)]
_PAIRS = {}


def pairs_upper(n):
    """The pairs (i, j), i < j, in graph6 order (0,1),(0,2),(1,2),(0,3),(1,3),(2,3),..."""
    p = _PAIRS.get(n)
    if p is None:
        p = [(i, j) for j in range(1, n) for i in range(j)]
        _PAIRS[n] = p
    return p


def decode_graph6(s):
    """Decode a graph6 string.  Returns (n, adj), adj[v] = list of neighbours of v.

    Raises ValueError unless s is exactly N(n) R(x) with every byte in 63..126, the right length for n and zero
    padding bits.  (Requiring zero padding makes the encoding of a labelled graph unique, so distinct strings
    mean distinct labelled graphs.)  A graph6 string encodes the upper triangle of an adjacency matrix, so the
    decoded graph is simple: no loops, no multiple edges."""
    if not s:
        raise ValueError('empty graph6 string')
    b = s.encode('latin-1')
    if min(b) < 63 or max(b) > 126:
        raise ValueError('graph6 string %r has a byte outside 63..126' % s)
    if b[0] == 126:
        raise ValueError('graph6 string %r has n >= 63 (not supported here)' % s)
    n = b[0] - 63
    nbits = n * (n - 1) // 2
    nbytes = (nbits + 5) // 6
    if len(b) != 1 + nbytes:
        raise ValueError('graph6 string %r has length %d; n = %d needs %d' % (s, len(b), n, 1 + nbytes))
    bits = ''.join([_BIN6[c - 63] for c in b[1:]])
    if '1' in bits[nbits:]:
        raise ValueError('graph6 string %r has nonzero padding bits' % s)
    pairs = pairs_upper(n)
    adj = [[] for _ in range(n)]
    k = bits.find('1')
    while k >= 0:
        i, j = pairs[k]
        adj[i].append(j)
        adj[j].append(i)
        k = bits.find('1', k + 1)
    return n, adj


def encode_graph6(n, edges):
    """Encode a simple graph on 0..n-1 (n <= 62) as graph6."""
    if not 0 <= n <= 62:
        raise ValueError('n out of range')
    es = set()
    for a, b in edges:
        if a == b or not (0 <= a < n and 0 <= b < n):
            raise ValueError('bad edge %r' % ((a, b),))
        es.add((min(a, b), max(a, b)))
    bits = ''.join('1' if p in es else '0' for p in pairs_upper(n))
    bits += '0' * (-len(bits) % 6)
    return chr(n + 63) + ''.join(chr(int(bits[t:t + 6], 2) + 63) for t in range(0, len(bits), 6))


# --------------------------------------------------------------------------------------------------------------
# Basic graph routines.
# --------------------------------------------------------------------------------------------------------------
def bfs(adj, s):
    """Distances (-1 if unreachable), BFS parents and the BFS visiting order from s."""
    n = len(adj)
    dist = [-1] * n
    par = [-1] * n
    dist[s] = 0
    order = [s]
    for v in order:  # the list grows while it is read: a FIFO queue
        dv = dist[v] + 1
        for u in adj[v]:
            if dist[u] < 0:
                dist[u] = dv
                par[u] = v
                order.append(u)
    return dist, par, order


def is_connected(adj):
    return len(adj) == 0 or len(bfs(adj, 0)[2]) == len(adj)


def adj_masks(adj):
    """Adjacency as bitmasks: bit u of masks[v] is 1 iff uv is an edge."""
    masks = []
    for nb in adj:
        m = 0
        for u in nb:
            m |= 1 << u
        masks.append(m)
    return masks


# --------------------------------------------------------------------------------------------------------------
# Replay: the certificate check.  It uses only the decoded graph (as bitmasks) and the parsed D; it does not
# trust anything computed by the search.
# --------------------------------------------------------------------------------------------------------------
def replay(masks, D, moves, r):
    """Apply the moves one by one from D.  Returns None if every move goes along an edge from a vertex with at
    least 2 pebbles and r holds at least 1 pebble at the end; otherwise a description of the first problem."""
    n = len(D)
    c = list(D)
    for idx, (v, u) in enumerate(moves):
        if not (0 <= v < n and 0 <= u < n):
            return 'move %d (%r -> %r): vertex out of range' % (idx + 1, v, u)
        if not (masks[v] >> u) & 1:
            return 'move %d (%d -> %d) is not along an edge' % (idx + 1, v, u)
        if c[v] < 2:
            return 'move %d (%d -> %d): vertex %d holds %d < 2 pebbles' % (idx + 1, v, u, v, c[v])
        c[v] -= 2
        c[u] += 1
    if c[r] < 1:
        return 'after the %d moves vertex %d holds no pebble' % (len(moves), r)
    return None


# --------------------------------------------------------------------------------------------------------------
# Exact search for a pebbling sequence that puts a pebble on r.
#
# Configurations are the pebble counts on all vertices.  The search is a depth-first search over all
# configurations reachable from D by pebbling moves, with a visited set and one pruning rule; it is exhaustive,
# so if it finds nothing, r is unreachable from D.
#
#  * Termination / visited set.  Every move lowers the total number of pebbles by 1, so the configuration
#    graph is acyclic and every sequence has at most |D| - 1 moves.  Whether r is reachable from a configuration
#    depends only on that configuration, so a configuration already explored without success is skipped.
#
#  * Weight pruning.  Let E = max_v d(v, r) and w(v) = 2^(E - d(v, r)) (positive integers), and
#    W(C) = sum_v C(v) w(v).  Proof that the rule is valid, in one line: a move v -> u changes W by
#    w(u) - 2 w(v) <= 0 because d(u, r) >= d(v, r) - 1, and a configuration with a pebble on r has
#    W >= w(r) = 2^E; so a configuration with W < 2^E can never lead to a pebble on r and is not expanded.
#
# Move ordering (a heuristic only; it affects speed, not the answer): sources closest to r first, and for each
# source its neighbours closest to r first.  Because neighbours are tried in order of decreasing w(u), once a
# move falls below the weight threshold all later neighbours of the same source do too.
# --------------------------------------------------------------------------------------------------------------
def target_data(adj, r):
    """Per-target tables for search(): (E, w, neighbours sorted by distance to r, vertices sorted likewise).
    The graph must be connected."""
    dist = bfs(adj, r)[0]
    E = max(dist)
    w = [1 << (E - d) for d in dist]
    nb = [sorted(a, key=dist.__getitem__) for a in adj]
    order = sorted(range(len(adj)), key=dist.__getitem__)
    return E, w, nb, order


def search(D, r, tdata, stats=None):
    """Return a list of moves (v, u) that puts a pebble on r starting from D, or None if there is none."""
    if D[r] >= 1:
        return []
    E, w, nb, order = tdata
    T = 1 << E
    W0 = 0
    for c, x in zip(D, w):
        W0 += c * x
    if W0 < T:
        return None
    n = len(D)
    total = sum(D)
    B = total.bit_length()                      # every count stays <= total < 2^B: the code is injective
    unit = [1 << (B * v) for v in range(n)]
    C = list(D)
    code0 = 0
    for c, x in zip(C, unit):
        code0 += c * x
    seen = set()
    moves = []

    def dfs(W, code):
        for v in order:
            if C[v] < 2:
                continue
            base = W - 2 * w[v]
            out = code - 2 * unit[v]
            for u in nb[v]:
                W2 = base + w[u]
                if W2 < T:
                    break                       # weight pruning (see above); later u are no better
                code2 = out + unit[u]
                if code2 in seen:
                    continue
                seen.add(code2)
                moves.append((v, u))
                if u == r:
                    return True
                C[v] -= 2
                C[u] += 1
                ok = dfs(W2, code2)
                C[v] += 2
                C[u] -= 1
                if ok:
                    return True
                moves.pop()
        return False

    found = dfs(W0, code0)
    if stats is not None:
        stats['searches'] = stats.get('searches', 0) + 1
        stats['states'] = stats.get('states', 0) + len(seen)
    return moves if found else None


def find_sequences(adj, D, stats=None):
    """For every vertex r find a move list putting a pebble on r.  Returns (seqs, None) if all are found, or
    (seqs, r) where r is a vertex proven unreachable by the exhaustive search.  The graph must be connected."""
    n = len(adj)
    seq = [None] * n
    left = n
    for r in range(n):
        if D[r] >= 1:
            seq[r] = []
            left -= 1
    # Shortest-path sequences from one vertex: with D(v) >= 2^d and a path v = p0, ..., pd = r, move 2^(d-1)
    # pebbles p0 -> p1, then 2^(d-2) pebbles p1 -> p2, ..., then 1 pebble p(d-1) -> r.  (Replay checks it.)
    if left:
        for v in sorted((v for v in range(n) if D[v] >= 2), key=lambda v: -D[v]):
            reach = D[v].bit_length() - 1        # largest d with 2^d <= D(v)
            dist, par, _ = bfs(adj, v)
            for r in range(n):
                d = dist[r]
                if seq[r] is None and 0 < d <= reach:
                    path = [r]
                    while path[-1] != v:
                        path.append(par[path[-1]])
                    path.reverse()
                    mv = []
                    for i in range(d):
                        mv.extend([(path[i], path[i + 1])] * (1 << (d - 1 - i)))
                    seq[r] = mv
                    left -= 1
            if not left:
                break
    if stats is not None:
        stats['direct'] = stats.get('direct', 0) + (n - left)
    # Exhaustive search for the remaining targets.  A sequence found for r also puts a pebble on every vertex u
    # that receives one along the way (its prefix up to that move); those prefixes are replayed separately.
    for r in range(n):
        if seq[r] is not None:
            continue
        mv = search(D, r, target_data(adj, r), stats)
        if mv is None:
            return seq, r
        seq[r] = mv
        for j, (_, u) in enumerate(mv):
            if seq[u] is None:
                seq[u] = mv[:j + 1]
    return seq, None


def certify_solvable(adj, masks, D, stats=None):
    """Item 4.  None if D is solvable (every sequence found and replayed), else an error message."""
    seqs, bad = find_sequences(adj, D, stats)
    if bad is not None:
        return 'D is not solvable: vertex %d is unreachable (exhaustive search)' % bad
    nmoves = 0
    for r, mv in enumerate(seqs):
        err = replay(masks, D, mv, r)
        if err is not None:
            return 'replay of the sequence for vertex %d failed: %s' % (r, err)
        nmoves += len(mv)
    if stats is not None:
        stats['replayed'] = stats.get('replayed', 0) + len(seqs)
        stats['moves'] = stats.get('moves', 0) + nmoves
    return None


# --------------------------------------------------------------------------------------------------------------
# Item 5: exhaustive search for a solvable distribution of exactly k pebbles.
#
# Why exactly k suffices: if a distribution of fewer than k pebbles were solvable, adding pebbles anywhere keeps
# every pebbling sequence valid, so a solvable distribution of exactly k pebbles would exist.
#
# Enumeration: the counts D(order[0]), D(order[1]), ... are chosen in turn (order = BFS order from vertex 0),
# so every distribution of k pebbles is a leaf of the enumeration tree.  Pruning, with its one-line proof:
#   For every target r, with w_r(v) = 2^(Dm - d(v, r)) (Dm = diameter), a solvable D has
#   W_r(D) = sum_v D(v) w_r(v) >= 2^Dm, because moves never increase W_r (a move v -> u changes it by
#   w_r(u) - 2 w_r(v) <= 0 as d(u, r) >= d(v, r) - 1) and a configuration with a pebble on r has W_r >= 2^Dm.
#   At a node with b pebbles still to place on the unassigned vertices U, every completion has
#   W_r <= W_r(assigned part) + b * max_{v in U} w_r(v); if this bound is < 2^Dm for some r, no leaf below the
#   node is solvable, and the node is cut.
# The bounds for all r are kept in one integer, one lane of L bits per vertex r ("SIMD within a register"): a
# lane holds W_r + b * max_U w_r <= 2k * 2^Dm < 2^(L-1), so lanes never carry into each other, and adding
# 2^(L-1) - 2^Dm to each lane sets the lane's top bit exactly when the lane is >= 2^Dm.
# A second necessary condition, the last-move rule, is stated and proved in find_solvable_distribution: if
# D(r) = 0, some neighbour u of r must be able to collect 2 pebbles in G - r (a weight bound in G - r); it is
# applied at every node to the vertices already given 0 pebbles, with the same kind of upper bound.
# Every leaf that survives is tested exactly: targets in increasing order of W_r, each with the exhaustive
# search() above, until one is unreachable.  A leaf with every vertex reachable is a solvable distribution.
#
# Symmetry (optional, on by default; --no-symmetry turns it off).  Write x_i = order[i].  For an automorphism s
# let (D o s)(v) = D(s(v)).  If D is solvable, so is D o s (the move v -> u from D o s is the move s(v) -> s(u)
# from D, and the target r of D o s is the target s(r) of D), and W_r(D o s) = W_{s(r)}(D), so the orbit of a
# solvable D contains a solvable, weight-feasible D* that is lexicographically largest in the order
# (D(x_0), D(x_1), ...).  One-line proof of the pruning: for every automorphism s fixing x_0, ..., x_{i-1},
# D* o s <=lex D* agrees with D* at x_0..x_{i-1}, so D*(s(x_i)) <= D*(x_i).  So the enumeration may require
# D(y) <= D(x_i) for every y in the orbit O_i of x_i under the pointwise stabiliser of x_0, ..., x_{i-1} (every
# such y comes after x_i in the order), and still reaches D*.  The orbits O_i are found by an exact backtracking
# search for distance-preserving bijections (= automorphisms of a connected graph).
# --------------------------------------------------------------------------------------------------------------
class Timeout(Exception):
    pass



def stabilizer_orbits(dist, order):
    """orbits[i] = the orbit of order[i] under the automorphisms fixing order[0..i-1] pointwise.

    A bijection s of the vertices is an automorphism of a connected graph iff d(s(v), s(w)) = d(v, w) for all
    v, w (automorphisms preserve distances; preserving distance 1 both ways is preserving adjacency).  For each
    level i and each candidate y, an exact backtracking search looks for such a bijection that fixes
    order[0..i-1] and maps order[i] to y."""
    n = len(order)
    prof = [tuple(sorted(row)) for row in dist]     # distance profile: an invariant under automorphisms

    def extends(img, used, j):
        if j == n:
            return True
        v = order[j]
        dv = dist[v]
        for y in range(n):
            if used[y] or prof[y] != prof[v]:
                continue
            dy = dist[y]
            ok = True
            for t in range(j):
                w = order[t]
                if dv[w] != dy[img[w]]:
                    ok = False
                    break
            if ok:
                img[v] = y
                used[y] = True
                if extends(img, used, j + 1):
                    return True
                used[y] = False
                img[v] = -1
        return False

    orbits = []
    for i in range(n):
        v = order[i]
        orb = [v]
        prefix = order[:i]
        for y in range(n):
            if y == v or y in prefix or prof[y] != prof[v]:
                continue
            img = [-1] * n
            used = [False] * n
            for w in prefix:
                img[w] = w
                used[w] = True
            if any(dist[v][w] != dist[y][w] for w in prefix):
                continue
            img[v] = y
            used[y] = True
            if extends(img, used, i + 1):
                orb.append(y)
        orbits.append(orb)
    return orbits


def find_solvable_distribution(adj, k, stats=None, deadline=None, root=0, symmetry=True, last_move=True):
    """Return a solvable distribution of exactly k pebbles (a list), or None if none exists.  Exhaustive.
    The graph must be connected.  symmetry / last_move switch the two optional prunings (for cross-checks)."""
    n = len(adj)
    if stats is None:
        stats = {}
    stats.setdefault('nodes', 0)
    stats.setdefault('leaves', 0)
    if n == 0:
        return []
    dist = [bfs(adj, r)[0] for r in range(n)]
    Dm = max(max(row) for row in dist)
    T = 1 << Dm
    L = Dm + 2 + (2 * k + 1).bit_length()
    lane_mask = (1 << L) - 1
    PW = []                                     # PW[v]: lanes w_r(v), r = 0..n-1
    for v in range(n):
        x = 0
        for r in range(n):
            x |= (1 << (Dm - dist[r][v])) << (L * r)
        PW.append(x)
    order = bfs(adj, root)[2]
    SM = [0] * n                                # SM[i]: lanes max_{j >= i} w_r(order[j])
    best = [0] * n
    for i in range(n - 1, -1, -1):
        v = order[i]
        for r in range(n):
            wr = 1 << (Dm - dist[r][v])
            if wr > best[r]:
                best[r] = wr
        x = 0
        for r in range(n):
            x |= best[r] << (L * r)
        SM[i] = x
    HIGH = 0
    KADD = 0
    for r in range(n):
        HIGH |= 1 << (L * r + L - 1)
        KADD |= ((1 << (L - 1)) - T) << (L * r)

    # Last-move rule (lanes indexed by the pairs p = (r, u), u a neighbour of r): with d' the distance in G - r
    # and w'_p(v) = 2^(Dm2 - d'(v, u)) (0 if v = r or v is cut off from u in G - r), a solvable D with D(r) = 0
    # has W'_p(D) = sum_v D(v) w'_p(v) >= 2 * 2^Dm2 for some neighbour u of r.  One-line proof: take a sequence
    # reaching r and stop at the first move into r, say u -> r; before it no move touches r (r holds no pebble),
    # so the earlier moves are moves of G - r that put 2 pebbles on u, and the weight argument in G - r gives it.
    pairs = []
    if last_move:
        dist2 = {}
        for r in range(n):
            sub = [[x for x in adj[v] if x != r] if v != r else [] for v in range(n)]
            for u in adj[r]:
                du = bfs(sub, u)[0]
                du[r] = -1
                dist2[(r, u)] = du
                pairs.append((r, u))
        finite = [d for p in pairs for d in dist2[p] if d >= 0]
        Dm2 = max(finite) if finite else 0
    else:
        Dm2 = 0
    T2 = 1 << Dm2
    L2 = Dm2 + 3 + (2 * k + 1).bit_length()
    PW2 = [0] * n
    SM2 = [0] * n
    NM2 = [0] * n                               # NM2[r]: the top bits of the lanes (r, u)
    KADD2 = 0
    if pairs:
        for p, (r, u) in enumerate(pairs):
            KADD2 |= ((1 << (L2 - 1)) - 2 * T2) << (L2 * p)
            NM2[r] |= 1 << (L2 * p + L2 - 1)
            du = dist2[(r, u)]
            for v in range(n):
                if du[v] >= 0:
                    PW2[v] |= (1 << (Dm2 - du[v])) << (L2 * p)
        best2 = [0] * len(pairs)
        for i in range(n - 1, -1, -1):
            v = order[i]
            x = 0
            for p, (r, u) in enumerate(pairs):
                d = dist2[(r, u)][v]
                if d >= 0 and (1 << (Dm2 - d)) > best2[p]:
                    best2[p] = 1 << (Dm2 - d)
                x |= best2[p] << (L2 * p)
            SM2[i] = x
    # Lane bounds for the last-move lanes: a lane holds at most 2k * 2^Dm2 < 2^(L2-1), so lanes never carry
    # into each other, and adding 2^(L2-1) - 2 * 2^Dm2 sets a lane's top bit exactly when it is >= 2 * 2^Dm2.

    tds = [target_data(adj, r) for r in range(n)]
    D = [0] * n
    killer = [-1]
    zeros = []                                  # assigned vertices with D = 0, most recent last
    caps = [()] * n                             # caps[j]: vertices x_i (i < j) with D(x_j) <= D(x_i)
    if symmetry:
        pos = {v: i for i, v in enumerate(order)}
        cl = [[] for _ in range(n)]
        orbits = stabilizer_orbits(dist, order)
        for i, orb in enumerate(orbits):
            for y in orb:
                if y != order[i]:
                    cl[pos[y]].append(order[i])
        caps = [tuple(c) for c in cl]
        stats['orbit_constraints'] = stats.get('orbit_constraints', 0) + sum(len(c) for c in caps)

    def leaf(Wp, Wp2):
        stats['leaves'] += 1
        if deadline is not None and (stats['leaves'] & 255) == 0 and time.time() > deadline:
            raise Timeout()
        if pairs:
            Y = Wp2 + KADD2
            for r in range(n):
                if D[r] == 0 and not (Y & NM2[r]):
                    stats['last_move_cuts'] = stats.get('last_move_cuts', 0) + 1
                    return None                 # last-move rule fails for r (proof above)
        stats['searched'] = stats.get('searched', 0) + 1
        kr = killer[0]
        if kr >= 0 and D[kr] == 0 and search(D, kr, tds[kr], stats) is None:
            return None
        ws = sorted(((Wp >> (L * r)) & lane_mask, r) for r in range(n) if D[r] == 0 and r != kr)
        for _, r in ws:
            if search(D, r, tds[r], stats) is None:
                killer[0] = r
                return None
        return list(D)

    def rec(i, b, Wp, Wp2):
        stats['nodes'] += 1
        if deadline is not None and (stats['nodes'] & 4095) == 0 and time.time() > deadline:
            raise Timeout()
        if ((Wp + b * SM[i] + KADD) & HIGH) != HIGH:
            return None                         # weight bound fails for some r: cut (proof above)
        if b == 0:
            return leaf(Wp, Wp2)
        if zeros and pairs:
            Y = Wp2 + b * SM2[i] + KADD2        # upper bounds on W'_p over all completions
            for r in reversed(zeros):
                if not (Y & NM2[r]):
                    return None                 # last-move rule fails for r in every completion: cut
        v = order[i]
        top = b
        for x in caps[i]:                       # symmetry pruning (proof above)
            if D[x] < top:
                top = D[x]
        if i == n - 1:
            if top < b:
                return None
            D[v] = b
            res = leaf(Wp + b * PW[v], Wp2 + b * PW2[v])
            D[v] = 0
            return res
        pv = PW[v]
        pv2 = PW2[v]
        for c in range(top, -1, -1):
            D[v] = c
            if c == 0:
                zeros.append(v)
                res = rec(i + 1, b, Wp, Wp2)
                zeros.pop()
            else:
                res = rec(i + 1, b - c, Wp + c * pv, Wp2 + c * pv2)
            if res is not None:
                D[v] = 0
                return res
        D[v] = 0
        return None

    return rec(0, k, 0, 0)


def find_solvable_distribution_naive(adj, k):
    """Reference for the self-test: all multisets of size k, each tested with the brute-force reachability
    below (no pruning at all)."""
    n = len(adj)
    for combo in itertools.combinations_with_replacement(range(n), k):
        D = [0] * n
        for v in combo:
            D[v] += 1
        if all(naive_reachable(adj, D)):
            return D
    return None


def naive_reachable(adj, D):
    """Reference for the self-test: breadth-first exploration of every configuration reachable from D, without
    pruning; returns for each vertex whether some reachable configuration has a pebble on it."""
    n = len(adj)
    start = tuple(D)
    seen = {start}
    frontier = [start]
    hit = [c >= 1 for c in D]
    while frontier:
        nxt = []
        for C in frontier:
            for v in range(n):
                if C[v] >= 2:
                    for u in adj[v]:
                        L = list(C)
                        L[v] -= 2
                        L[u] += 1
                        t = tuple(L)
                        if t not in seen:
                            seen.add(t)
                            nxt.append(t)
                            hit[u] = True
        frontier = nxt
    return hit


def optimal_pebbling_number(adj, stats=None):
    """Least k such that some distribution of k pebbles is solvable (exhaustive), with a witness."""
    k = 1
    while True:
        D = find_solvable_distribution(adj, k, stats)
        if D is not None:
            return k, D
        k += 1


# --------------------------------------------------------------------------------------------------------------
# Line checks (items 1, 3, 4).
# --------------------------------------------------------------------------------------------------------------
def _is_uint(s):
    return s.isascii() and s.isdigit()


def parse_distribution(field, n):
    """'v:c,v:c,...' -> list of counts.  Vertices in 0..n-1, each at most once, counts >= 1."""
    D = [0] * n
    if field == '':
        return D
    for item in field.split(','):
        a, sep, c = item.partition(':')
        if not sep or not _is_uint(a) or not _is_uint(c):
            raise ValueError('distribution item %r is not of the form v:c' % item)
        v = int(a)
        cnt = int(c)
        if v >= n:
            raise ValueError('distribution vertex %d out of range 0..%d' % (v, n - 1))
        if cnt < 1:
            raise ValueError('distribution item %r lists a vertex with %d pebbles (listed counts must be >= 1)'
                             % (item, cnt))
        if D[v]:
            raise ValueError('distribution lists vertex %d twice' % v)
        D[v] = cnt
    return D


def check_line(text, cls, n_exp, stats):
    """Check one result line.  Returns (verdict, graph6, None) or (verdict_or_None, graph6_or_None, error)."""
    fields = text.split('\t')
    if len(fields) < 4:
        return None, None, 'expected at least 4 tab-separated columns, found %d' % len(fields)
    g6, verdict, s_str, d_str = (f.strip(' ') for f in fields[:4])
    try:
        n, adj = decode_graph6(g6)
    except ValueError as e:
        return None, g6, 'bad graph6: %s' % e
    if n != n_exp:
        return None, g6, 'graph has n = %d vertices, expected n = %d' % (n, n_exp)
    degs = [len(a) for a in adj]
    if cls in ('cubic', 'cubicg5', 'quartic'):
        d = 4 if cls == 'quartic' else 3
        bad = [v for v in range(n) if degs[v] != d]
        if bad:
            return None, g6, 'class %s: vertex %d has degree %d' % (cls, bad[0], degs[bad[0]])
        if cls == 'cubicg5':
            short = short_cycle(adj)
            if short:
                return None, g6, 'class cubicg5: %s' % short
    else:
        bad = [v for v in range(n) if degs[v] < 3]
        if bad:
            return None, g6, 'class d3: vertex %d has degree %d < 3' % (bad[0], degs[bad[0]])
    if not is_connected(adj):
        return None, g6, 'graph is not connected'
    if verdict not in ('below', 'tight'):
        return None, g6, 'verdict %r is neither below nor tight' % verdict
    if not _is_uint(s_str):
        return verdict, g6, 'size %r is not a nonnegative integer' % s_str
    s = int(s_str)
    try:
        D = parse_distribution(d_str, n)
    except ValueError as e:
        return verdict, g6, str(e)
    size = sum(D)
    if size != s:
        return verdict, g6, 'listed distribution has size %d but the size column says %d' % (size, s)
    h = half_up(n)
    if s > h:
        return verdict, g6, 'size %d > ceil(n/2) = %d' % (s, h)
    if verdict == 'below' and s > h - 1:
        return verdict, g6, "'below' line with size %d > ceil(n/2) - 1 = %d" % (s, h - 1)
    if verdict == 'tight' and s != h:
        return verdict, g6, "'tight' line with size %d != ceil(n/2) = %d" % (s, h)
    err = certify_solvable(adj, adj_masks(adj), D, stats)
    if err is not None:
        return verdict, g6, err
    return verdict, g6, None


# --------------------------------------------------------------------------------------------------------------
# Workers.
# --------------------------------------------------------------------------------------------------------------
_CTX = {}


def _init_worker(ctx):
    _CTX.clear()
    _CTX.update(ctx)


def check_chunk(chunk):
    """chunk = list of (line number, line bytes).  Returns aggregated results for the chunk."""
    cls = _CTX['cls']
    n = _CTX['n']
    want_tight = _CTX['want_tight']
    stats = {}
    res = {'graphs': 0, 'below': 0, 'tight': 0, 'failures': 0, 'first': None, 'tight_list': [], 'stats': stats}
    for lineno, raw in chunk:
        res['graphs'] += 1
        try:
            text = raw.decode('ascii')
        except UnicodeDecodeError:
            verdict, g6, err = None, None, 'line contains non-ASCII bytes'
        else:
            try:
                verdict, g6, err = check_line(text, cls, n, stats)
            except Exception as e:      # never let a malformed line crash the run: it is a failure
                verdict, g6, err = None, None, 'internal error while checking: %r' % (e,)
        if verdict == 'below':
            res['below'] += 1
        elif verdict == 'tight':
            res['tight'] += 1
        if err is not None:
            res['failures'] += 1
            if res['first'] is None:
                res['first'] = (lineno, err)
        elif verdict == 'tight' and want_tight:
            res['tight_list'].append((lineno, g6))
    return res


def lower_task(task):
    """Item 5 for one tight graph: task = (line number, graph6, k, timeout in seconds or None, symmetry)."""
    lineno, g6, k, timeout, symmetry = task
    n, adj = decode_graph6(g6)
    stats = {}
    t0 = time.time()
    deadline = None if timeout is None else t0 + timeout
    try:
        D = find_solvable_distribution(adj, k, stats, deadline, symmetry=symmetry)
    except Timeout:
        return lineno, 'timeout', stats, time.time() - t0, None
    if D is None:
        return lineno, 'ok', stats, time.time() - t0, None
    # A solvable distribution of k = ceil(n/2) - 1 pebbles contradicts 'tight'; certify it by replay.
    err = certify_solvable(adj, adj_masks(adj), D, {})
    dstr = ','.join('%d:%d' % (v, c) for v, c in enumerate(D) if c)
    if err is None:
        msg = ("'tight' is false: the distribution %s of %d pebbles is solvable (every vertex reached by a "
               "replayed sequence)" % (dstr, k))
    else:
        msg = 'internal inconsistency: enumeration returned %s but certification says: %s' % (dstr, err)
    return lineno, 'fail', stats, time.time() - t0, msg


# --------------------------------------------------------------------------------------------------------------
# File-level driver.
# --------------------------------------------------------------------------------------------------------------
def find_labelg():
    p = shutil.which('labelg')
    if p:
        return p
    for cand in ('/opt/homebrew/bin/labelg', '/usr/local/bin/labelg'):
        if os.path.isfile(cand) and os.access(cand, os.X_OK):
            return cand
    return None


def short_cycle(adj):
    """None if the graph has no cycle of length 3 or 4 (girth >= 5); otherwise a description of one.
    A triangle is an edge uw whose ends have a common neighbour; a 4-cycle is two distinct vertices with two
    common neighbours."""
    n = len(adj)
    nb = [set(a) for a in adj]
    for u in range(n):
        for w in adj[u]:
            if w > u:
                c = nb[u] & nb[w]
                if c:
                    return 'triangle %d-%d-%d' % (u, w, min(c))
    for u in range(n):
        for w in range(u + 1, n):
            c = sorted(nb[u] & nb[w])
            if len(c) >= 2:
                return '4-cycle %d-%d-%d-%d' % (u, c[0], w, c[1])
    return None


def parse_name(path):
    base = os.path.basename(path)
    m = re.search(r'(d3|cubicg5|cubic|quartic)[_\-.]*n?(\d+)', base)
    if not m:
        return None, None
    return m.group(1), int(m.group(2))


def open_lines(path):
    """Iterator over the raw lines (bytes, without line ending) of a plain or gzip file."""
    with open(path, 'rb') as f:
        magic = f.read(2)
    opener = gzip.open if magic == b'\x1f\x8b' else open
    with opener(path, 'rb') as f:
        for line in f:
            yield line.rstrip(b'\r\n')


def verify_source(name, line_factory, cls, n, opts, out=sys.stdout):
    """Check one result file.  line_factory() returns a fresh iterator over its raw lines (bytes).
    Returns True on PASS."""
    t_start = time.time()
    h = half_up(n)
    failures = []          # (line number or None, message); line-level failures come from the workers
    p = lambda *a: print(*a, file=out, flush=True)
    p('== %s' % name)
    p('   class %s (%s), n = %d, ceil(n/2) = %d' % (cls, CLASS_DESC.get(cls, '?'), n, h))
    if cls not in OEIS:
        p('   RESULT: FAIL -- unknown class %r' % cls)
        return False

    labelg = None if opts.get('no_labelg') else find_labelg()
    tmpdir = tempfile.mkdtemp(prefix='verify_') if labelg else None
    g6_path = os.path.join(tmpdir, 'in.g6') if labelg else None
    g6_file = open(g6_path, 'wb') if labelg else None
    seen_g6 = set()
    dup_g6 = []            # (line number, graph6) of strings seen before
    graph_lines = array.array('l')
    skipped = [0]
    chunk_size = opts.get('chunk', 0) or (2000 if n <= 12 else 250)

    def chunks():
        buf = []
        lineno = 0
        for raw in line_factory():
            lineno += 1
            if not raw.strip() or raw.startswith(b'#'):
                skipped[0] += 1
                continue
            g = raw.split(b'\t', 1)[0].strip(b' ')
            if g in seen_g6:
                dup_g6.append((lineno, g))
            else:
                seen_g6.add(g)
            if g6_file is not None:
                g6_file.write(g + b'\n')
            graph_lines.append(lineno)
            buf.append((lineno, raw))
            if len(buf) >= chunk_size:
                yield buf
                buf = []
        if buf:
            yield buf

    ctx = {'cls': cls, 'n': n, 'want_tight': bool(opts.get('lower'))}
    jobs = opts.get('jobs') or 1
    totals = {'graphs': 0, 'below': 0, 'tight': 0, 'failures': 0}
    stats = {}
    tight_list = []
    first_line_fail = None
    stopped_early = False
    read_error = None

    def absorb(res):
        nonlocal first_line_fail
        for key in totals:
            totals[key] += res[key]
        for key, val in res['stats'].items():
            stats[key] = stats.get(key, 0) + val
        tight_list.extend(res['tight_list'])
        if res['first'] is not None and (first_line_fail is None or res['first'][0] < first_line_fail[0]):
            first_line_fail = res['first']

    pool = None
    try:
        if jobs > 1:
            import multiprocessing as mp
            pool = mp.get_context('spawn').Pool(jobs, initializer=_init_worker, initargs=(ctx,))
            results = pool.imap(check_chunk, chunks())
        else:
            _init_worker(ctx)
            results = map(check_chunk, chunks())
        last_report = time.time()
        for res in results:
            absorb(res)
            if opts.get('progress') and time.time() - last_report > 60:
                last_report = time.time()
                print('   ... %d lines checked (%.0f s)' % (totals['graphs'], time.time() - t_start),
                      file=sys.stderr, flush=True)
            if opts.get('fail_fast') and (res['first'] is not None or dup_g6):
                stopped_early = True
                break
    except (OSError, EOFError, ValueError, zlib.error) as e:   # unreadable or corrupt file (e.g. bad gzip data)
        read_error = 'error while reading the file: %r' % (e,)
        stopped_early = True
    finally:
        if pool is not None:
            if stopped_early:
                pool.terminate()
            else:
                pool.close()
            pool.join()
        if g6_file is not None:
            g6_file.close()
    t_lines = time.time() - t_start

    if read_error is not None:
        failures.append((None, read_error))
    if first_line_fail is not None:
        failures.append(first_line_fail)

    # Item 2: distinct graph6 strings.
    if dup_g6:
        ln, g = dup_g6[0]
        first_ln = None
        if not stopped_early:
            cnt = 0
            for raw in line_factory():
                cnt += 1
                if raw.split(b'\t', 1)[0].strip(b' ') == g:
                    first_ln = cnt
                    break
        failures.append((ln, 'graph6 string %s duplicates line %s (%d duplicated strings in all)'
                         % (g.decode('latin-1'), first_ln if first_ln else '?', len(dup_g6))))
    ngraphs = totals['graphs']
    expected = OEIS[cls].get(n)

    # Item 2: pairwise non-isomorphic, via canonical labels.
    iso_note = None
    if stopped_early:
        iso_note = 'not run (stopped at the first failure)'
    elif labelg is None:
        iso_note = ('labelg not available%s: checked only that the graph6 strings are distinct'
                    % (' (--no-labelg)' if opts.get('no_labelg') else ''))
    elif first_line_fail is not None:
        iso_note = 'labelg not run (some lines failed to parse or check)'
    else:
        out_path = os.path.join(tmpdir, 'out.g6')
        t0 = time.time()
        proc = subprocess.run([labelg, '-q', g6_path, out_path], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if proc.returncode != 0:
            failures.append((None, 'labelg failed (exit %d): %s' % (proc.returncode,
                                                                    proc.stderr.decode('latin-1')[:200])))
            iso_note = 'labelg failed'
        else:
            seen_g6.clear()            # no longer needed; frees memory before the canonical forms are read
            canon = set()
            dup = None                 # (index of the first graph whose canonical form was seen before, form)
            count = 0
            with open(out_path, 'rb') as f:
                for idx, line in enumerate(f):
                    count += 1
                    c = line.rstrip(b'\r\n')
                    if c in canon:
                        if dup is None:
                            dup = (idx, c)
                    else:
                        canon.add(c)
            if count != ngraphs:
                failures.append((None, 'labelg returned %d graphs for %d input graphs' % (count, ngraphs)))
            ndistinct = len(canon)
            del canon
            if dup is not None:
                with open(out_path, 'rb') as f:
                    prev = next(i for i, line in enumerate(f) if line.rstrip(b'\r\n') == dup[1])
                failures.append((graph_lines[dup[0]], 'graph is isomorphic to the graph on line %d (labelg '
                                 'canonical forms agree; %d distinct canonical forms among %d graphs)'
                                 % (graph_lines[prev], ndistinct, ngraphs)))
            iso_note = ('labelg canonical forms: %d distinct among %d graphs (%.1f s)'
                        % (ndistinct, ngraphs, time.time() - t0))
    if tmpdir:
        shutil.rmtree(tmpdir, ignore_errors=True)

    if not stopped_early:
        if expected is None:
            failures.append((None, 'no OEIS count known for class %s, n = %d' % (cls, n)))
        elif ngraphs != expected:
            failures.append((None, 'file has %d graphs; the class %s, n = %d has %d (OEIS)'
                             % (ngraphs, cls, n, expected)))

    # Item 5.
    lower_note = None
    if opts.get('lower') and not stopped_early:
        k = h - 1
        cand = sorted(tight_list)
        maxl = opts.get('max_lower')
        how = 'all tight lines'
        if maxl is not None and maxl < len(cand):
            if opts.get('lower_random'):
                rng = random.Random(opts.get('seed', 0))
                cand = sorted(rng.sample(cand, maxl))
                how = 'random sample of %d (seed %d)' % (maxl, opts.get('seed', 0))
            else:
                cand = cand[:maxl]
                how = 'first %d tight lines in file order' % maxl
        sym = not opts.get('no_symmetry')
        tasks = [(ln, g, k, opts.get('lower_timeout'), sym) for ln, g in cand]
        t0 = time.time()
        n_ok = n_to = n_fail = 0
        lstats = {}
        lfail = None
        pool = None
        try:
            if jobs > 1 and len(tasks) > 1:
                import multiprocessing as mp
                pool = mp.get_context('spawn').Pool(min(jobs, len(tasks)))
                it = pool.imap_unordered(lower_task, tasks)
            else:
                it = map(lower_task, tasks)
            last_report = time.time()
            done = 0
            for ln, status, st, dt, msg in it:
                done += 1
                for key, val in st.items():
                    lstats[key] = lstats.get(key, 0) + val
                if status == 'ok':
                    n_ok += 1
                elif status == 'timeout':
                    n_to += 1
                else:
                    n_fail += 1
                    if lfail is None or ln < lfail[0]:
                        lfail = (ln, msg)
                if opts.get('progress') and time.time() - last_report > 60:
                    last_report = time.time()
                    print('   ... lower bound: %d of %d tight graphs done (%.0f s)'
                          % (done, len(tasks), time.time() - t0), file=sys.stderr, flush=True)
        finally:
            if pool is not None:
                pool.close()
                pool.join()
        if lfail is not None:
            failures.append(lfail)
        lower_note = ('checked %d of %d tight graphs (%s), k = ceil(n/2) - 1 = %d: %d with no solvable '
                      'distribution of k pebbles, %d refuted, %d timed out (not counted as checked); '
                      'enumeration nodes %d, complete distributions reached %d (%d cut by the last-move rule, '
                      '%d decided by exhaustive search), symmetry %s, %.1f s'
                      % (n_ok + n_fail, totals['tight'], how, k, n_ok, n_fail, n_to,
                         lstats.get('nodes', 0), lstats.get('leaves', 0), lstats.get('last_move_cuts', 0),
                         lstats.get('searched', 0),
                         'off' if not sym else 'on (%d orbit constraints)' % lstats.get('orbit_constraints', 0),
                         time.time() - t0))
        if n_to:
            lower_note += '; WARNING: %d tight graphs timed out and were NOT checked' % n_to

    failures.sort(key=lambda f: (f[0] is None, f[0] if f[0] is not None else 0))
    ok = not failures
    p('   graphs read: %d (OEIS count %s)%s%s' % (ngraphs, expected,
                                                 ', %d blank/comment lines skipped' % skipped[0] if skipped[0] else '',
                                                 ' [stopped early]' if stopped_early else ''))
    p('   below: %d   tight: %d   lines failing: %d' % (totals['below'], totals['tight'], totals['failures']))
    p('   distinct graph6 strings: %s' % ('yes' if not dup_g6 else 'NO (%d duplicates)' % len(dup_g6)))
    p('   isomorphism: %s' % iso_note)
    p('   solvability: %d (line, target) pairs certified by a replayed sequence (%d moves replayed); sequences '
      'from an own pebble or a shortest path from one vertex: %d; exhaustive-search calls: %d (%d states)'
      % (stats.get('replayed', 0), stats.get('moves', 0), stats.get('direct', 0), stats.get('searches', 0),
         stats.get('states', 0)))
    if opts.get('lower'):
        p('   lower bound (--lower): %s' % (lower_note or 'not run (stopped at the first failure)'))
    else:
        p('   lower bound: not checked (use --lower)')
    p('   time: %.1f s for the line checks, %.1f s in all (jobs = %d)' % (t_lines, time.time() - t_start, jobs))
    if ok:
        p('   RESULT: PASS')
    else:
        ln, msg = failures[0]
        p('   RESULT: FAIL -- %s%s' % ('line %d: ' % ln if ln is not None else '', msg))
        if len(failures) > 1:
            p('   (%d further failure reports; the first per kind is listed)' % (len(failures) - 1))
            for ln2, msg2 in failures[1:5]:
                p('     - %s%s' % ('line %d: ' % ln2 if ln2 is not None else '', msg2))
    return ok


# --------------------------------------------------------------------------------------------------------------
# Self-test.
# --------------------------------------------------------------------------------------------------------------
def g_path(n):
    return n, [(i, i + 1) for i in range(n - 1)]


def g_cycle(n):
    return n, [(i, (i + 1) % n) for i in range(n)]


def g_complete(n):
    return n, [(i, j) for i in range(n) for j in range(i + 1, n)]


def g_ladder(m):        # P_m x K_2: vertices i (top) and m + i (bottom)
    e = [(i, m + i) for i in range(m)]
    e += [(i, i + 1) for i in range(m - 1)] + [(m + i, m + i + 1) for i in range(m - 1)]
    return 2 * m, e


def g_prism(m):         # C_m x K_2
    e = [(i, m + i) for i in range(m)]
    e += [(i, (i + 1) % m) for i in range(m)] + [(m + i, m + (i + 1) % m) for i in range(m)]
    return 2 * m, e


def g_moebius(m):       # the 2m-cycle with the m chords joining opposite vertices
    e = [(i, (i + 1) % (2 * m)) for i in range(2 * m)] + [(i, i + m) for i in range(m)]
    return 2 * m, e


def g_petersen():
    e = [(i, (i + 1) % 5) for i in range(5)] + [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    e += [(i, i + 5) for i in range(5)]
    return 10, e


def to_adj(n, edges):
    adj = [[] for _ in range(n)]
    for a, b in set((min(a, b), max(a, b)) for a, b in edges):
        adj[a].append(b)
        adj[b].append(a)
    return adj


def relabel(n, edges, perm):
    return [(perm[a], perm[b]) for a, b in edges]


def selftest(jobs):
    ok_all = True
    t_all = time.time()

    def report(name, ok, detail=''):
        nonlocal ok_all
        ok_all &= ok
        print('  [%s] %s%s' % ('ok' if ok else 'FAILED', name, (' -- ' + detail) if detail else ''), flush=True)

    print('Self-test')
    print(' graph6 and replay')
    n, adj = decode_graph6('DQc')
    report("graph6 spec example 'DQc' = n 5, edges 0-2 0-4 1-3 3-4",
           n == 5 and sorted(tuple(sorted((a, b))) for a in range(n) for b in adj[a] if a < b)
           == [(0, 2), (0, 4), (1, 3), (3, 4)] and encode_graph6(5, [(0, 2), (0, 4), (1, 3), (3, 4)]) == 'DQc')
    rng = random.Random(12345)
    good = True
    for _ in range(300):
        n = rng.randint(1, 20)
        es = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.3]
        n2, adj2 = decode_graph6(encode_graph6(n, es))
        got = sorted((a, b) for a in range(n2) for b in adj2[a] if a < b)
        good &= (n2 == n and got == sorted(es))
    report('graph6 encode/decode round trip on 300 random graphs', good)
    bad_inputs = ['', 'D', 'DQcc', 'DQd', 'D\x7fc', '~??', 'D Qc']
    rej = []
    for s in bad_inputs:
        try:
            decode_graph6(s)
            rej.append(False)
        except ValueError:
            rej.append(True)
    report('graph6 decoder rejects malformed strings (short, long, padding bit set, bad byte, n >= 63)',
           all(rej), '%d/%d rejected' % (sum(rej), len(rej)))
    n, es = g_path(4)
    adj = to_adj(n, es)
    m = adj_masks(adj)
    D = [4, 0, 0, 0]
    report('replay accepts 0->1, 0->1, 1->2 on P4 with D = (4,0,0,0) for target 2',
           replay(m, D, [(0, 1), (0, 1), (1, 2)], 2) is None)
    report('replay rejects a move along a non-edge', replay(m, D, [(0, 2)], 2) is not None)
    report('replay rejects a move from a vertex with < 2 pebbles',
           replay(m, D, [(0, 1), (1, 2)], 2) is not None)
    report('replay rejects a sequence that does not reach the target', replay(m, D, [(0, 1)], 3) is not None)

    print(' exact search against brute force')
    good = True
    cases = 0
    for _ in range(400):
        n = rng.randint(2, 8)
        while True:
            es = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.4]
            adj = to_adj(n, es)
            if is_connected(adj):
                break
        D = [0] * n
        for _ in range(rng.randint(0, 7)):
            D[rng.randrange(n)] += 1
        ref = naive_reachable(adj, D)
        masks = adj_masks(adj)
        for r in range(n):
            mv = search(D, r, target_data(adj, r))
            cases += 1
            if (mv is not None) != ref[r] or (mv is not None and replay(masks, D, mv, r) is not None):
                good = False
        seqs, bad = find_sequences(adj, D)
        if (bad is None) != all(ref):
            good = False
    report('search() agrees with unpruned brute-force reachability', good, '%d (graph, D, r) cases' % cases)
    good = True
    cases = 0
    for _ in range(60):
        n = rng.randint(2, 7)
        while True:
            es = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.45]
            adj = to_adj(n, es)
            if is_connected(adj):
                break
        for k in range(1, 5):
            a = find_solvable_distribution(adj, k)
            b = find_solvable_distribution_naive(adj, k)
            cases += 1
            if (a is None) != (b is None):
                good = False
            if a is not None and certify_solvable(adj, adj_masks(adj), a) is not None:
                good = False
    for _ in range(60):
        n = rng.randint(3, 8)
        es = [(i, rng.randrange(i)) for i in range(1, n)]          # a random tree (many cut vertices) ...
        es += [(rng.randrange(n), rng.randrange(n)) for _ in range(rng.randint(0, 3))]   # ... plus a few edges
        adj = to_adj(n, [(a, b) for a, b in es if a != b])
        for k in range(1, 6):
            a = find_solvable_distribution(adj, k)
            b = find_solvable_distribution_naive(adj, k)
            cases += 1
            if (a is None) != (b is None):
                good = False
            if a is not None and certify_solvable(adj, adj_masks(adj), a) is not None:
                good = False
    report('pruned enumeration agrees with unpruned enumeration (existence of a solvable D of size k)', good,
           '%d (graph, k) cases, random graphs and random trees plus a few edges' % cases)
    good = True
    cases = 0
    sym_graphs = [g_cycle(7), g_cycle(8), g_complete(5), g_prism(4), g_prism(5), g_moebius(4), g_moebius(5),
                  g_ladder(4), g_ladder(5), g_petersen(), g_complete(4), (6, [(a, b) for a in range(3)
                                                                                for b in range(3, 6)])]
    for n, es in sym_graphs:
        adj = to_adj(n, es)
        for k in range(1, 7):
            a = find_solvable_distribution(adj, k, symmetry=True)
            b = find_solvable_distribution(adj, k, symmetry=False, last_move=False)
            b2 = find_solvable_distribution(adj, k, symmetry=False, last_move=True)
            cases += 1
            if (a is None) != (b is None) or (a is None) != (b2 is None):
                good = False
            if n <= 8 and k <= 5:
                c = find_solvable_distribution_naive(adj, k)
                if (c is None) != (a is None):
                    good = False
            if a is not None and certify_solvable(adj, adj_masks(adj), a) is not None:
                good = False
    report('symmetry and last-move pruning change no answer on symmetric graphs (cycles, prisms, Moebius '
           'ladders, ladders, K4, K5, K33, Petersen)', good,
           '%d (graph, k) cases, each with both prunings on, both off, last-move only; unpruned brute force for '
           'n <= 8' % cases)
    good = True
    for name, (n, es), size in [('C_8', g_cycle(8), 16), ('prism C_5 x K_2', g_prism(5), 20),
                                ('Petersen', g_petersen(), 120), ('K_5', g_complete(5), 120),
                                ('P_5', g_path(5), 2)]:
        dist = [bfs(to_adj(n, es), r)[0] for r in range(n)]
        orbits = stabilizer_orbits(dist, bfs(to_adj(n, es), 0)[2])
        prod = 1
        for o in orbits:
            prod *= len(o)
        good &= (prod == size)
    report('stabiliser-chain orbits give the right group orders (|Aut C_8| = 16, prism C_5 x K_2 = 20, '
           'Petersen = 120, K_5 = 120, P_5 = 2)', good)

    print(' optimal pebbling numbers of known families (PROBLEM.md section 5), exhaustive')
    fam = []
    for n in range(1, 13):
        fam.append(('P_%d' % n, g_path(n), (2 * n + 2) // 3))
    for n in range(3, 13):
        fam.append(('C_%d' % n, g_cycle(n), (2 * n + 2) // 3))
    for n in range(2, 9):
        fam.append(('K_%d' % n, g_complete(n), 2))
    for m in range(2, 9):
        fam.append(('P_%d x K_2' % m, g_ladder(m), {2: 3, 5: 6}.get(m, m)))
    for m in range(3, 9):
        fam.append(('C_%d x K_2' % m, g_prism(m), m))
    for m in range(3, 9):
        fam.append(('M_%d' % m, g_moebius(m), m))
    fam.append(('Petersen', g_petersen(), 4))
    for name, (n, es), expect in fam:
        adj = to_adj(n, es)
        t0 = time.time()
        st = {}
        k, D = optimal_pebbling_number(adj, st)
        cert = certify_solvable(adj, adj_masks(adj), D)
        report('%-10s n=%2d  computed %d, known %d' % (name, n, k, expect), k == expect and cert is None,
               'witness %s, %d leaves, %.2f s'
               % (','.join('%d:%d' % (v, c) for v, c in enumerate(D) if c), st.get('leaves', 0), time.time() - t0))

    print(' whole-file checks on small in-memory files (correct ones must PASS, corrupted ones must FAIL)')
    # d3, n = 5: K5, K5 - e, W4 (= K5 minus a perfect matching of K4) -- the 3 graphs of the class.
    k5 = encode_graph6(*g_complete(5))
    k5e = encode_graph6(5, [e for e in g_complete(5)[1] if e != (0, 1)])
    w4_edges = [(0, 1), (1, 2), (2, 3), (3, 0), (0, 4), (1, 4), (2, 4), (3, 4)]
    w4 = encode_graph6(5, w4_edges)
    w4_relabelled = encode_graph6(5, relabel(5, w4_edges, [1, 2, 3, 4, 0]))
    c5 = encode_graph6(*g_cycle(5))
    petersen = encode_graph6(*g_petersen())
    prism5 = encode_graph6(*g_prism(5))
    d3_5 = ['%s\tbelow\t2\t0:2' % k5, '%s\tbelow\t2\t2:2\tcomment column' % k5e, '%s\tbelow\t2\t4:2' % w4]
    # cubic, n = 6: K_{3,3} and the prism C3 x K2; both have optimal pebbling number 3 = ceil(6/2).
    k33_edges = [(a, b) for a in range(3) for b in range(3, 6)]
    k33 = encode_graph6(6, k33_edges)
    prism3 = encode_graph6(*g_prism(3))
    cubic_6 = ['%s\ttight\t3\t0:2,3:1' % k33, '%s\ttight\t3\t0:2,3:1' % prism3]
    pad_bad = k5[:-1] + chr(((ord(k5[-1]) - 63) | 1) + 63)  # sets a padding bit (n = 5: 10 bits, 2 padding)
    two_k4 = encode_graph6(8, g_complete(4)[1] + [(a + 4, b + 4) for a, b in g_complete(4)[1]])
    k33_plus = encode_graph6(6, k33_edges + [(0, 1)])
    labelg = find_labelg()
    tests = [
        ('correct d3 n=5 file', 'd3', 5, d3_5, {}, True, None),
        ('correct d3 n=5 file, 2 worker processes', 'd3', 5, d3_5, {'jobs': 2}, True, None),
        ('correct cubic n=6 file with --lower', 'cubic', 6, cubic_6, {'lower': True}, True, None),
        ('size column disagrees with D', 'd3', 5, [d3_5[0].replace('below\t2', 'below\t1')] + d3_5[1:], {},
         False, 'size'),
        ('size > ceil(n/2)', 'd3', 5, ['%s\ttight\t4\t0:4' % k5] + d3_5[1:], {}, False, 'ceil(n/2)'),
        ("'tight' with size < ceil(n/2)", 'd3', 5, ['%s\ttight\t2\t0:2' % k5] + d3_5[1:], {}, False, "'tight'"),
        ("'below' with size = ceil(n/2)", 'd3', 5, ['%s\tbelow\t3\t0:3' % k5] + d3_5[1:], {}, False, "'below'"),
        ('unsolvable D (two single pebbles on K5)', 'd3', 5, ['%s\tbelow\t2\t0:1,1:1' % k5] + d3_5[1:], {},
         False, 'unreachable'),
        ('unsolvable D (2 pebbles on a rim vertex of W4)', 'd3', 5, d3_5[:2] + ['%s\tbelow\t2\t0:2' % w4], {},
         False, 'unreachable'),
        ('wrong degree: C5 in class d3', 'd3', 5, d3_5[:2] + ['%s\tbelow\t2\t0:2' % c5], {}, False, 'degree'),
        ('wrong degree: K33 plus an edge in class cubic', 'cubic', 6,
         ['%s\ttight\t3\t0:2,3:1' % k33_plus, cubic_6[1]], {}, False, 'degree'),
        ('correct cubicg5 n=10 file (Petersen graph, 4 pebbles on one vertex)', 'cubicg5', 10,
         ['%s\tbelow\t4\t0:4' % petersen], {}, True, None),
        ('short cycle: the prism C5 x K2 (a 4-cycle) in class cubicg5', 'cubicg5', 10,
         ['%s\ttight\t5\t0:2,5:2,7:1' % prism5], {}, False, '4-cycle'),
        ('correct quartic n=5 file (K5)', 'quartic', 5, ['%s\tbelow\t2\t0:2' % k5], {}, True, None),
        ('wrong degree: W4 in class quartic', 'quartic', 5, ['%s\tbelow\t2\t0:2' % w4], {}, False, 'degree'),
        ('duplicate graph6 string', 'd3', 5, [d3_5[0], d3_5[0], d3_5[2]], {}, False, 'duplicates'),
        ('wrong count (a graph missing)', 'd3', 5, [d3_5[0], d3_5[2]], {}, False, 'OEIS'),
        ('disconnected graph (2K4 in d3 n=8)', 'd3', 8, ['%s\tbelow\t3\t0:2,4:1' % two_k4], {}, False,
         'not connected'),
        ('distribution vertex out of range', 'd3', 5, ['%s\tbelow\t2\t7:2' % k5] + d3_5[1:], {}, False, 'range'),
        ('distribution lists a vertex twice', 'd3', 5, ['%s\tbelow\t2\t0:1,0:1' % k5] + d3_5[1:], {}, False,
         'twice'),
        ('distribution lists a vertex with 0 pebbles', 'd3', 5, ['%s\tbelow\t2\t0:2,1:0' % k5] + d3_5[1:], {},
         False, '0 pebbles'),
        ('malformed distribution', 'd3', 5, ['%s\tbelow\t2\t0-2' % k5] + d3_5[1:], {}, False, 'form v:c'),
        ('graph6 padding bit set', 'd3', 5, ['%s\tbelow\t2\t0:2' % pad_bad] + d3_5[1:], {}, False, 'padding'),
        ('graph with the wrong n', 'd3', 5, ['%s\tbelow\t2\t0:2' % encode_graph6(*g_complete(6))] + d3_5[1:],
         {}, False, 'expected n = 5'),
        ('missing column', 'd3', 5, ['%s\tbelow\t2' % k5] + d3_5[1:], {}, False, 'columns'),
        ("--lower refutes a false 'tight' (K5 has a solvable D of 2 pebbles)", 'd3', 5,
         ['%s\ttight\t3\t0:3' % k5] + d3_5[1:], {'lower': True}, False, 'solvable'),
        ("without --lower the same file passes (the claim is only checked by --lower)", 'd3', 5,
         ['%s\ttight\t3\t0:3' % k5] + d3_5[1:], {}, True, None),
    ]
    if labelg:
        tests.append(('isomorphic duplicate (W4 relabelled), caught by labelg', 'd3', 5,
                      [d3_5[0], '%s\tbelow\t2\t0:2' % w4_relabelled, d3_5[2]], {}, False, 'isomorphic'))
    tests.append(('isomorphic duplicate without labelg: distinct strings, so it passes (limitation)', 'd3', 5,
                  [d3_5[0], '%s\tbelow\t2\t0:2' % w4_relabelled, d3_5[2]], {'no_labelg': True}, True, None))
    for name, cls, n, lines, extra, expect_pass, keyword in tests:
        o = {'jobs': 1}
        o.update(extra)
        data = [ln.encode('latin-1') for ln in lines]
        buf = _Capture()
        got = verify_source('<%s>' % name, lambda: iter(data), cls, n, o, out=buf)
        text = buf.text()
        res_line = [ln for ln in text.splitlines() if 'RESULT' in ln]
        ok = (got == expect_pass) and (keyword is None or keyword in text)
        report('%s: expected %s, got %s' % (name, 'PASS' if expect_pass else 'FAIL', 'PASS' if got else 'FAIL'),
               ok, '' if expect_pass and got else (res_line[0].strip() if res_line else ''))
        if not ok:
            print(text)
    if not labelg:
        print('  (labelg not found: the isomorphic-duplicate test that needs it was skipped)')
    print('Self-test %s (%.1f s)' % ('PASSED' if ok_all else 'FAILED', time.time() - t_all))
    return ok_all


class _Capture:
    def __init__(self):
        self.parts = []

    def write(self, s):
        self.parts.append(s)

    def flush(self):
        pass

    def text(self):
        return ''.join(self.parts)


# --------------------------------------------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description='Independent checker for optimal-pebbling result files '
                                             '(PROBLEM.md section 4).')
    ap.add_argument('files', nargs='*', help='result files (plain or .gz), named like d3_n10.tsv.gz')
    ap.add_argument('--class', dest='cls', choices=sorted(OEIS), help='override the class parsed from the name')
    ap.add_argument('--n', type=int, help='override n parsed from the file name')
    ap.add_argument('--jobs', type=int, default=os.cpu_count() or 1, help='worker processes (default: all CPUs)')
    ap.add_argument('--lower', action='store_true', help='item 5: exhaustive lower-bound check of tight lines')
    ap.add_argument('--max-lower', type=int, help='check at most this many tight graphs with --lower')
    ap.add_argument('--lower-random', action='store_true', help='with --max-lower: a random sample, not the first')
    ap.add_argument('--seed', type=int, default=0, help='seed for --lower-random')
    ap.add_argument('--lower-timeout', type=float, help='seconds per tight graph; timed-out graphs are reported')
    ap.add_argument('--fail-fast', action='store_true', help='stop a file at its first failing line')
    ap.add_argument('--no-labelg', action='store_true', help='do not use labelg even if it is installed')
    ap.add_argument('--no-symmetry', action='store_true', help='--lower without the automorphism pruning')
    ap.add_argument('--chunk', type=int, default=0, help='lines per work unit (default: 2000 if n <= 12, else 250)')
    ap.add_argument('--quiet', action='store_true', help='no progress messages on stderr')
    ap.add_argument('--selftest', action='store_true', help='run the self-test')
    a = ap.parse_args(argv)
    if not a.files and not a.selftest:
        ap.error('give result files and/or --selftest')
    all_ok = True
    if a.selftest:
        all_ok &= selftest(a.jobs)
    opts = {'jobs': max(1, a.jobs), 'lower': a.lower, 'max_lower': a.max_lower, 'lower_random': a.lower_random,
            'seed': a.seed, 'lower_timeout': a.lower_timeout, 'fail_fast': a.fail_fast, 'no_labelg': a.no_labelg,
            'chunk': a.chunk, 'progress': not a.quiet, 'no_symmetry': a.no_symmetry}
    for path in a.files:
        cls, n = parse_name(path)
        if a.cls:
            cls = a.cls
        if a.n is not None:
            n = a.n
        if cls is None or n is None:
            print('== %s\n   RESULT: FAIL -- cannot tell class and n from the file name (use --class, --n)' % path)
            all_ok = False
            continue
        if not os.path.isfile(path):
            print('== %s\n   RESULT: FAIL -- no such file' % path)
            all_ok = False
            continue
        all_ok &= verify_source(path, lambda p=path: open_lines(p), cls, n, opts)
    print('ALL PASS' if all_ok else 'SOME CHECKS FAILED')
    return 0 if all_ok else 1


if __name__ == '__main__':
    sys.exit(main())
