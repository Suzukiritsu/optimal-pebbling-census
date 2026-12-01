# Question 5.9 for 2-edge-connected claw-free cubic graphs

**Theorem.** Every 2-edge-connected claw-free cubic graph G on n vertices has π_opt(G) ≤ n/2.

Since a cubic graph has an even number of vertices, n/2 = ⌈n/2⌉, so this confirms the bound asked in Question 5.9 of
Bunde, Chambers, Cranston, Milans and West (2008) for this class. The bound is attained by every ring of diamonds
(Remark 2).

## Tools

**Monotonicity.** If D ≤ D′ pointwise and r is reachable under D, then r is reachable under D′ (the same pebbling
sequence is legal from D′, since every vertex has at least as many pebbles at every step). So to show that a
distribution is solvable it suffices to show, for each vertex r, that r is reachable using only some of the pebbles.

**Structure** (S. Oum, *Perfect matchings in claw-free cubic graphs*, Electron. J. Combin. 18 (2011) #P62,
doi:10.37236/549; arXiv:0906.2261v2,
Section 2, Proposition 1, following Palmer et al.). Definitions, quoted in substance from Oum: a *diamond* is an
induced subgraph isomorphic to K4 minus an edge; in a claw-free cubic graph no two distinct diamonds intersect. A
*string of diamonds* is a maximal sequence D_1, …, D_k of diamonds in which D_i has a vertex adjacent to a vertex of
D_{i+1}; it has exactly two vertices of degree 2, the *head* and the *tail*. *Replacing an edge* e = uv with a string
of diamonds with head x and tail y means removing e and adding the edges ux and vy. *Replacing a vertex* v of a cubic
multigraph with a triangle means replacing v by three pairwise adjacent vertices v_1, v_2, v_3 so that the three edges
at v become incident with v_1, v_2, v_3 respectively. A *ring of diamonds* is a connected claw-free cubic graph in
which every vertex is in a diamond (at least 2 diamonds).

> Proposition 1 (Oum). A graph G is 2-edge-connected claw-free cubic if and only if either (i) G is isomorphic to
> K4, (ii) G is a ring of diamonds, or (iii) G can be built from a 2-edge-connected cubic multigraph H by replacing
> some edges of H with strings of diamonds and replacing each vertex of H with a triangle.

Notation for a diamond Δ: its two vertices of degree 3 inside Δ are the *middles* m, m′ (they are adjacent and both
adjacent to the other two vertices); its other two vertices p, q are the *ends* (not adjacent to each other). In a
cubic graph each end has exactly one neighbour outside its diamond and each middle has none. A string of k diamonds
is therefore a path of diamonds: its 2k ends carry one outside edge each; two of them (the head and the tail, the
string's only vertices of degree 2) send theirs out of the string, so the other 2k − 2 ends are joined in pairs by
k − 1 edges between diamonds. These k − 1 edges connect the k diamonds (the sequence is connected), so they form a
tree on the diamonds, and since each diamond has only two ends this tree is a path. We write its diamonds Δ_1, …, Δ_k with
Δ_i = {p_i, m_i, m_i′, q_i} and q_i ~ p_{i+1} for i < k; the head is p_1 and the tail is q_k. (The letter D is kept
for distributions.)

**Perfect matchings of H** (Petersen's theorem, for multigraphs). A 2-edge-connected cubic multigraph H has no loops
(Oum, Section 2) and has a perfect matching. Proof via Tutte's theorem, which holds for multigraphs: let S ⊆ V(H) and
let C be an odd component of H − S. The sum of degrees in C is 3|C|, which is odd, and equals 2·e(C) + e(C, S), so
e(C, S) is odd; it is not 1 because H has no cut-edge, so e(C, S) ≥ 3. Summing over the odd components,
3·odd(H − S) ≤ e(S, V∖S) ≤ 3|S|. Hence odd(H − S) ≤ |S| for every S, and Tutte's theorem gives a perfect matching (it
holds for loopless multigraphs, since matchings and odd components depend only on the underlying simple graph).

## Proof of the theorem

Case (i), G = K4: two pebbles on one vertex reach its three neighbours, so π_opt(K4) ≤ 2 = n/2.

Case (ii), G a ring of r ≥ 2 diamonds, n = 4r: put two pebbles on one middle m of each diamond. The middle m is
adjacent to the other three vertices of its diamond, so one move reaches each of them. Size 2r = n/2.

Case (iii). Let H, the triangles T_x (x ∈ V(H)) and the strings be as in Proposition 1, and let k_e ≥ 0 be the number
of diamonds on the edge e of H (k_e = 0 if e was not replaced). Then n = 3|V(H)| + 4·Σ_e k_e. Fix a perfect matching
M of H. For an edge e = xy of H, write a_x^e ∈ T_x and a_y^e ∈ T_y for the triangle vertices that the edge e (or
its string) is attached to; below we drop the superscript e, since each row concerns one edge. The other two
vertices of T_x are adjacent to a_x. For a matched edge with k_e ≥ 1 we label its string so that p_1 ~ a_x and
q_k ~ a_y.

Define D as the sum of the following pieces, one per edge e of H.

| edge e = xy | pebbles | vertices it covers | count |
|---|---|---|---|
| e ∈ M, k_e = 0 | 2 on a_x, 1 on a_y | T_x ∪ T_y | 3 pebbles, 6 vertices |
| e ∈ M, k_e = k ≥ 1 | 2 on a_x, 1 on p_1, 2 on p_i (2 ≤ i ≤ k), 2 on a_y | T_x ∪ T_y ∪ Δ_1 ∪ … ∪ Δ_k | 2k + 3 pebbles, 4k + 6 vertices |
| e ∉ M | 2 on one middle of each Δ_i | Δ_1 ∪ … ∪ Δ_k | 2k pebbles, 4k vertices |

*Every vertex is covered exactly once.* Each x ∈ V(H) is matched by exactly one edge of M, so each triangle is in
exactly one row of the first two kinds; each diamond lies on exactly one edge of H. Summing the last column over all
edges gives n, and summing the pebbles gives n/2 (each row has pebbles equal to half its vertices). So |D| = n/2.

*Every vertex is reachable.* By monotonicity it suffices to check each row using only its own pebbles.
- Row e ∈ M, k_e = 0: a_x holds 2 pebbles, so its neighbours (the rest of T_x, and a_y) are reachable. A pebbling
  move from a_x to a_y (a_x loses two pebbles, a_y gains one) gives a_y two pebbles, so the other two vertices of T_y (neighbours of a_y) are reachable.
- Row e ∈ M, k_e = k ≥ 1:
  - T_x: a_x holds 2 pebbles; its two triangle neighbours are one move away.
  - p_1 holds a pebble. A pebbling move from a_x to p_1 gives p_1 two pebbles, so m_1 and m_1′ (neighbours of p_1) are reachable.
  - For 2 ≤ i ≤ k, p_i holds 2 pebbles and is adjacent to m_i, m_i′ and q_{i−1}: all reachable in one move.
  - a_y holds 2 pebbles and is adjacent to q_k and to the other two vertices of T_y: all reachable in one move.
  These are all the vertices of the row: T_x, T_y, and for each i the four vertices p_i, m_i, m_i′, q_i (q_i for
  i < k is reached from p_{i+1}, q_k from a_y).
- Row e ∉ M: in each diamond the chosen middle holds 2 pebbles and is adjacent to the other three vertices.

So D is a solvable distribution of size n/2, and π_opt(G) ≤ n/2. ∎

## Remarks

1. **Where the construction came from.** The plan (3 pebbles per matched pair of triangles, 2 per diamond) was
   proposed by the AI agent that wrote the probe's framing; the row for a matched edge carrying a string of
   diamonds, which that plan did not cover, was added by the agent while writing this proof.
2. **Sharpness** (Bunde et al., Proposition 5.4 with k = 3 and every clique K4). Their "ring of cliques" with all
   cliques K4 is exactly a ring of r diamonds; collapsing the two middles of each diamond gives the cycle C_{3r}, so
   π_opt(G) ≥ π_opt(C_{3r}) = 2r = n/2 by their Lemma 5.3 and Theorem 4.5. With Case (ii), π_opt = n/2 exactly.
3. **Independent check.** A separate referee agent checked the proof (verdict: correct, with the minor fixes now
   made), confirmed Proposition 1 computationally for n ≤ 20 with its own decomposition code, and re-checked the
   construction on 43,056 + 750 + 1,848 distributions built from small multigraphs H with strings, all solvable.
   It also found π_opt = n/2 exactly for all 9 graphs of the class with n ≤ 14 (including n ≡ 2 mod 4, which rings
   of diamonds cannot reach); see Remark 5.
4. **Computational check.** `src/clawfree.py` builds the distribution above for every 2-edge-connected claw-free cubic
   graph with at most 20 vertices (31 graphs; up to 50 perfect matchings each, 1,550 constructions) and checks by
   exhaustive search that it is solvable: no failures. `src/clawfree_random.py` does the same on 300 random examples
   with up to 216 vertices and strings of up to 4 diamonds (checking each vertex with the pebbles within distance 3):
   no failures.
5. **Open: is the bound always attained in this class?** Every 2-edge-connected claw-free cubic graph checked so far
   has π_opt = n/2 exactly. If that holds in general, these graphs are a whole family meeting the bound of
   Question 5.9, not only the rings of diamonds.
6. **Not covered.** Claw-free cubic graphs with a cut-edge, and claw-free graphs with minimum degree 3 that are not
   cubic.
