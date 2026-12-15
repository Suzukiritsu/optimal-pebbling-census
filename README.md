# Optimal pebbling of graphs with minimum degree 3

Put some pebbles on the vertices of a connected graph. A move takes two pebbles off one vertex and puts one on a
neighbour, so every move costs a pebble. On the path $a - b - c$, two pebbles on $b$ can reach any vertex: $b$ already
has a pebble, and one move puts one on $a$ or $c$. Two pebbles on $a$ can't, because they only get one pebble as far
as $b$. The optimal pebbling number is the fewest pebbles you can place so that every vertex can be reached, going
back to the same placement before each new target. For this path it is 2.

A connected graph on $n$ vertices never needs more than $\lceil 2n/3\rceil$ pebbles, and paths and cycles need exactly
that many. What if every vertex has at least three neighbours? In 2008 Bunde, Chambers, Cranston, Milans and West
asked whether $\lceil n/2\rceil$ pebbles are then always enough (Question 5.9 of [Pebbling and optimal pebbling in
graphs](http://dwest.web.illinois.edu/pubs/pebbl.pdf)). Some of these graphs do need $n/2$, so for even $n$ one
couldn't ask for less.

I looked for a counterexample among small graphs and there isn't one. The bound holds for every connected graph with
minimum degree at least 3 on up to 10 vertices, and for every connected cubic graph (all degrees exactly 3) on up to
20. It also holds at every size for one family, the connected claw-free cubic graphs with no cut-edge (an edge whose
removal disconnects the graph). The general question is still open.

## The census

For each graph the result files list a placement of at most $\lceil n/2\rceil$ pebbles that reaches everything. The
search also decided whether one pebble fewer could ever work. If it couldn't, I call the graph tight: it needs exactly
$\lceil n/2\rceil$. These are the connected cubic graphs.

| $n$ | graphs | tight |
|---:|---:|---:|
| 4 | 1 | 1 |
| 6 | 2 | 2 |
| 8 | 5 | 5 |
| 10 | 19 | 13 |
| 12 | 85 | 53 |
| 14 | 509 | 159 |
| 16 | 4,060 | 617 |
| 18 | 41,301 | 1,771 |
| 20 | 510,489 | 6,354 |

The tight graphs become a small share, 1.2% at 20 vertices, though their number keeps growing. They also seem to need
short cycles. From 14 to 20 vertices, every tight cubic graph has a triangle or a 4-cycle. On 22 vertices there are
over seven million cubic graphs, more than I could run, so I only ran the 90,938 of girth at least 5 (no triangle and
no 4-cycle). None of them is tight. The pattern does fail lower down, for one graph of girth 5 on 12 vertices.

These are observations, not theorems. For a graph that isn't tight, the census only says that one pebble fewer than
$\lceil n/2\rceil$ is enough, and the exact number may be smaller still. The counts for minimum degree at least 3 and
for 4-regular graphs are in [`notes/census.md`](notes/census.md).

## Claw-free cubic graphs

A graph is claw-free if no vertex has three neighbours with no edges between them. 2-edge-connected means connected
with no cut-edge.

**Theorem.** Every 2-edge-connected claw-free cubic graph on $n$ vertices has optimal pebbling number at most $n/2$.

By a [structure theorem of Oum](https://arxiv.org/abs/0906.2261), such a graph is $K_4$, or a ring of diamonds (a
diamond is $K_4$ minus an edge), or a smaller cubic multigraph with every vertex replaced by a triangle and some edges
replaced by strings of diamonds. In the last case a perfect matching of the smaller graph, which exists by Petersen's
theorem, pairs up the triangles. Put 3 pebbles on each pair and 2 on each diamond: that makes $n/2$ in total, and with
the right positions every vertex is reached from the pebbles of its own piece.

The full proof is in [`proofs/clawfree.md`](proofs/clawfree.md). Rings of diamonds really do need $n/2$, by a lower
bound in the 2008 paper. In the census all 41 claw-free cubic graphs are tight, even the ten with a cut-edge, which
the theorem doesn't cover.

## What didn't work, and what's open

I first tried an integer program with the solver CP-SAT. That was fine up to 10 vertices but too slow for cubic graphs
on 18: in a random sample of 50, six were still undecided after 30 seconds each. So the cubic census uses an
exhaustive search in C over all placements of $\lceil n/2\rceil-1$ pebbles, with two weight conditions that rule most
of them out early.

Perhaps a proof could start from one of two smaller questions.

- Does every cubic graph of girth at least 5 on $n\ge 14$ vertices manage with $n/2-1$ pebbles? The census says yes up
  to 22.
- Is every claw-free cubic graph tight?

For minimum degree 3 the best bound I found in print is still $\lceil 2n/3\rceil$. The public abstract of a 2025
Caltech student project by P. Mondol, mentored by M. Gherman, reports a proof of the $\lceil n/2\rceil$ bound for
minimum degree at least 5 and improved bounds for 3 and 4, without saying what they are. There is more background in
[`notes/definitions.md`](notes/definitions.md).

## Checking it

```
git clone https://github.com/Suzukiritsu/optimal-pebbling-census
cd optimal-pebbling-census
python3 verify.py results/cubic_n14.tsv.gz --lower
```

This takes a few seconds and needs only Python. `verify.py` was written separately from the search code. For every
graph and every target vertex it finds a list of moves and replays it. With `--lower` it also runs its own exhaustive
search on the tight graphs, and every tight graph in every file has passed that. It does use the same two weight
conditions as the C search, so `python3 verify.py --selftest` compares it with plain brute force on small graphs.

To check all the files, run `python3 verify.py results/*.tsv.gz results/quartic/*.tsv.gz`, about 12 core-minutes.
Adding `--lower` takes hours, mostly for $n=20$. CP-SAT agreed with the C search wherever both gave an answer,
including most of the cubic graphs up to 14 vertices. [`notes/census.md`](notes/census.md) has the exact coverage and
says how to rerun the search.

## How this was done

I did this with Claude Code. It wrote and ran the code, and the mathematics came out of working on it together. For
example, the placement of pebbles in the claw-free proof was Claude Code's suggestion, and it drafted the proof built
on it and on Oum's theorem.
