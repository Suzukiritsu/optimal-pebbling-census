"""Census with CP-SAT: decide for each graph whether ceil(n/2) - 1 pebbles are enough ('below') or not ('tight').
For n >= 9 a graph of radius at most 2 needs no solver, since 4 pebbles on a centre reach everything.
Usage: census_cpsat.py IN.g6 OUT.tsv PART PARTS TIMELIMIT   (resumable)"""
import sys, time, os
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from popt import parse_g6, cpsat_decide, certify, eccentricities

src, out, part, parts, tl = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
done = set()
if os.path.exists(out):
    done = {l.split('\t')[0] for l in open(out)}
fo = open(out, 'a')
for i, g in enumerate(open(src)):
    if i % parts != part:
        continue
    g = g.strip()
    if not g or g in done:
        continue
    n, adj = parse_g6(g); h = -(-n // 2)
    t0 = time.time()
    ecc = eccentricities(adj)
    if n >= 9 and min(ecc) <= 2:
        c = ecc.index(min(ecc)); D = [0] * n; D[c] = 4
        fo.write(f"{g}\tbelow\t4\t{c}:4\tcenter\n"); continue
    st, D, F = cpsat_decide(n, adj, h - 1, time_limit=tl)
    if st == 'SOLVABLE':
        assert certify(n, adj, D, F); verdict, size = 'below', h - 1
    else:
        st2, D2, F2 = cpsat_decide(n, adj, h, time_limit=tl)
        if st2 == 'SOLVABLE':
            assert certify(n, adj, D2, F2)
        verdict = ('tight' if st == 'NONE' else 'undecided') if st2 == 'SOLVABLE' else ('EXCEEDS' if st2 == 'NONE' else 'UNKNOWN')
        size, D = h, D2
    Ds = ','.join(f'{v}:{c}' for v, c in enumerate(D) if c) if D else '-'
    fo.write(f"{g}\t{verdict}\t{size}\t{Ds}\t{time.time()-t0:.2f}\n"); fo.flush()
