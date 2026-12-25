"""Remark 3.2: symmetries of C_192 beyond the 378 maps of aut_maps.py.  Usage: python3 -I aut_group.py 2_192_36.json
(our rebuild from build_family.py: block i, x = t^j at 63i + j, x = 0 of block i at 189 + i).
Triple x = {(0,x), (1,t^54 x), (2,t^36 x)}.  A map (pi, g), with pi a permutation of the blocks and g a permutation
of GF(64), sends the point of triple x in block i to the point of triple g(x) in block pi(i).  Checks:
  1. the 63 translations g(x) = x + a (pi = identity), i.e. (i, y) -> (i, y + t^e_i a), e = (0, 54, 36);
  2. the 5 maps that fix every triple and permute the blocks (g = identity, pi != identity);
  3. a transvection of SL(2,8) and one of SL(3,4) (GF(64) as a space over GF(8) and over GF(4)), each with all
     6 permutations pi of the blocks."""
import json, os, sys, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf64 import EXP, LOG, mul, pw
M = json.load(open(sys.argv[1]))['matrix']; assert len(M[0]) == 192
basis = {}
def reduce(v):
    while v:
        p = v.bit_length() - 1
        if p not in basis: return v
        v ^= basis[p]
    return 0
for r in M:
    v = reduce(sum(b << j for j, b in enumerate(r))); assert v; basis[v.bit_length() - 1] = v
E = (0, 54, 36)
def tmul(y, e): return 0 if y == 0 else EXP[(LOG[y] + e) % 63]
def coord(i, y): return 189 + i if y == 0 else 63 * i + LOG[y]
def perm_of(pi, g):
    perm = [None] * 192
    for i in range(3):
        for y in range(64):
            perm[coord(i, y)] = coord(pi[i], tmul(g[tmul(y, -E[i])], E[pi[i]]))
    assert sorted(perm) == list(range(192))
    return perm
def preserves(perm): return all(reduce(sum(r[c] << perm[c] for c in range(192))) == 0 for r in M)
ident = tuple(range(3)); field = list(range(64))
def tr(z, m):   # trace from GF(64) to its subfield of index m: sum of z^(q^j), j < m, q = 2^(6/m)
    q, s, w = 2 ** (6 // m), 0, z
    for _ in range(m): s ^= w; w = pw(w, q)
    return s
transl = [perm_of(ident, [x ^ a for x in field]) for a in range(1, 64)]
print('1. translations preserving C_192:', sum(map(preserves, transl)), 'of 63')
ker = [p for p in itertools.permutations(range(3)) if p != ident]
print('2. block permutations fixing every triple that preserve C_192:', sum(preserves(perm_of(p, field)) for p in ker), 'of 5')
alpha = pw(2, 9)                                   # in GF(8), trace to GF(8) is 0
v4 = next(v for v in range(2, 64) if tr(v, 3) == 0)  # a nonzero element of trace 0 to GF(4)
t8 = [x ^ mul(tr(x, 2), alpha) for x in field]     # x + Tr_{64/8}(x) alpha
t4 = [x ^ mul(tr(x, 3), v4) for x in field]        # x + Tr_{64/4}(x) v4
for name, g in (('SL(2,8)', t8), ('SL(3,4)', t4)):
    assert sorted(g) == field and g[0] == 0 and g != field
    ok = [p for p in itertools.permutations(range(3)) if preserves(perm_of(p, g))]
    print(f'3. transvection of {name} on the triples, with the 6 block permutations: {len(ok)} preserve C_192')
