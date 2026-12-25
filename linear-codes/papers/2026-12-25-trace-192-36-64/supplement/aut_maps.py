"""Remark 3.2: which of the 2,268 maps (i, x) -> (sigma(i), t^s x^(2^k)), x = 0 kept at 0, preserve C_192?
Usage: python3 -I aut_maps.py 2_192_36.json   (our rebuild from build_family.py; its coordinate order)"""
import json, sys, itertools
M = json.load(open(sys.argv[1]))['matrix']; n = len(M[0]); assert n == 192
def toint(r): return sum(b << j for j, b in enumerate(r))
basis = {}
def reduce(v):
    while v:
        p = v.bit_length() - 1
        if p not in basis: return v
        v ^= basis[p]
    return 0
for r in M:
    v = reduce(toint(r))
    assert v; basis[v.bit_length() - 1] = v
def coord(i, j): return 189 + i if j is None else 63 * i + j     # j = log of x, None for x = 0
good = []
for sig in itertools.permutations(range(3)):
    for k in range(6):
        for s in range(63):
            perm = [0] * 192
            for i in range(3):
                perm[coord(i, None)] = coord(sig[i], None)
                for j in range(63): perm[coord(i, j)] = coord(sig[i], (s + j * 2 ** k) % 63)
            ok = all(reduce(sum(r[c] << perm[c] for c in range(192))) == 0 for r in M)
            if ok: good.append((sig, k, s))
print('maps preserving C_192:', len(good))
from collections import Counter
print('by (sigma, k):', sorted(Counter((g[0], g[1]) for g in good).items()))
