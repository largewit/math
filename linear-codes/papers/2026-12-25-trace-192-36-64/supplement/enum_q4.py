"""Enumerate all codewords of a GF(4) code given as canonical JSON (digit a + 2b = a + b*x, x^2 = x + 1).
Usage: python3 -I enum_q4.py FILE.json"""
import json, sys, itertools
from collections import Counter
MUL = [[0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2]]
d = json.load(open(sys.argv[1])); assert d['q'] == 4
G = d['matrix']; n, k = d['n'], d['k']
cnt = Counter()
for m in itertools.product(range(4), repeat=k):
    w = [0] * n
    for mi, row in zip(m, G):
        if mi:
            w = [a ^ MUL[mi][b] for a, b in zip(w, row)]
    cnt[sum(1 for a in w if a)] += 1
dmin = min(x for x in cnt if x)
print(f"n={n} k={k} total={sum(cnt.values())} d={dmin}")
print("dist " + " ".join(f"{w}:{c}" for w, c in sorted(cnt.items()) if w))
