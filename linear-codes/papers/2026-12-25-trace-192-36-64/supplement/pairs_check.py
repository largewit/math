"""Remark 3.2: in our rebuilt C_192 (coordinates: block i, x = t^j at 63i + j; x = 0 of block i at 189 + i),
the number of weight-64 words through two coordinates is 52,061 in the same block, 51,093 inside one of the
64 triples {(0,x), (1,t^54 x), (2,t^36 x)}, and 50,901 otherwise.  Usage: ./pairs64 64 < c192.txt | python3 -I pairs_check.py"""
import sys
L = sys.stdin.read().split('\n'); n, cnt = map(int, L[0].split()); N = [list(map(int, l.split())) for l in L[1:1 + n]]
idx = lambda i, j: 189 + i if j is None else 63 * i + j % 63
tri = {}
for j in list(range(63)) + [None]:
    t = [idx(0, j), idx(1, None if j is None else j + 54), idx(2, None if j is None else j + 36)]
    for a in t: tri[a] = tuple(t)
block = lambda p: p // 63 if p < 189 else p - 189
bad = 0
for p in range(n):
    for q in range(n):
        if p == q: continue
        want = 52061 if block(p) == block(q) else 51093 if tri[p] == tri[q] else 50901
        bad += N[p][q] != want
print(f"{cnt} words of weight 64; values {sorted(set(N[p][q] for p in range(n) for q in range(n) if p != q))}; pairs not as stated: {bad}")
sys.exit(1 if bad else 0)
