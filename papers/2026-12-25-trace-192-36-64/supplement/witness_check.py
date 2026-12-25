"""Rebuild, from formula (3.1), the length-192 word of every witness printed by walsh_cert and count
its weight, which must be 96 - max/2. Independent of walsh_cert.c (it uses gf64.py and build_family.py).
Usage: ./walsh_cert | python3 -I witness_check.py"""
import os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf64 import EXP
from build_family import block_values

bad = n = 0
for line in sys.stdin:
    m = re.match(r'(Z=0 |Z!=0) c=(\d) max (-?\d+) weight (\d+): (.*)$', line)
    if not m:
        continue
    c = [int(m[2]) >> i & 1 for i in range(3)]
    p = {k: int(v) if v in ('0', '1') else EXP[int(v[2:]) % 63] for k, v in (kv.split('=') for kv in m[5].split())}
    word = []
    for i in range(3):
        word += [c[i]] + block_values(i, c, p['u'], p['v'], p['B'], p['C'], p['E'], p['J'], p['Z'])
    w, want = sum(word), 96 - int(m[3]) // 2
    n += 1; bad += w != want or want != int(m[4])
    print(f"{m[1]} c={m[2]}: rebuilt word of length {len(word)} has weight {w} (expected {want})", 'OK' if w == want else 'WRONG')
print(f"{n} witnesses, {bad} wrong")
sys.exit(1 if bad or n != 16 else 0)
