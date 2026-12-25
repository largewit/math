#!/usr/bin/env python3
"""Check Best Known, Vol. 1 with Python 3 alone (standard library), in about a minute:

    python3 check_entries.py

1. Every code file in ../codes: q, n, k and d match its name, every entry is a field element, and the k rows are
   linearly independent over GF(q), so the matrix generates an [n, k] code.
2. Every row of ../entries.csv follows from its code by the modifications in its columns, applied in this order:
       shorten s times       [n, k, d] -> [n-s, k-s, d]
       drop r rows           [n, k, d] -> [n, k-r, d]      (a subcode)
       puncture p times      [n, k, d] -> [n-p, k, d-p]    (needs d > p)
       add z zero columns    [n, k, d] -> [n+z, k, d]
       add a parity bit      [n, k, d] -> [n+1, k, d+1]    (binary codes with d odd)
3. Every entry is above the previous lower bound and not above the upper bound, as read on codetables.de on 25 December 2026.
4. Every file listed in ../SHA256SUMS has that SHA-256 digest.

This script does not recompute minimum distances. min_distance.c does that exactly, and Magma or GAP can too; see ../README.md.
"""
import csv, hashlib, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def field(q):
    """Addition and multiplication tables, with elements numbered as in ../README.md."""
    if q in (2, 3, 5, 7):
        return [[(a + b) % q for b in range(q)] for a in range(q)], [[a * b % q for b in range(q)] for a in range(q)]
    if q in (4, 8):
        deg, mod = (2, 0b111) if q == 4 else (3, 0b1011)
        def mul(a, b):
            r = 0
            for i in range(deg):
                if b >> i & 1:
                    r ^= a << i
            for i in range(2 * deg - 2, deg - 1, -1):
                if r >> i & 1:
                    r ^= mod << (i - deg)
            return r
        return [[a ^ b for b in range(q)] for a in range(q)], [[mul(a, b) for b in range(q)] for a in range(q)]
    if q == 9:                                         # a + 3b stands for a + bi, i^2 = -1
        def add(x, y):
            return (x % 3 + y % 3) % 3 + 3 * ((x // 3 + y // 3) % 3)
        def mul(x, y):
            a, b, c, d = x % 3, x // 3, y % 3, y // 3
            return (a * c - b * d) % 3 + 3 * ((a * d + b * c) % 3)
        return [[add(a, b) for b in range(9)] for a in range(9)], [[mul(a, b) for b in range(9)] for a in range(9)]
    raise ValueError(q)


def rank(q, rows):
    if q == 2:
        basis = {}
        for r in rows:
            v = int(''.join(map(str, r)), 2)
            while v:
                h = v.bit_length() - 1
                if h not in basis:
                    basis[h] = v
                    break
                v ^= basis[h]
        return len(basis)
    add, mul = field(q)
    neg = [next(y for y in range(q) if add[x][y] == 0) for x in range(q)]
    inv = [0] + [next(y for y in range(q) if mul[x][y] == 1) for x in range(1, q)]
    m = [list(r) for r in rows]
    r = 0
    for col in range(len(m[0])):
        piv = next((i for i in range(r, len(m)) if m[i][col]), None)
        if piv is None:
            continue
        m[r], m[piv] = m[piv], m[r]
        s = inv[m[r][col]]
        m[r] = [mul[s][x] for x in m[r]]
        for i in range(r + 1, len(m)):
            f = m[i][col]
            if f:
                nf = neg[f]
                m[i] = [add[x][mul[nf][y]] for x, y in zip(m[i], m[r])]
        r += 1
        if r == len(m):
            break
    return r


def main():
    bad = 0
    codes = {}
    for dirpath, _, files in os.walk(os.path.join(ROOT, 'codes')):
        for f in sorted(files):
            if not f.endswith('.json'):
                continue
            p = os.path.join(dirpath, f)
            j = json.load(open(p))
            q, n, k, d, m = j['q'], j['n'], j['k'], j['d'], j['matrix']
            name = re.fullmatch(r'(\d+)_(\d+)_(\d+)\.json', f)
            ok = (name and tuple(map(int, name.groups())) == (n, k, d) and os.path.basename(dirpath) == f'GF{q}'
                  and len(m) == k and all(len(r) == n and all(0 <= x < q for x in r) for r in m) and rank(q, m) == k)
            if not ok:
                bad += 1
                print('BAD CODE FILE', os.path.relpath(p, ROOT))
            codes[os.path.relpath(p, ROOT)] = (q, n, k, d)
    print(f'{len(codes)} code files read, rows independent in all that pass')
    n_ent = 0
    for r in csv.DictReader(open(os.path.join(ROOT, 'entries.csv'))):
        n_ent += 1
        q, n, k, d, lo, up = (int(r[x]) for x in ('q', 'n', 'k', 'd', 'previous_lower_bound', 'upper_bound'))
        s, rr, p, z, par = (int(r[x]) for x in ('shorten', 'drop_rows', 'puncture', 'add_zero_columns', 'add_parity_bit'))
        cq, N, K, D = codes.get(r['code'], (None,) * 4)
        ok = cq == q and min(s, rr, p, z, par) >= 0
        if ok:
            N, K = N - s, K - s                        # shorten
            K -= rr                                    # subcode
            ok = D > p
            N, D = N - p, D - p                        # puncture
            N += z                                     # zero columns
            if par:
                ok = ok and q == 2 and D % 2 == 1
                N, D = N + 1, D + 1                    # parity bit
            ok = ok and K >= 1 and (N, K) == (n, k) and D >= d and lo < d <= up
        if not ok:
            bad += 1
            print('BAD ENTRY', dict(r))
    print(f'{n_ent} entries checked')
    sums = 0
    for line in open(os.path.join(ROOT, 'SHA256SUMS')):
        digest, rel = line.rstrip('\n').split('  ', 1)
        sums += 1
        if hashlib.sha256(open(os.path.join(ROOT, rel), 'rb').read()).hexdigest() != digest:
            bad += 1
            print('BAD DIGEST', rel)
    print(f'{sums} SHA-256 digests checked')
    print('ALL CHECKS PASS' if bad == 0 else f'{bad} PROBLEMS')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
