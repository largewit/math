"""Build the [189+t,33+t], [201,37] and [206,38] trace codes from the formula, independently of the agent's code.

Column order: blocks i = 0,1,2 with x = t^j for j = 0..62, then the tail. Rows: one per parameter basis bit.
Usage: python3 -I build_family.py OUTDIR [--untwisted | --untwist-E | --untwist-J]
(the options replace h_i, h_i^4 and omega^i, only h_i, or only h_i^4 by 1; Section 6)
"""
import json, os, sys, hashlib
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf64 import mul, pw, tr, EXP, ALPHA, OMEGA

H = [1, ALPHA, pw(ALPHA, 3)]
H4 = [pw(h, 4) for h in H]
W = [1, OMEGA, pw(OMEGA, 2)]
XS = [EXP[j] for j in range(63)]
GF2_6 = [1 << j for j in range(6)]          # basis of GF(64)
GF8 = [1, ALPHA, pw(ALPHA, 2)]              # basis of GF(8)
GF4 = [1, OMEGA]                            # basis of GF(4)


def block_values(i, c, u, v, B, C, E, J, Z, twist=(1, 1, 1)):
    L = [u, v, u ^ v][i]
    h, h4, w = (H[i] if twist[0] else 1), (H4[i] if twist[1] else 1), (W[i] if twist[2] else 1)
    out = []
    for x in XS:
        a = tr(mul(L, x) ^ mul(B, pw(x, 3)) ^ mul(C, pw(x, 5)) ^ mul(mul(h, E), pw(x, 13)), 6)
        b = tr(mul(mul(h4, J), pw(x, 9)), 3)
        z = tr(mul(mul(w, Z), pw(x, 21)), 2)
        out.append(c[i] ^ a ^ b ^ z)
    return out


def word(p, kind, twist=(1, 1, 1)):
    c = p.get('c', [0, 0, 0]); Z = p.get('Z', 0)
    body = []
    for i in range(3):
        body += block_values(i, c, p.get('u', 0), p.get('v', 0), p.get('B', 0), p.get('C', 0),
                             p.get('E', 0), p.get('J', 0), Z, twist)
    if kind[0] == 't':                       # 189+t: append c_0..c_{t-1}
        return body + c[:int(kind[1:])]
    z = Z & 1; wbit = 1 if Z & OMEGA and Z not in (0, 1) else 0
    if kind == '37':                         # Z = z in GF(2)
        return body + [c[0] ^ z, c[1] ^ z, c[2] ^ z] + [z] * 9
    # kind == '38': Z = z + omega*w
    zz, ww = p['zw']
    a = [zz, ww, zz ^ ww]; par = c[0] ^ c[1] ^ c[2]
    return body + [c[i] ^ a[i] for i in range(3)] + [par, par] + a * 4


def rows(kind, twist=(1, 1, 1)):
    R = []
    t = int(kind[1:]) if kind[0] == 't' else 3
    for i in range(t):
        c = [0, 0, 0]; c[i] = 1
        R.append(word({'c': c}, kind, twist) if kind[0] == 't' else None)
    if kind[0] != 't':
        R = []
        for i in range(3):
            c = [0, 0, 0]; c[i] = 1
            R.append(word({'c': c, 'zw': (0, 0)}, kind, twist))
    for name in ('u', 'v', 'B', 'C', 'E'):
        for e in GF2_6:
            R.append(word({name: e, 'zw': (0, 0)}, kind, twist))
    for e in GF8:
        R.append(word({'J': e, 'zw': (0, 0)}, kind, twist))
    if kind == '37':
        R.append(word({'Z': 1, 'zw': (1, 0)}, kind, twist))
    if kind == '38':
        R.append(word({'Z': 1, 'zw': (1, 0)}, kind, twist))
        R.append(word({'Z': OMEGA, 'zw': (0, 1)}, kind, twist))
    return R


def rank2(M):
    rows_ = [int(''.join(map(str, r)), 2) for r in M]
    rk = 0
    for bit in reversed(range(len(M[0]))):
        piv = next((j for j in range(rk, len(rows_)) if rows_[j] >> bit & 1), None)
        if piv is None:
            continue
        rows_[rk], rows_[piv] = rows_[piv], rows_[rk]
        for j in range(len(rows_)):
            if j != rk and rows_[j] >> bit & 1:
                rows_[j] ^= rows_[rk]
        rk += 1
    return rk


if __name__ == '__main__':
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    modes = {'--untwisted': (0, 0, 0), '--untwist-E': (0, 1, 1), '--untwist-J': (1, 0, 1)}
    flag = next((a for a in sys.argv[2:] if a in modes), None)
    twist = modes.get(flag, (1, 1, 1))
    for kind in ('t0', 't1', 't2', 't3', '37', '38'):
        M = rows(kind, twist)
        n, k = len(M[0]), len(M)
        tag = f"2_{n}_{k}" + ('' if flag is None else '_' + flag[2:].replace('-', ''))
        js = json.dumps({'q': 2, 'n': n, 'k': k, 'matrix': M}, separators=(',', ':')) + '\n'
        open(f"{out}/{tag}.json", 'w').write(js)
        print(tag, 'rank', rank2(M), 'sha256', hashlib.sha256(js.encode()).hexdigest())
