"""The agent's quadratic family (Section 6, Claim) with t = 3, as enum3 input: words
(c_i + Tr_m(L_i x) + sum_j Tr_m(b_j x^(1+2^j)) [+ Tr_{m/2}(a_i J x^(1+2^(m/2))) for even m])_{i, x},
i = 0, 1, 2, x in GF(2^m), L = (u, v, u+v); a_i = 1, alpha^4, alpha^12 with alpha = t^9 for m = 6.
Usage: python3 -I quad_family.py m | ./enum3          (m = 3, 5 or 6)"""
import sys
m = int(sys.argv[1])
POLY = {3: 0b1011, 5: 0b100101, 6: 0b1000011}[m]
Q = 1 << m
EXP, LOG = [0] * (2 * Q), [0] * Q
x = 1
for i in range(Q - 1):
    EXP[i] = EXP[i + Q - 1] = x; LOG[x] = i
    x <<= 1
    if x & Q: x ^= POLY
mul = lambda a, b: 0 if a == 0 or b == 0 else EXP[LOG[a] + LOG[b]]
pw = lambda a, e: 1 if e == 0 else 0 if a == 0 else EXP[LOG[a] * e % (Q - 1)]
def tr(y, k):
    s = 0
    for _ in range(k): s ^= y; y = mul(y, y)
    assert s in (0, 1); return s
X = list(range(Q))
def block(i, c, u, v, b, J):
    L = [u, v, u ^ v][i]
    out = []
    for x in X:
        s = c[i] ^ tr(mul(L, x), m)
        for j, bj in enumerate(b, 1): s ^= tr(mul(bj, pw(x, 1 + 2 ** j)), m)
        if m % 2 == 0:
            a = [1, pw(EXP[9], 4), pw(EXP[9], 12)][i]
            s ^= tr(mul(mul(a, J), pw(x, 1 + 2 ** (m // 2))), m // 2)
        out.append(s)
    return out
nb = (m - 1) // 2
def word(c=(0, 0, 0), u=0, v=0, b=None, J=0):
    b = b or [0] * nb
    return sum((block(i, c, u, v, b, J) for i in range(3)), [])
R = [word(c=tuple(int(i == j) for j in range(3))) for i in range(3)]
R += [word(u=1 << e) for e in range(m)] + [word(v=1 << e) for e in range(m)]
R += [word(b=[(1 << e) if j == jj else 0 for jj in range(nb)]) for j in range(nb) for e in range(m)]
if m % 2 == 0:
    g = EXP[(Q - 1) // (2 ** (m // 2) - 1)]            # generates GF(2^(m/2))*
    R += [word(J=pw(g, e)) for e in range(m // 2)]
print(len(R[0]), len(R))
for r in R: print(' '.join(map(str, r)))
