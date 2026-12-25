"""GF(64) = GF(2)[t]/(t^6 + t + 1); elements are 6-bit integers, bit j = coefficient of t^j."""
MOD = 0b1000011
EXP, LOG = [0] * 126, [0] * 64
x = 1
for i in range(63):
    EXP[i] = EXP[i + 63] = x
    LOG[x] = i
    x <<= 1
    if x & 0b1000000:
        x ^= MOD
assert len(set(EXP[:63])) == 63


def mul(a, b):
    return 0 if a == 0 or b == 0 else EXP[LOG[a] + LOG[b]]


def pw(a, e):
    if e == 0:
        return 1
    return 0 if a == 0 else EXP[(LOG[a] * e) % 63]


def tr(y, m):
    """Absolute trace of GF(2^m) for y in the subfield GF(2^m) of GF(64); returns 0 or 1."""
    s, z = 0, y
    for _ in range(m):
        s ^= z
        z = mul(z, z)
    assert s in (0, 1), (y, m, s)
    return s


THETA = 2
ALPHA = pw(THETA, 9)    # order 7, generates GF(8)*
OMEGA = pw(THETA, 21)   # order 3, generates GF(4)*
