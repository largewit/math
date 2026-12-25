"""Section 1, Table 1 footnote: rebuild the [206,38,62] and [208,38,64] codes of K. Kim's repository
(commit 908da9c) as enum3 input. Reads the data in magma/verify_binary_mothers.m; nothing is executed.
Usage: python3 -I kim_extract.py verify_binary_mothers.m M090 out.txt [0-based columns to delete]
  M090 with columns 141 155 deleted gives the [206,38,62] code; M090 alone the [208,38,64] code."""
import re, sys
src, name, out, cols = sys.argv[1], sys.argv[2], sys.argv[3], {int(c) for c in sys.argv[4:]}
pat = re.compile(r'^' + re.escape(name) + r' := LinearCode\(Matrix\(F, (\d+), (\d+), \[([01,]+)\]\)\);$')
for line in open(src):
    m = pat.match(line.strip())
    if m:
        k, n, v = int(m[1]), int(m[2]), [int(x) for x in m[3].split(',')]
        assert len(v) == k * n
        rows = [[v[i * n + j] for j in range(n) if j not in cols] for i in range(k)]
        with open(out, 'w') as w:
            w.write(f"{len(rows[0])} {k}\n" + ''.join(' '.join(map(str, r)) + '\n' for r in rows))
        print(name, 'mother', n, k, '-> written', len(rows[0]), k, 'punctured', sorted(cols))
        break
else:
    sys.exit('not found')
