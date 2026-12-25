"""Write GAP and Magma files for a binary code given as canonical JSON. Usage: python3 -I mkgap.py FILE.json ..."""
import json, sys, hashlib
for path in sys.argv[1:]:
    raw = open(path, 'rb').read(); d = json.loads(raw)
    assert d['q'] == 2
    n, k, dig = d['n'], d['k'], [x for row in d['matrix'] for x in row]
    dd = path.rsplit('_d', 1)[1].split('.')[0]
    head = f"[{n},{k},{dd}] over GF(2) - Largewit Research, 24 Dec 2026"
    sha = hashlib.sha256(raw).hexdigest()
    rows = ",\n".join("[" + ",".join(map(str, r)) + "]" for r in d['matrix'])
    open(path[:-5] + '.g', 'w').write(f"# {head}\n# SHA-256 of source JSON: {sha}\nF := GF(2);; el := [0,1]*Z(2)^0;;\nM := List([\n{rows}\n], v -> List(v, d -> el[d+1]));;\nLoadPackage(\"guava\");; C := GeneratorMatCode(M, F);;\nPrint(WordLength(C), \" \", Dimension(C), \" \", MinimumDistance(C), \"\\n\");\n")
    open(path[:-5] + '.m', 'w').write(f"// {head}\n// SHA-256 of source JSON: {sha}\nF := GF(2);\nel := [F!0, F!1];\ndig := [{','.join(map(str, dig))}];   // {k} rows of {n}, row-major, digits 0..1\nM := Matrix(F, {k}, {n}, [el[d+1] : d in dig]);\nC := LinearCode(M);\nLength(C), Dimension(C), MinimumWeight(C);\n")
