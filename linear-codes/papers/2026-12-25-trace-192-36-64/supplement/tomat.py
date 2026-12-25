import json, sys
d = json.load(open(sys.argv[1]))
assert d["q"] == 2
m = d["matrix"]
assert len(m) == d["k"] and all(len(row) == d["n"] for row in m)
print(d["n"], d["k"])
for row in m:
    print(" ".join(str(int(x)) for x in row))
