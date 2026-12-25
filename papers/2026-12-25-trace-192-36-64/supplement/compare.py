"""Same code? Stacked rank of two generator matrices with the same column order equals k iff the row spaces agree.
Usage: python3 -I compare.py MINE.json THEIRS.json"""
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_family import rank2
a, b = (json.load(open(p)) for p in sys.argv[1:3])
assert (a['n'], a['k']) == (b['n'], b['k']), 'parameters differ'
ra, rb, rs = rank2(a['matrix']), rank2(b['matrix']), rank2(a['matrix'] + b['matrix'])
print(f"[{a['n']},{a['k']}] rank mine {ra} theirs {rb} stacked {rs}:", 'SAME CODE' if ra == rb == rs == a['k'] else 'DIFFERENT')
