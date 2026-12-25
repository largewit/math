#!/bin/bash
# Repeats every computation in the report: Tables 2 and 3, the rebuild of the trace codes from formula
# (3.1), the variants of Section 6, and full enumeration of all codewords of every code; then the digests.
# Needs: a C compiler with OpenMP, python3; dreadnaut (nauty 2.7 or later) for the Traces step, which is skipped
# without it. About 15 minutes on 16 cores.
set -euo pipefail
cd "$(dirname "$0")"
W=$(mktemp -d)
trap 'rm -rf "$W"' EXIT
echo "== 0. Versions"
echo "   $(uname -sm); $(cc --version | head -1); $(python3 --version 2>&1)"
if command -v dreadnaut > /dev/null; then echo "   nauty $(dpkg-query -W -f='${Version}' nauty 2>/dev/null || echo '(version unknown)')"; fi
cc -O2 -fopenmp walsh_cert.c -o "$W/walsh_cert"
cc -O2 -fopenmp enum3.c -o "$W/enum3"
echo "== 1. Tables 2 and 3: character sums and witnesses (Appendix A)"
"$W/walsh_cert" | tee "$W/cert.txt"
cmp "$W/cert.txt" walsh_cert-output.txt && echo "   same as walsh_cert-output.txt (Appendix A)"
python3 -I -B witness_check.py < "$W/cert.txt"
echo "== 2. All maximizing choices (walsh_cert --all)"
"$W/walsh_cert" --all > "$W/all.txt"
cmp "$W/all.txt" walsh_cert-all.txt && echo "   same as walsh_cert-all.txt"
grep '^all' "$W/all.txt" | awk '{ z = ($7 == "Z=0") ? "Z=0" : "Z!=0"; n[z]++; if (z == "Z=0") e[$5]++ }
  END { printf "   %d with Z = 0 (%d with E=0, %d with E=1), %d with Z != 0\n", n["Z=0"], e["E=0"], e["E=1"], n["Z!=0"];
        printf "   words of weight 64 in C_192: 759 + %d + 63 * %d = %d\n", e["E=0"], e["E=1"], 759 + e["E=0"] + 63 * e["E=1"] }'
echo "== 3. Rebuild from formula (3.1), compare with the stored matrices"
python3 -I -B build_family.py "$W/rebuilt"
for t in 189_33 190_34 191_35 192_36 201_37 206_38; do python3 -I -B compare.py "$W/rebuilt/2_$t.json" "codes/2_${t}_d64.json"; done
echo "   (the stored [189,33] file lists its coordinates in another order; step 7 shows the same weight distribution)"
echo "== 4. Remark 3.2: maps of the coordinates that preserve C_192, pair counts of weight-64 words, automorphism group"
python3 -I -B aut_maps.py "$W/rebuilt/2_192_36.json"
cc -O2 -fopenmp pairs64.c -o "$W/pairs64"
python3 -I -B tomat.py "$W/rebuilt/2_192_36.json" | "$W/pairs64" 64 | python3 -I -B pairs_check.py
python3 -I -B aut_group.py "$W/rebuilt/2_192_36.json"
if command -v dreadnaut > /dev/null; then
  cc -O2 -fopenmp w64list.c -o "$W/w64list"
  python3 -I -B tomat.py "$W/rebuilt/2_192_36.json" | "$W/w64list" 64 > "$W/words.txt"
  N=$(wc -l < "$W/words.txt")
  { echo "At -a -m"; echo "n=$((192 + N)) g"; echo "192:"; sed 's/$/;/' "$W/words.txt"; echo "f=[0:191|192:$((191 + N))]"; echo x; echo q; } > "$W/graph.dre"
  # some builds of dreadnaut stop silently on a graph this size with the usual 8 MB stack
  G=$( (ulimit -s unlimited 2> /dev/null || ulimit -s "$(ulimit -H -s)"; dreadnaut < "$W/graph.dre") | grep -o 'grpsize=[0-9.e]*' || true)
  if [ -z "$G" ]; then echo "   Traces step FAILED: dreadnaut printed no group size (stack limit $(ulimit -H -s) KB)"; exit 1; fi
  echo "   Traces: permutations of the coordinates preserving the $N words of weight 64: ${G#grpsize=}"
else
  echo "   Traces step skipped (dreadnaut from nauty not installed)"
fi
echo "== 5. Section 6: the multipliers replaced by 1"
for m in untwisted untwist-E untwist-J; do
  "$W/walsh_cert" --$m | awk -v m=$m 'NR >= 2 && NR <= 9 { s = s " " $4 } END { print "   " m ": max M_c with Z = 0:" s }'
  python3 -I -B build_family.py "$W/var" --$m > /dev/null
  python3 -I -B tomat.py "$W/var/2_192_36_${m//-/}.json" | "$W/enum3" | sed "s/^/   $m [192,36]: /" | cut -c1-140
done
echo "== 6. Section 6: the agent's quadratic family, m = 3, 5, 6"
for m in 3 5 6; do python3 -I -B quad_family.py $m | "$W/enum3" | sed "s/^/   m=$m: /"; done
echo "== 7. Full enumeration of every code"
python3 -I -B tomat.py "$W/rebuilt/2_189_33.json" | "$W/enum3" | sed 's/^/rebuilt 189: /'
for f in codes/*.json; do
  if python3 -I -B -c 'import json,sys; sys.exit(json.load(open(sys.argv[1]))["q"] != 2)' "$f"; then
    python3 -I -B tomat.py "$f" | "$W/enum3" | sed "s|^|$(basename "$f"): |"
  else
    python3 -I -B enum_q4.py "$f" | sed "s|^|$(basename "$f"): |"
  fi
done
echo "== 8. Digests"
sha256sum -c SHA256SUMS
