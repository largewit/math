Supplement to "Trace polynomials and switched point sets: a binary [192,36,64] code family
and four exact minimum distances", Largewit Research, 25 December 2026 (version 1.0).

Run ./verify.sh (C compiler with OpenMP and python3; dreadnaut from nauty 2.7 or later for the Traces step,
which is skipped without it, and for which verify.sh raises the stack limit; about 15 minutes on 16 cores).
It prints the versions of the programs it used.
Expected output: expected-output.txt (from a run in a fresh copy on a second machine).

codes/                 the ten codes of Table 1 as canonical JSON (compact, keys q, n, k, matrix,
                       final newline; digit d over GF(4) means a + b*x with d = a + 2b, x^2 = x + 1),
                       with GAP (.g) and Magma (.m) versions. These are the matrices the agent produced.
walsh_cert.c           Tables 2 and 3 (printed in Appendix A); --all lists every maximizing choice;
                       --untwisted, --untwist-E, --untwist-J give the variants of Section 6
walsh_cert-output.txt  its output with no options (Appendix A)
walsh_cert-all.txt     its output with --all (13,404 maximizing choices)
witness_check.py       rebuilds the words of Table 3 from formula (3.1) and counts their weights
gf64.py, build_family.py   our rebuild of the six trace codes from formula (3.1), and the variants
compare.py             checks that two generator matrices span the same code
aut_maps.py            Remark 3.2: the 378 maps (i,x) -> (sigma(i), t^s x^(2^k)) that preserve C_192
pairs64.c, pairs_check.py   Remark 3.2: weight-64 words through each pair of coordinates
aut_group.py           Remark 3.2: the 63 translations; no block permutation fixing every triple and no
                       transvection of SL(2,8) or SL(3,4) on the triples preserves C_192
w64list.c              lists the 466,455 words of weight 64; verify.sh gives them to Traces (nauty), which
                       finds the 24,192 permutations of the coordinates that preserve this set
quad_family.py         the agent's quadratic family of Section 6 (m = 3, 5, 6)
enum3.c, tomat.py      full enumeration of all 2^k codewords of a binary code
enum_q4.py             full enumeration for the GF(4) code
mkgap.py               writes the GAP and Magma files from the JSON
kim_extract.py         rebuilds the [206,38,62] and [208,38,64] codes of the public repository cited
                       in Table 1 from its file magma/verify_binary_mothers.m (not run by verify.sh)
constructions-agent.txt    the agent's construction notes for the five headline codes
expected-output.txt    the output of verify.sh, with every weight distribution
SHA256SUMS             digests of every other file except expected-output.txt
