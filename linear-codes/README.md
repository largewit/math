# Linear codes

New records for the tables of best known linear codes at [codetables.de](https://www.codetables.de), with the codes and programs that check them.

## Best Known, Vol. 1

December 2026 · [Folder](best-known-vol-1/) · [Zenodo, DOI 10.5281/zenodo.25636039](https://doi.org/10.5281/zenodo.25636039) · [Article](https://largewit.com/research/best-known-linear-codes)

For **1,886 entries** of the tables, a linear code with a larger minimum distance than the best previously known, over GF(2), GF(3), GF(4), GF(5), GF(7), GF(8) and GF(9). 560 entries go up by 2 to 4, and four reach the upper bound, so their exact value is now known. All 1,116 codes are given as generator matrices, with a list of the entries each one gives and a script that checks the list in a second or two. AI agents found the codes; two separately written programs computed every minimum distance. See [best-known-vol-1/README.md](best-known-vol-1/README.md).

The ten records below, from paper 1, are the part with full proofs.

## Paper 1: a binary [192,36,64] code family and four exact minimum distances

25 December 2026 · [Paper (PDF)](papers/2026-12-25-trace-192-36-64/Largewit-Research-trace-192-36-64-v1.0.pdf) · [Zenodo, DOI 10.5281/zenodo.25623121](https://doi.org/10.5281/zenodo.25623121)

| Code | Field | Previous best | New |
|---|---|---|---|
| [189,33] | GF(2) | 60 (2001) | **64** |
| [190,34] | GF(2) | 60 (2001) | **64** |
| [191,35] | GF(2) | 60 (2001) | **64** |
| [192,36] | GF(2) | 60 (2001) | **64** |
| [201,37] | GF(2) | 60 (2001) | **64** |
| [206,38] | GF(2) | 61 (2001) | **64** |
| [206,9] | GF(2) | 99 (2001) | **100**, exact |
| [210,9] | GF(2) | 101 (2001) | **102**, exact |
| [213,9] | GF(2) | 103 (2001) | **104**, exact |
| [176,6] | GF(4) | 127 (2009) | **128**, exact |

*Previous best* is the lower bound in the tables at [codetables.de](http://www.codetables.de) on 25 December 2026, with the year of that entry. *Exact* means the new code meets the upper bound in the tables, so the largest minimum distance for that length and dimension is now known. At [206,38], a [206,38,62] code posted by K. Kim on 14 December 2026 is not yet in the tables; ours improves on it by 2. The previous [176,6] entry, with distance 127, came from a [177,6,128] code found by A. Kohnert.

The six codes of minimum distance 64 come from one formula: trace polynomials over GF(64) on three blocks of 64 coordinates, with block-dependent multipliers on some of the terms. Their minimum distance follows from a finite computation of Walsh sums that takes a few seconds. The three binary codes of dimension 9 come from one switched point set.

### Check it yourself

```
cd linear-codes/papers/2026-12-25-trace-192-36-64/supplement
./verify.sh
```

It needs a C compiler with OpenMP and python3, and dreadnaut from nauty for one optional step; about 15 minutes on 16 cores. It rebuilds the codes from the formula in the paper, repeats the computations behind the proofs, enumerates every codeword of every code and checks the file digests. Its output should match `expected-output.txt`. The generator matrices are in `supplement/codes/` as JSON, GAP and Magma files.

### How the results were found and checked

The constructions were found by an AI research agent. Every minimum distance was recomputed by full enumeration of all codewords with programs written separately from the agent and confirmed by two separate distance checkers; GAP/GUAVA also confirms the [192,36,64] code and the four exact ones. The paper has not been reviewed by a person. Its Section 9 describes the AI use.

### Cite

Largewit Research, *Trace polynomials and switched point sets: a binary [192,36,64] code family and four exact minimum distances*, technical report, version 1.0, 25 December 2026. https://doi.org/10.5281/zenodo.25623121

```bibtex
@techreport{largewit2026trace,
  author      = {{Largewit Research}},
  title       = {Trace polynomials and switched point sets: a binary [192,36,64] code family and four exact minimum distances},
  institution = {Largewit Research},
  type        = {Technical report, version 1.0},
  year        = {2026},
  month       = dec,
  doi         = {10.5281/zenodo.25623121},
  url         = {https://doi.org/10.5281/zenodo.25623121}
}
```

### Contact and corrections

team@largewit.com. Corrections are published as new versions, here and on Zenodo.

### License

[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/): you may share and adapt everything here, with credit to Largewit Research.
