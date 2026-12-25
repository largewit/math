# Best Known, Vol. 1: Linear Codes

Largewit Research · December 2026 · [DOI 10.5281/zenodo.25636039](https://doi.org/10.5281/zenodo.25636039)

For 1,886 entries of the tables of best known linear codes at [codetables.de](https://www.codetables.de), this release gives a linear code with a larger minimum distance than the best previously known. 560 of them go up by 2 to 4. Four reach the upper bound in the tables, so their exact value is now known.

AI agents (OpenAI's GPT-6.3 Astra, and GPT-6.2 Sol for some of the first codes) found the codes by writing and running their own search programs. Every minimum distance was then computed by two programs written separately from the agents. Largewit Research is not affiliated with OpenAI.

The fully proven part is [paper 1](../papers/2026-12-25-trace-192-36-64/) ([DOI 10.5281/zenodo.25623121](https://doi.org/10.5281/zenodo.25623121)): a family of binary codes with minimum distance 64, including [192, 36, 64] where the best known was 60, and the four codes whose exact values are now known, with their constructions and proofs.

## The entries

| Field | Entries | Codes | Matrices |
|---|---|---|---|
| GF(2) | 486 | 259 | [codes/GF2](codes/GF2) |
| GF(3) | 634 | 385 | [codes/GF3](codes/GF3) |
| GF(4) | 584 | 316 | [codes/GF4](codes/GF4) |
| GF(5) | 53 | 42 | [codes/GF5](codes/GF5) |
| GF(7) | 20 | 14 | [codes/GF7](codes/GF7) |
| GF(8) | 29 | 24 | [codes/GF8](codes/GF8) |
| GF(9) | 80 | 76 | [codes/GF9](codes/GF9) |
| Total | 1,886 | 1,116 | |

| Gain over the previous lower bound | Entries |
|---|---|
| +1 | 1,326 |
| +2 | 470 |
| +3 | 58 |
| +4 | 32 |

Lengths run from 34 to 256 and dimensions from 6 to 41. The previous lower bounds and the upper bounds were read on codetables.de on December 25, 2026.

Exact values now known: [206, 9, 100], [210, 9, 102] and [213, 9, 104] over GF(2), and [176, 6, 128] over GF(4).

## Files

- [entries.csv](entries.csv): one row per entry: `q`, `n`, `k`, the new lower bound `d`, the previous lower bound, the upper bound, the code it comes from, and how. Most entries come from their code directly. The others follow by standard modifications, applied in the order of the columns: `shorten` s times gives [n−s, k−s, d], `drop_rows` r gives the subcode [n, k−r, d], `puncture` p times gives [n−p, k, d−p], `add_zero_columns` z gives [n+z, k, d], and `add_parity_bit` gives [n+1, k, d+1] for a binary code with odd d. `sent_to_codetables` is the date we sent the entry to the maintainer of the tables, empty if not sent yet.
- [codes.csv](codes.csv): the 1,116 codes.
- [codes/](codes/): each code three times with the same generator matrix: `.json` (`q`, `n`, `k`, `d` and `matrix`, one list per row), `.g` for [GAP](https://www.gap-system.org) and `.m` for [Magma](http://magma.maths.usyd.edu.au).
- [credits.md](credits.md): entries our searches reached where someone else was first, and the sources we checked.
- [SHA256SUMS](SHA256SUMS): the SHA-256 digest of every `.json` file.

Field elements in the matrices:

| Field | An entry means |
|---|---|
| GF(2), GF(3), GF(5), GF(7) | an integer modulo q |
| GF(4) | a polynomial in x written in binary, with x² = x + 1 |
| GF(8) | a polynomial in x written in binary, with x³ = x + 1 |
| GF(9) | a + 3b stands for a + bi, with i² = −1 |

## Checking

Everything except the minimum distances, with Python alone, in a second or two:

```sh
cd check
python3 check_entries.py
```

It reads every code file, confirms its rows are linearly independent, confirms that every entry follows from its code by the modifications listed, compares every entry with the bounds, checks the digests, and ends with `ALL CHECKS PASS`.

Exact minimum distances, by going through every codeword:

```sh
cd check
cc -O3 -march=native -fopenmp -o min_distance min_distance.c
./min_distance ../codes/GF3/120_8_73.json
```

This takes seconds for most codes and hours for the largest. For those, Magma's `MinimumWeight` on the `.m` file gives the same answer faster. GAP with the GUAVA package reads the `.g` files too.

Our own checks: every minimum distance was computed exactly by two separately written programs, and they agree on all 1,116 codes. For most codes one program goes through every codeword and the other uses the Brouwer–Zimmermann method; the ten codes of paper 1 were also enumerated in full by the program in its supplement. The matrices here are the ones these programs checked.

## Earlier sources

Before release every entry was compared with codetables.de and with the public lists of new codes we could find. Entries where someone else was first are not counted; [credits.md](credits.md) lists them and the sources. If you know an earlier source for any entry, write to team@largewit.com and we will credit it in the next version.

## Citation

```bibtex
@misc{LargewitResearch:BestKnown1,
  author = {{Largewit Research}},
  title  = {{Best Known, Vol. 1: Linear Codes}},
  year   = {2026},
  doi    = {10.5281/zenodo.25636039},
  url    = {https://doi.org/10.5281/zenodo.25636039}
}
```

License: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), with credit to Largewit Research.
