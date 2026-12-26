# sklib `main` against `agents/reduit-listes-et-operations`, large real data (2026-12-26)

`main` 0f8badb and e2f3a0b (same `lib` and `app` as 5cc14e3). Intel i3-10110U, 2 cores / 4 threads, 6 GB,
NVMe. Clang 18, Release. Scripts and datasets: [`benchmark/scripts/ab`](../../../scripts/ab/). k/m = 15/7, 31/21,
63/31; `ont` and `hifi` at k=31 only, `genome` without k=63 (time limit).

## Total time of one pass, seconds (`main` / branch)

| Pair | k | 1 thread | 4 threads | Peak memory, MB |
|---|---|---|---|---|
| gut | 15 31 63 | 274.8 / 273.8 (-0.4%) | 150.9 / 150.7 (-0.1%) | 628 / 627 |
| soil | 15 31 63 | 677.5 / 674.1 (-0.5%) | 467.9 / 466.4 (-0.3%) | 1266 / 1266 |
| rnaseq | 15 31 63 | 187.0 / 185.9 (-0.6%) | 103.0 / 102.1 (-0.9%) | 352 / 352 |
| wgs | 15 31 63 | 300.1 / 300.1 (+0.0%) | 164.5 / 163.1 (-0.9%) | 519 / 519 |
| ont | 31 | 291.6 / 289.7 (-0.7%) | 218.3 / 217.6 (-0.3%) | 1346 / 1346 |
| hifi | 31 | 257.0 / 258.5 (+0.6%) | 179.8 / 179.0 (-0.4%) | 1284 / 1284 |
| genome | 15 31 | 342.2 / 338.2 (-1.2%) | 212.7 / 213.0 (+0.1%) | 1321 / 1320 |
| amplicon | 15 31 63 | 115.4 / 114.9 (-0.4%) | 62.3 / 62.3 (-0.1%) | 199 / 199 |

## Change by operation, geometric mean over the pairs (negative: the branch is faster)

One pass each: read a single figure as +-3 %.

| Operation | k=15 | k=31 | k=63 |
|---|---|---|---|
| construct (1 thread) | -0.5% | -1.5% | +1.0% |
| construct (4 threads) | -0.6% | -0.7% | +0.2% |
| query (1 thread) | +0.4% | -2.3% | -0.9% |
| query (4 threads) | +0.1% | -0.3% | -0.7% |
| union (1 thread) | -2.6% | +0.3% | -0.2% |
| union (4 threads) | -1.8% | -0.4% | -0.7% |
| intersection (1 thread) | -0.5% | -2.5% | +1.7% |
| intersection (4 threads) | +0.3% | -1.2% | +0.9% |
| xor (1 thread) | -0.2% | +1.5% | +0.3% |
| xor (4 threads) | -1.0% | +1.4% | +0.5% |
| multi (1 thread) | -2.7% | +0.3% | +0.4% |
| multi (4 threads) | -1.7% | -0.0% | +0.3% |
| count (1 thread) | -2.5% | -3.8% | +3.6% |
| count (4 threads) | -3.6% | -4.5% | -3.3% |

## Cases slower in the first pass, timed again (median change over 4 alternated passes)

`align64` and `align32`: both versions rebuilt with `-falign-functions=64`, then `-falign-functions=32
-falign-loops=32`. `-`: not rebuilt.

| Pair, k, operation | default | align64 | align32 |
|---|---|---|---|
| amplicon, 15, intersection | +3.3% | -1.9% | +0.4% |
| amplicon, 15, intersection-t4 | +2.1% | +0.9% | +0.1% |
| amplicon, 63, intersection | +6.7% | -0.5% | -1.4% |
| genome, 15, xor | +2.7% | +1.2% | +1.2% |
| genome, 15, xor-t4 | +9.2% | +0.3% | -3.1% |
| genome, 31, count | +0.6% | - | - |
| genome, 31, intersection-t4 | +1.2% | - | - |
| genome, 31, xor | +1.0% | - | - |
| genome, 31, xor-t4 | +0.8% | - | - |
| gut, 31, union | -0.4% | - | - |
| gut, 31, union-t4 | +1.1% | - | - |
| gut, 31, xor | +3.4% | +1.9% | +2.8% |
| gut, 31, xor-t4 | +1.3% | - | - |
| gut, 63, union-t4 | -0.0% | - | - |
| gut, 63, xor-t4 | -0.7% | - | - |
| rnaseq, 63, construct | +1.8% | - | - |
| rnaseq, 63, count | +0.9% | - | - |
| soil, 31, query | +6.2% | - | - |
| soil, 31, query-t4 | -0.7% | - | - |
| soil, 63, intersection | +3.6% | -0.4% | -0.6% |
| soil, 63, intersection-t4 | +2.4% | - | - |
| wgs, 15, intersection-t4 | -0.7% | - | - |
| wgs, 31, xor | +0.8% | - | - |
| wgs, 63, count | +1.3% | +1.4% | +1.1% |

`genome` 31 intersection-t4 is taken from `data/genome_t4.txt`: its passes in `confirm.txt` ran during a
compilation.

## Checks

- Instructions run (callgrind), `gut` xor k=31: 29,374,051,887 on `main`, 29,372,953,813 on the branch.
  `wgs` count k=63: 11,641,868,634 and 11,640,767,480. Same counts per function, to 0.01 %: the remaining
  differences of 1 to 3 % on these cases are not work the branch adds.
- Checksums of every output: 266 cases identical between the versions, and between 1 and 4 threads.
