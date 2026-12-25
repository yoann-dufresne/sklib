# ab/ — comparing two builds of sklib on varied data

For refactorings that must not cost any time: seven dataset pairs of different sizes and natures,
timed with both builds in alternation, on one thread. (The drivers one level up compare sklib with
other tools; this one compares sklib with itself.)

```bash
bash datasets.sh ~/ab                       # download, build and check the datasets (once)
mkdir -p ~/ab/bin                           # Release builds configured with -DWITH_UNION_BENCH=ON
cp build-main/bin/sskm ~/ab/bin/main.sskm; cp build-main/benchmark/union_bench/union_bench ~/ab/bin/main.union_bench
cp build-new/bin/sskm  ~/ab/bin/new.sskm;  cp build-new/benchmark/union_bench/union_bench  ~/ab/bin/new.union_bench
for d in virus bacteria yeast reads pangenome human worm; do bash ab.sh ~/ab $d 3 > ~/ab/$d.txt; done
python3 ab_table.py main new ~/ab/*.txt
```

One pass of the seven datasets takes about 12 minutes on a 4-core desktop, `worm` being the longest.

## Datasets

Each has a list A, a list B (set operations) and a query file Q, the first bases of B (30 kb for
`virus`, 2 Mb for `human` and `worm`, 3 Mb otherwise). Shared = |A inter B| / |A union B| at k=31.

| Name | A | B | Bases A / B | Shared | What it exercises |
|---|---|---|---|---|---|
| virus | SARS-CoV-2 (NC_045512.2) | A with 1 % substitutions | 30 kb / 30 kb | 58 % | fixed costs |
| bacteria | *E. coli* K-12 (NC_000913.3) | *E. coli* O157:H7 (NC_002695.2) | 4.6 / 5.5 Mb | 39 % | two real strains, few repeats |
| yeast | *S. cerevisiae* (sacCer3) | A with 1 % substitutions | 12.2 / 12.2 Mb | 58 % | the reference case of the first reports |
| reads | Illumina SRR2584863 | Illumina SRR2589044 | 44 / 45 Mb | 49 % | 300,000 raw 150 bp reads each of *E. coli* REL606: ~10x coverage, sequencing errors |
| pangenome | 6 *E. coli* genomes | 6 other *E. coli* genomes | 29 / 30 Mb | 51 % | high redundancy |
| human | human chr21 (hg38) | A with 0.1 % substitutions | 40 / 40 Mb | 94 % | repeats, nearly identical lists |
| worm | *C. elegans* (ce11) | human chr21 | 100 / 40 Mb | ~0 % | largest, almost disjoint, unequal sizes |

Mutations use `mutate.py` with seed 1. `datasets.sha256` pins every file.

## Reading the results

A change of a few percent can come from where the compiler places the code, not from the code itself.
To tell them apart, rebuild both versions with `-DCMAKE_CXX_FLAGS=-falign-functions=64`, then with
`"-falign-functions=32 -falign-loops=32"`, and compare again: a real slowdown shows in all three
builds, a placement effect does not. Example from December 2026, 3 datasets: a rewritten
`merge_LList_column` cost 1 to 2 % at k=63 in every build (real), while k=15 queries were 3 % slower
in the default build only (placement).
