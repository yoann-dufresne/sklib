# ab/ - comparing two builds of sklib on varied data

For refactorings that must not cost any time: dataset pairs of different sizes and natures, timed
with both builds in alternation. (The drivers one level up compare sklib with other tools; this one
compares sklib with itself.) Needs GNU time (`/usr/bin/time`).

```bash
bash datasets.sh ~/ab                       # seven small pairs, 30 kb to 100 Mb (once)
bash datasets_big.sh ~/abbig                # eight large real pairs, about 500 Mb a list (once)
mkdir -p ~/abbig/bin                        # Release builds of the two versions
cp build-main/bin/sskm ~/abbig/bin/main.sskm; cp build-new/bin/sskm ~/abbig/bin/new.sskm
T="1 4" OUT=~/.cache IDX=~/.cache/sklib-idx SUMS=sums.txt \
    bash ab.sh ~/abbig "gut soil rnaseq wgs ont hifi genome amplicon" 3 >> times.txt
python3 ab_table.py main new times.txt
```

`SUMS` records a checksum of every output: lines of the two builds must match. `OUT` and `IDX` go to
a fast disk for the large sets (the default `/dev/shm` is enough for the small ones).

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

## Large real datasets

`datasets_big.sh`: real data only, two different samples per pair, cut at non-ACGT characters.
`BASES` sets the size of a list (default 500,000,000 sequenced bases; `amplicon` is what its runs
hold). Q is the first 20 Mb of B. Only the first mate of paired runs is used, except for `amplicon`.

| Name | Data | A / B | What it exercises |
|---|---|---|---|
| gut | human gut metagenomes, Illumina 150 bp | DRR1005450 / DRR1005452 | many species, uneven abundance |
| soil | soil metagenomes, Illumina 150 bp | DRR1002326 / DRR1002336 | highest diversity, few repeated k-mers |
| rnaseq | human RNA-seq, Illumina 75 bp | ERR188021 / ERR188022 | a few very abundant transcripts |
| wgs | *C. elegans* raw reads, NovaSeq 150 bp | SRR23616483 / SRR23616491 | short raw reads of one genome |
| ont | *D. melanogaster* raw long reads, Nanopore | SRR15107937 / SRR8627921 | long reads, many errors |
| hifi | human HG002 long reads, PacBio HiFi | SRR10382244 / SRR10382245 | long reads, few errors |
| genome | human chr1 and chr2 | hg38 / T2T-CHM13 (hs1) | assemblies, centromeric repeats |
| amplicon | human gut 16S, MiSeq | DRR050737 + DRR050749 / DRR095155 + DRR095156 | extreme redundancy, skewed buckets |

The reads come from ENA (INSDC data, free to reuse), the assemblies from the UCSC genome browser
downloads. `datasets_big.sha256` pins every file at the default size.

### Sizes for a 4-thread, 6 GB machine

500 Mb a list keeps the two indexes of a pair and the result of their union within memory (the
largest index seen is 1.3 GB, human genome at k=31; the largest peak is a query, 1.3 GB), so that
the timings measure the code and not the disk. About 8 GB of datasets, and about 30 GB of indexes
for the three k.

One pass of the eight pairs at 1 and 4 threads, all k, takes about four hours (soil, hifi, ont and
genome: 30 to 40 minutes each, amplicon: under 10), three passes a night. The passes are appended
and can be run pair by pair: under an agent limited to two hours, split the run.

Larger pairs no longer fit, so their set operations would time the disk. They wait for a bigger
machine:

| Pair | Size of a list | Index of a list at k=31 | RAM wanted |
|---|---|---|---|
| HG002, HMP2 gut, Tara ocean reads of [`setop_reads_2026-10`](../../results/runs/setop_reads_2026-10/) | 13.5 to 15.8 Gb | 1.5 to 11.6 GB (measured there) | 64 GB |
| whole runs behind the pairs above | 3 to 5 Gb (HiFi: 25 Gb) | not measured, about 3 to 15 GB | 32 to 64 GB |
| human genome, hg38 and T2T-CHM13 | 3.1 Gb | about 8 GB (estimate) | 32 GB |
| 30x human reads | 90 Gb | over 15 GB (estimate) | 128 GB, and about 400 GB of temporary disk |

## Reading the results

A change of a few percent can come from where the compiler places the code, not from the code itself.
To tell them apart, rebuild both versions with `-DCMAKE_CXX_FLAGS=-falign-functions=64`, then with
`"-falign-functions=32 -falign-loops=32"`, and compare again: a real slowdown shows in all three
builds, a placement effect does not. Comparing the instructions run (`valgrind --tool=callgrind`)
settles it: placement does not change them. Example from December 2026, 3 datasets: a rewritten
`merge_LList_column` cost 1 to 2 % at k=63 in every build (real), while k=15 queries were 3 % slower
in the default build only (placement).
