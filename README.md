# sklib - compact sorted k-mer library

sklib stores the set of k-mers of DNA sequences as a compact, sorted list of super-k-mers on disk. With its command-line tool, `sskm`, you can:

* **construct** a list from a FASTA/FASTQ file;
* **query** which k-mers of another sequence are in the list;
* compute **set operations** between two lists (intersection, union, differences), or only their sizes (for Jaccard index or containment).

A list is a *set*: there are no abundance counts, and a k-mer and its reverse complement are the same element.

The method is described in *Binary search and set operations on compacted k-mer lists* (SPIRE 2026, [preprint](https://www.biorxiv.org/content/10.64898/2026.06.29.735436v3), see [Citation](#citation)).

## Install

You need:

* **Clang 16 or newer.** GCC cannot build sklib (the code uses `_BitInt` in C++, which GCC does not support, including GCC 15 and 16).
* CMake 3.22 or newer, make, git.
* zlib and bzip2 development headers.
* A network connection for the first configuration (CLI11, zlib and googletest are downloaded).

On Ubuntu 24.04:

```bash
sudo apt install clang-18 cmake make git zlib1g-dev libbz2-dev
git clone https://github.com/yoann-dufresne/sklib.git
cd sklib
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_C_COMPILER=clang-18 -DCMAKE_CXX_COMPILER=clang++-18
cmake --build build -j4
```

The tool is `build/bin/sskm`. (`build/bin/sskm-produce`, next to it, is a profiling tool you do not need.)

* **Always pass `-DCMAKE_BUILD_TYPE=Release`.** Without it the code is compiled without optimisation and runs several times slower.
* The build targets the CPU of the machine that compiles it (`-march=native`). If you compile on one machine and run on others (cluster, container image), add `-DPORTABLE_BUILD=ON`.
* `-DWITH_TESTS=OFF` skips the tests and the googletest download.

## First example

Run these from the repository root:

```bash
export PATH="$PWD/build/bin:$PATH"

printf '>a\nACGTTGCATGCAAGGCTTACGGATCGATTACGG\n' > a.fa
printf '>b\nACGTTGCATGCAAGGCTTACGGTTTTTTTTTTT\n' > b.fa

sskm construct -k 21 -m 11 -f a.fa -o a.sskm
sskm construct -k 21 -m 11 -f b.fa -o b.sskm

sskm query -l a.sskm ACGTTGCATGCAAGGCTTACG    # prints 1: this 21-mer is in a
sskm query -l a.sskm AAAAAAAAAAAAAAAAAAAAA    # prints 0: this one is not

sskm setop --sizes -a a.sskm -b b.sskm
```

The last command prints the number of distinct k-mers in each set:

```
intersection	2
union	24
diff_ab	11
diff_ba	11
xor	22
A	13
B	13
```

(The single-sequence form of `query` also writes `PRINTING RESULT` to stderr.)

## Using `sskm`

`sskm <command> --help` lists every option.

### Choosing `k` and `m`

* `k` is the k-mer length (at least 2).
* `m` is the minimizer length, `1 <= m <= k`. Around `k/2` is a usual choice.
* Limits: `m <= 128` and `2k - m <= 256`.

### Input files

* FASTA or FASTQ, plain or gzip-compressed, any number of records.
* `A`, `C`, `G`, `T`, upper or lower case. **Other characters are not rejected: each one is silently read as one of the four bases** (`N` becomes `G`). To skip them, split the sequences first:

  ```bash
  awk '{sub(/\r$/,"")} /^>/{if(NR>1)print ""; print; next} {printf "%s",$0} END{print ""}' input.fa |
    sed -E '/^>/!s/[^ACGTacgt]+/\n>split\n/g' > clean.fa
  ```
* Sequences shorter than `k` are ignored.
* Check your paths: **`construct` does not report a missing input file (you get an empty list) nor an output path it cannot write**, and `query -i` on a missing file just prints nothing. All exit with status 0.

### `construct`

```bash
sskm construct -k 31 -m 15 -f genome.fa -o genome.sskm
```

| Option | Default | Description |
|--------|---------|-------------|
| `-k`, `-m` | required | k-mer and minimizer lengths. |
| `-f, --file` | stdin | Input file. |
| `-o, --output` | stdout | Output list. **Always set it**, see below. |
| `-t, --threads` | 8 | Worker threads. The output does not depend on it. |
| `--buckets` | 4096 | Number of parts the list is split into (rounded down to a power of two). More buckets: less memory to build, faster queries. |
| `--max-ram` | - | Target peak memory, e.g. `2G`: buckets are chosen from the data, overriding `--buckets`. Needs `-f`. **Such a list cannot be combined with others in `setop`.** |
| `--tmp-dir` | next to output | Where temporary files go. |
| `--ascii` | off | Readable text output, for inspection only: `query` and `setop` cannot read it. |

Peak memory is bounded by the largest bucket, not by the size of the input. Without `-o` (writing to stdout), the whole list is built in memory as a single bucket, so it cannot be combined with lists written with `-o`.

### `query`

```bash
sskm query -l genome.sskm -i reads.fa -o hits.txt    # a file
sskm query -l genome.sskm ACGTTGCATGCAAGGCTTACGGATCGATTACGG    # one sequence, at least k long
```

| Option | Default | Description |
|--------|---------|-------------|
| `-l, --list` | required | List built by `construct`. `k` and `m` are read from it. |
| `-i, --input` | - | FASTA/FASTQ file to query. Give either this or a sequence. |
| `-o, --output` | stdout | Result file. |
| `-t, --threads` | 8 | Threads for `-i`. The output does not depend on it. |

**Reading the output.** Each line holds comma-separated `1` (present) and `0` (absent), one value per k-mer. A line is *not* a sequence: it covers a run of consecutive k-mers that share a minimizer. Lines follow the input order, but:

* there are no sequence names or boundaries;
* **inside a line, the values may be in reverse order**, so a value cannot be traced back to a position.

What you can rely on is the number of `1` and `0`, per line or in total:

```bash
sskm query -l genome.sskm -i reads.fa |
  tr ',' '\n' | awk '{n++; found+=$1} END {print found "/" n " k-mers found"}'
```

For a result per sequence, query the sequences one at a time.

### `setop`

Both lists, A and B, must be built with the same `k`, `m` and `--buckets`.

```bash
# one operation, written to a new list
sskm setop --op intersection -a A.sskm -b B.sskm -o inter.sskm
# only the number of k-mers, nothing written
sskm setop --op union_size -a A.sskm -b B.sskm
# all the sizes at once (Jaccard index = intersection / union)
sskm setop --sizes -a A.sskm -b B.sskm
# several results in one pass
sskm setop -a A.sskm -b B.sskm --inter-out i.sskm --union-out u.sskm --diff-ba-out only_b.sskm
```

| Operation | `--op` (result list) | `--op` (size only) | Combined-mode output |
|-----------|----------------------|--------------------|----------------------|
| A ∩ B | `intersection` | `intersection_size` | `--inter-out` |
| A ∪ B | `union` | `union_size` | `--union-out` |
| A \ B | `diff` | `diff_size` | `--diff-ab-out` |
| B \ A | swap `-a` and `-b` | swap `-a` and `-b` | `--diff-ba-out` |
| A △ B (in exactly one) | `xor` | `xor_size` | `--xor-out` |

* `--op` and the combined-mode options (`--*-out`, `--sizes`) cannot be mixed. `--op` with a result list needs `-o`.
* A result list is a normal list: you can query it or use it in another `setop`.
* **Never write a result over one of the inputs** (`-o A.sskm`): the input is destroyed and the command fails.
* `-t` sets the number of threads (default 8); results do not depend on it.
* `--no-compact` stores one record per k-mer. The list is several times larger and it is not faster: you should not need it.

### List files

Lists can be copied between machines of the same byte order (x86-64 and ARM64 are both little-endian). A list built with a version older than 0.15.0 is rejected: build it again.

## Using sklib from C++

The library is made of the headers in `lib/include` and one source file. It cannot yet be added to another CMake project with `add_subdirectory` or `FetchContent`; compile it along with your program.

`demo.cpp`:

```cpp
#include <iostream>

#include <algorithms/ParallelQuery.hpp>
#include <algorithms/SetOperations.hpp>
#include <algorithms/SortedSkmerListBuilder.hpp>
#include <algorithms/WidthDispatch.hpp>

using namespace km::sortedlist;

// Same as `sskm construct -k k -m m -f fasta -o out`.
void build(const std::string& fasta, const std::string& out, uint64_t k, uint64_t m) {
    SortedListBuildParams p;
    p.k = k;
    p.m = m;
    p.input_path = fasta;
    p.output_path = out;
    p.has_output_file = true;

    // Integer widths are template parameters, chosen at run time.
    const uint64_t b = quotient_bits_for(p);
    dispatch_width_bytes(select_generation_width_bytes(k, m), [&]<typename gen>() {
        dispatch_width_bytes(select_width_bytes(2 * (2 * k - m) - b), [&]<typename store>() {
            build_sorted_list<gen, store>(p, b);
        });
    });
}

int main() {
    try {
        build("a.fa", "a.sskm", 21, 11);
        build("b.fa", "b.sskm", 21, 11);

        const ListHeaderInfo h = read_list_header("a.sskm");
        dispatch_width_bytes(h.store_width_bytes, [&]<typename store>() {
            auto a = BucketedSkmerListReader<store>::open("a.sskm");
            auto b = BucketedSkmerListReader<store>::open("b.sskm");

            std::cout << "intersection " << intersection_size(a, b) << "\n"
                      << "union " << union_size(a, b) << "\n";
            intersection(a, b, "inter.sskm");

            // Which k-mers of b.fa are in a? Same output as `sskm query -i`.
            const uint64_t gen_w = std::max<uint64_t>(
                select_generation_width_bytes(h.k, h.m), h.store_width_bytes);
            dispatch_width_bytes(gen_w, [&]<typename gen>() {
                sequential_query<gen, store>(a, "b.fa", std::cout);
            });
        });
    } catch (const std::exception& e) {
        std::cerr << e.what() << std::endl;
        return 1;
    }
}
```

Compile and run it from the repository root, after the build above (which fetches `kseqpp`), with the `a.fa` and `b.fa` of the first example:

```bash
clang++-18 -std=c++23 -O3 -march=native -DNDEBUG \
  -Ilib/include -Ithirdparty/kseqpp/include \
  demo.cpp lib/src/algorithms/ColinearChaining.cpp -lz -pthread -o demo
./demo
```

## Tests

```bash
cmake -S . -B build-debug -DCMAKE_BUILD_TYPE=Debug \
      -DCMAKE_C_COMPILER=clang-18 -DCMAKE_CXX_COMPILER=clang++-18
cmake --build build-debug -j4
./build-debug/tests/sklib-tests
./build-debug/tests/sklib-tests --gtest_filter='SetOperations.*'    # a subset
```

## Going further

* [Project wiki](https://github.com/yoann-dufresne/sklib/wiki): concepts, data structure and algorithms. Parts of it are older than this README; where they disagree, trust the README.
* [Benchmarks](benchmark/README.md): how sklib is compared with KMC, sshash, SBWT, CBL, BQF and FMSI, with [all the runs](benchmark/results/runs/README.md). Running them needs `kmc` and `kmc_tools`.

## Citation

If you use sklib, please cite the preprint:

> Dufresne, Y., Andreace, F.: Binary search and set operations on compacted k-mer lists.
> bioRxiv (2026). <https://doi.org/10.64898/2026.06.29.735436>

```bibtex
@article{sklib2026,
  author  = {Dufresne, Yoann and Andreace, Francesco},
  title   = {Binary search and set operations on compacted k-mer lists},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.06.29.735436},
  url     = {https://www.biorxiv.org/content/10.64898/2026.06.29.735436v3},
  note    = {To appear in the proceedings of SPIRE 2026 (LNCS, Springer)}
}
```

A revised version appears in the proceedings of **SPIRE 2026** (LNCS, Springer). That
version carries no appendix: the supplementary material it cites as Sect. A-J is in
[`paper/spire2026-supplementary/`](paper/spire2026-supplementary/), and Sect. J maps every
reported number to the CSV and script that produced it under [`benchmark/`](benchmark/).
