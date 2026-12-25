#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <deque>
#include <exception>
#include <iostream>
#include <fstream>
#include <map>
#include <mutex>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include <io/Skmer.hpp>
#include <algorithms/Parallel.hpp>
#include <algorithms/VirtualSkmer.hpp>

// Set operations (intersection, union, difference) over two sorted super-k-mer lists.
//
// The atomic element of an operation is a *k-mer*, stored as (column, interleaved value) where the
// column is the minimizer's position inside the k-mer (0 .. k-m). Each k-mer has exactly one column,
// so the columns partition the k-mer space and every set operation decomposes per column:
//
//     op(A, B) = ⊎_bucket ⊎_column  merge2( A's k-mers at column c , B's k-mers at column c )
//
// Within a bucket the records valid at a column are sorted by SkmerManipulator::kmer_compare on that
// column — the very invariant the per-column dichotomic query (search_kmers_in_span) already relies
// on. So a two-cursor merge driven by the same kmer_compare is correct by that same invariant, and a
// single pass yields all three relations (A∩B, A\B, B\A). The variants that only need a count never
// materialize anything.
//
// Both lists must have been built with identical k, m and bucket layout (check_compatible): then
// bucket i of A and bucket i of B cover the same φ-minimizer range and store records at the same
// (quotiented) width, so records compare directly. This always holds for default-bucketed lists
// built with the same parameters.

namespace km {
namespace sortedlist {

// --- optional env-gated phase timing for the mono-thread set-op profile -------------------------
// Attributes WALL time (including memory/I-O stalls, which perf's instruction sampling misses) to the
// four per-bucket phases: read / merge+collect / recompact / write. Enabled only when the env var
// SKLIB_UNION_PHASE_TIMING is set to a non-empty, non-"0" value AND nthreads==1 (the profiling mode);
// the gate is a single cached read so the timed path pays nothing when it is off. Meaningful only at
// -t1: the accumulators are plain doubles written from the inline (single-thread) bucket loop.
namespace detail {
inline bool setop_phase_timing_enabled() {
    static const bool on = [] {
        const char* e = std::getenv("SKLIB_UNION_PHASE_TIMING");
        return e && e[0] && !(e[0] == '0' && e[1] == '\0');
    }();
    return on;
}
struct SetopPhaseTimers {
    double read {0}, merge {0}, recompact {0}, write {0};
    using clock = std::chrono::steady_clock;
    static double secs(clock::time_point a, clock::time_point b) {
        return std::chrono::duration<double>(b - a).count();
    }
    void report(const char* tag) const {
        const double tot {read + merge + recompact + write};
        const double d {tot > 0 ? tot : 1.0};
        std::cerr << "[setop-phase " << tag << "] total=" << tot << "s"
                  << "  read=" << read << "s (" << 100.0 * read / d << "%)"
                  << "  merge+collect=" << merge << "s (" << 100.0 * merge / d << "%)"
                  << "  recompact=" << recompact << "s (" << 100.0 * recompact / d << "%)"
                  << "  write=" << write << "s (" << 100.0 * write / d << "%)\n";
    }
};
} // namespace detail

// Cardinalities of the three disjoint relations, computed in one merge pass.
struct SetSizes {
    uint64_t inter {0};   // |A ∩ B|
    uint64_t only_a {0};  // |A \ B|
    uint64_t only_b {0};  // |B \ A|
    uint64_t uni() const { return inter + only_a + only_b; }      // |A ∪ B|
    uint64_t sym_diff() const { return only_a + only_b; }         // |A △ B| = |A∪B| - |A∩B|
    SetSizes operator+(const SetSizes& o) const { return {inter + o.inter, only_a + o.only_a, only_b + o.only_b}; }
};

// XOR/diff fast-path: a record present byte-identically in BOTH A and B contributes only k-mers that
// are in both lists (the intersection) — which symmetric_difference and difference discard. Such record
// PAIRS can therefore be dropped before the column merge without changing the only_a/only_b emissions
// (so the materialized result and every count stay byte-identical). Both bucket payloads are globally
// sorted by Skmer::operator< (== m_pair order), so a two-cursor walk locates the equal-m_pair runs;
// within each (almost always length-1) run we match byte-identical records (operator==, which also
// compares the prefix/suffix sizes) 1:1. Marks dropA[i]/dropB[j]=1 for the matched pairs; returns the
// number of pairs dropped (0 ⇒ caller can pass nullptr and skip the indirection). O(nA+nB), one
// sequential pass over each already-cache-warm bucket.
// `cmp`/`ncols`/`dropped_kmers` (optional, together): when given, add each matched A-record's k-mer
// count (its valid columns, all in the intersection) into *dropped_kmers — so a counting caller
// (set_sizes) can drop the pair yet keep |A∩B| exact by adding these back. Counted off A only (the pair
// is identical), inline at the match, so it is O(dropped) not O(records). Materialize callers pass none.
template<typename store, typename View>
inline size_t mark_identical_records(const View& A, size_t nA,
                                     const View& B, size_t nB,
                                     std::vector<char>& dropA, std::vector<char>& dropB,
                                     const km::SkmerManipulator<store>* cmp = nullptr,
                                     uint64_t ncols = 0, uint64_t* dropped_kmers = nullptr) {
    dropA.assign(nA, 0);
    dropB.assign(nB, 0);
    size_t i {0}, j {0}, dropped {0};
    while (i < nA && j < nB) {
        if (A.pair_at(i) < B.pair_at(j)) { ++i; continue; }
        if (B.pair_at(j) < A.pair_at(i)) { ++j; continue; }
        // Equal m_pair on both sides — gather the (tiny) run on each side and match byte-identical records.
        const auto mp {A.pair_at(i)};
        size_t i2 {i}; while (i2 < nA && A.pair_at(i2) == mp) ++i2;
        size_t j2 {j}; while (j2 < nB && B.pair_at(j2) == mp) ++j2;
        for (size_t a {i}; a < i2; ++a)
            for (size_t b {j}; b < j2; ++b)
                if (!dropB[b] && A.pair_at(a) == B.pair_at(b) &&
                    A.pref(a) == B.pref(b) && A.suff(a) == B.suff(b)) {
                    dropA[a] = 1; dropB[b] = 1; ++dropped;
                    if (dropped_kmers) {
                        const auto [s, e] {cmp->valid_kmer_bounds_of(A.pref(a), A.suff(a))};
                        if (e >= s) { const uint64_t hi {e < ncols ? e : ncols - 1}; *dropped_kmers += hi - s + 1; }
                    }
                    break;
                }
        i = i2; j = j2;
    }
    return dropped;
}

// Per-column two-cursor merge of two sorted spans. Works on any contiguous skmer range — an in-RAM
// SortedVirtualSkmerList (get_list().data()) or a lazily-loaded bucket — so the library and tests
// share one implementation. `sink` receives each emitted k-mer as (record, column) via only_a /
// only_b / both, in column-major order with ascending k-mer order within each column (identical to
// the previous set_next_valid implementation, so every sink sees the exact same call sequence).
template<typename store, typename View, typename Sink>
inline void merge_columns(const km::SkmerManipulator<store>& cmp,
                          const View& A, size_t nA,
                          const View& B, size_t nB,
                          Sink& sink,
                          const char* dropA = nullptr, const char* dropB = nullptr) {
    const uint64_t k_minus_m {cmp.k - cmp.m};
    const uint64_t ncols {k_minus_m + 1};
    // Reused across buckets/calls (set-ops are sequential) to avoid re-allocating the index arrays.
    // dropA/dropB (optional): exclude the xor/diff identical-record pairs from the CSR (see
    // mark_identical_records); nullptr keeps every record (union/intersection, unchanged). Dispatch on
    // nullness ONCE per bucket to the compile-time-specialized CSR builder, so the no-drop case keeps the
    // original codegen (the 2-cursor merge below is untouched either way).
    thread_local std::vector<uint32_t> idxA, offA, idxB, offB;
    if (dropA) build_column_csr<true>(cmp, A, nA, ncols, idxA, offA, dropA);
    else       build_column_csr<false>(cmp, A, nA, ncols, idxA, offA);
    if (dropB) build_column_csr<true>(cmp, B, nB, ncols, idxB, offB, dropB);
    else       build_column_csr<false>(cmp, B, nB, ncols, idxB, offB);
    // Wide stores (__uint128 / kuint256 pair) make the per-comparison _BitInt ALU the merge's cost:
    // kmer_compare masks BOTH operands every call and compares with `<` then `>`. For sizeof(store) >=
    // WIDE_MERGE_MIN_STORE_BYTES the inner loop caches each cursor's masked k-mer (mask once per advance,
    // not twice per compare) and uses a single 3-way compare (pair::compare3). Narrow stores keep the
    // original loop verbatim — its codegen is already at the floor (SETOPS_BOTTLENECKS C1, UNION #6), so
    // touching it risks a regression. Output is byte-identical at every width: same emission order (the
    // tail loops are shared) and same compare semantics (compare3 == sign(kmer_compare), masked_kmer ==
    // kmer_compare's masked operand). The gate is a compile-time constant tuned by the benchmark.
    constexpr size_t WIDE_MERGE_MIN_STORE_BYTES {16};
    for (uint64_t c {0}; c <= k_minus_m; ++c) {
        const uint32_t* ra {idxA.data() + offA[c]}; size_t na {offA[c + 1] - offA[c]};
        const uint32_t* rb {idxB.data() + offB[c]}; size_t nb {offB[c + 1] - offB[c]};
        size_t ia {0}, ib {0};
        if constexpr (sizeof(store) >= WIDE_MERGE_MIN_STORE_BYTES) {
            if (na && nb) {
                auto ka {cmp.masked_kmer_of(A.pair_at(ra[ia]), c)};   // re-masked only when ia advances
                auto kb {cmp.masked_kmer_of(B.pair_at(rb[ib]), c)};   // re-masked only when ib advances
                while (true) {
                    const int r {ka.compare3(kb)};
                    if (r < 0)      { sink.only_a(A.at(ra[ia]), c); if (++ia >= na) break; ka = cmp.masked_kmer_of(A.pair_at(ra[ia]), c); }
                    else if (r > 0) { sink.only_b(B.at(rb[ib]), c); if (++ib >= nb) break; kb = cmp.masked_kmer_of(B.pair_at(rb[ib]), c); }
                    else {
                        sink.both(A.at(ra[ia]), c);
                        const bool a_end {++ia >= na};         // advance BOTH (no short-circuit)
                        const bool b_end {++ib >= nb};
                        if (a_end || b_end) break;
                        ka = cmp.masked_kmer_of(A.pair_at(ra[ia]), c);
                        kb = cmp.masked_kmer_of(B.pair_at(rb[ib]), c);
                    }
                }
            }
        } else {
            while (ia < na && ib < nb) {
                const int r {cmp.kmer_compare_of(A.pair_at(ra[ia]), B.pair_at(rb[ib]), c)};
                if (r < 0)      { sink.only_a(A.at(ra[ia]), c); ++ia; }
                else if (r > 0) { sink.only_b(B.at(rb[ib]), c); ++ib; }
                else            { sink.both  (A.at(ra[ia]), c); ++ia; ++ib; }
            }
        }
        for (; ia < na; ++ia) sink.only_a(A.at(ra[ia]), c);
        for (; ib < nb; ++ib) sink.only_b(B.at(rb[ib]), c);
    }
}

// Sink that only counts — backs the *_size variants (no allocation, nothing materialized).
template<typename store>
struct CountSink {
    uint64_t n_inter {0}, n_only_a {0}, n_only_b {0};
    void only_a(const km::Skmer<store>&, uint64_t) { ++n_only_a; }
    void only_b(const km::Skmer<store>&, uint64_t) { ++n_only_b; }
    void both  (const km::Skmer<store>&, uint64_t) { ++n_inter; }
};

// The k-mers one worker keeps for one output relation in the current bucket, and their re-compaction.
// Each kept k-mer is a single-k-mer skmer; `col_count` counts them per column. merge_columns visits
// columns in order, k-mers ascending within each, so the prefix sum of `col_count` gives the
// contiguous per-column blocks of `kmers` -- handed to the re-compaction so it can skip
// re-discovering the column layout (see generate_sorted_list_from_enumeration's col_offsets).
//
// Every output relation has its OWN recompactor: generate_sorted_list_from_enumeration reuses internal
// scratch, and re-compacting another relation's enumeration in between perturbs the next result for
// wide/many-column records. A dedicated one sees the same bucket-ordered sequence whether the relation
// is produced alone (materialize_setop) or with others (multi_setop), so the files are byte-identical.
template<typename store>
struct RelationBuffer {
    std::vector<km::Skmer<store>> kmers;
    std::vector<uint64_t> col_count, col_offsets;
    SortedVirtualSkmerList<store> compactor;

    RelationBuffer(uint64_t k, uint64_t m, uint64_t b) : col_count(k - m + 1), compactor(k, m, b) {}

    void clear() {
        kmers.clear();
        std::fill(col_count.begin(), col_count.end(), 0);
    }
    void push(const km::Skmer<store>& s, uint64_t c) { kmers.push_back(s); ++col_count[c]; }

    // The bucket's records, moved out: the writer must own them (it may hold them until earlier
    // buckets drain, past this worker's next bucket), and everything here is refilled on that bucket.
    std::vector<km::Skmer<store>> take_payload(bool no_compact) {
        if (kmers.empty()) return {};
        if (no_compact) {
            // Sort the single-k-mer skmers by skmer order (Skmer::operator< on m_pair) and write
            // them as-is -- no super-k-mer assembly. Same k-mer set, more records.
            std::sort(kmers.begin(), kmers.end());
            return std::move(kmers);
        }
        col_offsets.assign(1, 0);
        for (const uint64_t n : col_count) col_offsets.push_back(col_offsets.back() + n);
        compactor.generate_sorted_list_from_enumeration(kmers, /*greedy_chain*/ true, &col_offsets);
        return compactor.take_list();
    }
};

// Sink that materializes the selected relation(s) into one output: each kept k-mer becomes a
// single-k-mer skmer (get_skmer_of_kmer). The manipulator is held by non-const reference because
// get_skmer_of_kmer is non-const.
template<typename store>
struct CollectSink {
    km::SkmerManipulator<store>& manip;
    RelationBuffer<store>& out;
    bool keep_inter, keep_only_a, keep_only_b;
    void only_a(const km::Skmer<store>& r, uint64_t c) { if (keep_only_a) out.push(manip.get_skmer_of_kmer(r, c), c); }
    void only_b(const km::Skmer<store>& r, uint64_t c) { if (keep_only_b) out.push(manip.get_skmer_of_kmer(r, c), c); }
    void both  (const km::Skmer<store>& r, uint64_t c) { if (keep_inter)  out.push(manip.get_skmer_of_kmer(r, c), c); }
};

// Per-worker split payload buffers (VSKMER_6: `n` pairs then `n` size byte-pairs). Kept as two
// vectors so the merge can walk pairs only and the column CSR sizes only.
template<typename store>
struct BucketBuffers {
    std::vector<typename km::Skmer<store>::pair> pairs;
    std::vector<uint8_t> sizes;
    size_t size() const { return pairs.size(); }
    SkmerSpan<store> span() const {
        return SkmerSpan<store>{pairs.data(), sizes.data(), static_cast<int64_t>(pairs.size())};
    }
};

// One worker's private reading and merging state over a pair of lists. This is the thread-safe
// alternative to load_bucket(b)/release_bucket(b) for the parallel set ops: each worker owns its own
// ifstreams so positional reads on different buckets don't race, and its buffers are reused from
// bucket to bucket (the shared bucket() cache, by contrast, never evicts and its release path is not
// thread-safe). Neither copyable nor movable (the manipulator owns raw mask arrays).
template<typename store>
struct BucketPairWorker {
    const BucketedSkmerListReader<store>& A;
    const BucketedSkmerListReader<store>& B;
    km::SkmerManipulator<store> manip;
    std::ifstream fhA, fhB;
    BucketBuffers<store> a, b;
    std::vector<char> dropA, dropB;   // identical-record marks (see mark_identical_records)

    BucketPairWorker(const BucketedSkmerListReader<store>& A_, const BucketedSkmerListReader<store>& B_)
        : A(A_), B(B_), manip(A_.k(), A_.m(), A_.quotient_bits())
        , fhA(A_.path(), std::ios::binary), fhB(B_.path(), std::ios::binary) {
        if (fhA.fail() || fhB.fail())
            throw std::runtime_error("set operation: cannot open input list for parallel read");
    }
    BucketPairWorker(const BucketPairWorker&) = delete;

    void read(uint64_t bucket) {
        read_one(A, fhA, bucket, a);
        read_one(B, fhB, bucket, b);
    }

    size_t records() const { return a.size() + b.size(); }

    // Mark the record pairs identical in A and B; returns their number. With `dropped_kmers`, their
    // k-mer count is added to it.
    size_t mark_identical(uint64_t* dropped_kmers = nullptr) {
        return mark_identical_records<store>(a.span(), a.size(), b.span(), b.size(), dropA, dropB,
                                             &manip, manip.k - manip.m + 1, dropped_kmers);
    }

    // Merge the bucket pair into `sink`, without the marked records when `drop` is set.
    template<typename Sink>
    void merge(Sink& sink, bool drop = false) {
        merge_columns<store>(manip, a.span(), a.size(), b.span(), b.size(), sink,
                             drop ? dropA.data() : nullptr, drop ? dropB.data() : nullptr);
    }

private:
    static void read_one(const BucketedSkmerListReader<store>& R, std::ifstream& fh, uint64_t bucket,
                         BucketBuffers<store>& dst) {
        if (!VirtualSkmerSerializer<store>::read_payload(fh, R.bucket_byte_offset(bucket), R.bucket_count(bucket),
                                                         dst.pairs, dst.sizes))
            throw std::runtime_error("Error reading bucket payload during set operation");
    }
};

// Run fn(bucket, tid, worker) on every bucket pair, in parallel across `nthr` workers (dynamic
// scheduling). Each worker holds only its current bucket pair, so peak RAM stays at ~nthr bucket pairs
// rather than the whole lists. The first exception stops the remaining buckets, calls `on_error` (to
// unblock workers waiting on a writer) and is rethrown once every worker has stopped.
template<typename store, typename Fn, typename OnError>
inline void for_each_bucket_pair(const BucketedSkmerListReader<store>& A, const BucketedSkmerListReader<store>& B,
                                 unsigned nthr, Fn&& fn, OnError&& on_error) {
    std::deque<BucketPairWorker<store>> workers;     // deque: never relocates its elements
    for (unsigned t {0}; t < nthr; ++t) workers.emplace_back(A, B);
    std::atomic<bool> failed {false};
    std::exception_ptr eptr;
    std::mutex err_mtx;
    parallel_for_dynamic(A.n_buckets(), nthr, [&](uint64_t i, unsigned tid) {
        if (failed.load(std::memory_order_relaxed)) return;
        try {
            fn(i, tid, workers[tid]);
        } catch (...) {
            {
                std::lock_guard<std::mutex> lk(err_mtx);
                if (!eptr) eptr = std::current_exception();
            }
            failed.store(true, std::memory_order_relaxed);
            on_error();
        }
    });
    if (eptr) std::rethrow_exception(eptr);
}

// Writes the result lists of a set operation, one file per output relation, each reusing the inputs'
// bucket layout. The per-bucket payloads are emitted in strictly increasing bucket-id order while the
// workers finish in arbitrary order: the on-disk directory stores only per-bucket counts (the reader
// derives byte offsets by prefix sum), so payloads MUST be physically contiguous in bucket order.
//
// A worker submits a *bundle* -- one payload per output file for that bucket. Out-of-order bundles are
// buffered in `ready`; `cap` bounds how many completed-but-unwritten buckets may be held
// (back-pressure), keeping peak extra RAM at ~cap x one bucket. A worker whose bucket equals next_emit
// is always admitted, so the write frontier always advances (no deadlock). One frontier is shared by
// all files, hence a single back-pressure dimension to reason about.
template<typename store>
class OrderedPayloadWriter {
public:
    using Bundle = std::vector<std::vector<km::Skmer<store>>>;

    // Opens every file, writes its header and prepares its directory with every bucket's phi-minimizer
    // lower bound (empty buckets included, so routing covers the whole space).
    OrderedPayloadWriter(const BucketedSkmerListReader<store>& A, const std::vector<std::string>& paths,
                         size_t capacity) : cap(capacity) {
        std::vector<BucketDirEntry> dir(A.n_buckets());
        for (uint64_t i {0}; i < dir.size(); ++i) dir[i] = BucketDirEntry{ A.bucket_lower(i), 0 };
        for (const std::string& path : paths) {
            std::ofstream out(path, std::ios::binary | std::ios::trunc);
            if (out.fail())
                throw std::runtime_error("Error opening output file for writing: " + path);
            VirtualSkmerSerializer<store>::write_header(out, A.k(), A.m(), /*count*/ 0, dir.size(),
                                                        sizeof(store), A.quotient_bits());
            if (out.fail())
                throw std::runtime_error("Error writing header to file: " + path);
            files.push_back({std::move(out), path, dir});
        }
    }

    // Hand bucket `bucket_id`'s payloads to the writer. Empty payloads are submitted too, so an empty
    // bucket still advances the write frontier and keeps count = 0. Throws (out of the calling worker)
    // on a write error; the caller then calls abort().
    void submit(uint64_t bucket_id, Bundle&& bundle) {
        std::unique_lock<std::mutex> lock(mtx);
        cv.wait(lock, [&]{ return aborted || ready.size() < cap || bucket_id == next_emit; });
        if (aborted) return;
        ready.emplace(bucket_id, std::move(bundle));
        while (!ready.empty() && ready.begin()->first == next_emit) {
            const Bundle& payloads {ready.begin()->second};
            for (size_t f {0}; f < files.size(); ++f) {
                files[f].dir[next_emit].count = payloads[f].size();
                files[f].total_records += payloads[f].size();
                VirtualSkmerSerializer<store>::append_payload(files[f].out, payloads[f]);
                if (files[f].out.fail())
                    throw std::runtime_error("Error writing skmers to file: " + files[f].path);
            }
            ready.erase(ready.begin());
            ++next_emit;
        }
        cv.notify_all();
    }

    // Wake every blocked worker so it returns without writing (used on the error path).
    void abort() {
        { std::lock_guard<std::mutex> lock(mtx); aborted = true; }
        cv.notify_all();
    }

    // Patch the counts and directories once every bucket has been submitted.
    void finish() {
        for (File& f : files) {
            VirtualSkmerSerializer<store>::patch_directory(f.out, f.dir);
            VirtualSkmerSerializer<store>::patch_count(f.out, f.total_records);
            if (f.out.fail())
                throw std::runtime_error("Error patching header/directory in file: " + f.path);
            f.out.close();
        }
    }

private:
    struct File {
        std::ofstream out;
        std::string path;
        std::vector<BucketDirEntry> dir;
        uint64_t total_records {0};   // virtual skmers written (what the reader offsets on)
    };
    std::vector<File> files;
    const size_t cap;
    std::mutex mtx;
    std::condition_variable cv;
    std::map<uint64_t, Bundle> ready;
    uint64_t next_emit {0};
    bool aborted {false};
};

// Reject inputs the direct merge can't align. k and m must match for k-mers/columns to be comparable
// at all; n_buckets, quotient_bits and the per-bucket φ-minimizer lower bounds must match so bucket i
// of A and bucket i of B cover the same range and store records identically. All hold by construction
// for default-bucketed lists built with the same parameters.
template<typename store>
inline void check_compatible(const BucketedSkmerListReader<store>& A,
                             const BucketedSkmerListReader<store>& B) {
    if (A.k() != B.k() || A.m() != B.m())
        throw std::runtime_error(
            "set operation: both lists must share k and m (A: k=" + std::to_string(A.k()) +
            ",m=" + std::to_string(A.m()) + " ; B: k=" + std::to_string(B.k()) +
            ",m=" + std::to_string(B.m()) + ")");
    if (A.n_buckets() != B.n_buckets() || A.quotient_bits() != B.quotient_bits())
        throw std::runtime_error(
            "set operation: both lists must share the bucket layout (n_buckets/quotient_bits differ); "
            "rebuild both with identical --buckets and the same k/m");
    for (uint64_t i {0}; i < A.n_buckets(); ++i)
        if (A.bucket_lower(i) != B.bucket_lower(i))
            throw std::runtime_error(
                "set operation: bucket boundaries differ (adaptive --max-ram lists?); "
                "rebuild both with identical parameters");
}

// The identical-record skip costs ~O(records) and saves ~O(dropped x (k-m)) of column-merge work, so it
// only pays above an overlap threshold, worst at narrow widths (most records, cheapest merge). The drop
// fraction is a global property of the (A,B) pair (stable across buckets) and no realistic config sits
// near the threshold, so a small sample of the first buckets decides reliably.
inline bool dedup_pays(uint64_t dropped, uint64_t records, uint64_t k_minus_m) {
    constexpr double DEDUP_GAMMA {5.0};
    return 2.0 * static_cast<double>(dropped) * static_cast<double>(k_minus_m)
           >= DEDUP_GAMMA * static_cast<double>(records);
}

template<typename store>
inline uint64_t total_records(const BucketedSkmerListReader<store>& A, const BucketedSkmerListReader<store>& B) {
    uint64_t total {0};
    for (uint64_t i {0}; i < A.n_buckets(); ++i) total += A.bucket_count(i) + B.bucket_count(i);
    return total;
}

// One merge pass over both lists, counting the three relations. Per-worker counts are summed after the
// join -- order does not matter for a count, so the result is identical for any thread count.
//
// `Dedup` (chosen by set_sizes) drops the record pairs byte-identical in A and B (their k-mers are all
// intersection) and adds their k-mer count straight into `inter`, so the counts are unchanged. It is a
// compile-time flag because counting is so cheap that carrying the skip in the plain loop measurably
// slows it (bigger function, worse codegen).
template<bool Dedup, typename store>
inline SetSizes count_relations(const BucketedSkmerListReader<store>& A, const BucketedSkmerListReader<store>& B,
                                unsigned nthr) {
    std::vector<CountSink<store>> sinks(nthr);
    for_each_bucket_pair<store>(A, B, nthr, [&](uint64_t i, unsigned tid, BucketPairWorker<store>& w) {
        w.read(i);
        if constexpr (Dedup) w.merge(sinks[tid], w.mark_identical(&sinks[tid].n_inter) != 0);
        else                 w.merge(sinks[tid]);
    }, []{});
    SetSizes total;
    for (const CountSink<store>& s : sinks) {
        total.inter  += s.n_inter;
        total.only_a += s.n_only_a;
        total.only_b += s.n_only_b;
    }
    return total;
}

// Count entry point: probe the overlap once on a small cache-warm bucket prefix, then dispatch (see
// dedup_pays). The probe is wasted only when the skip is off (negligible).
template<typename store>
inline SetSizes set_sizes(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B,
                          unsigned nthreads = 8) {
    check_compatible(A, B);
    const unsigned nthr {std::max(1u, nthreads)};
    const uint64_t sample_target {std::max<uint64_t>(uint64_t{1} << 12, total_records(A, B) / 2048)};
    BucketPairWorker<store> probe(A, B);
    uint64_t records {0}, dropped {0};
    for (uint64_t i {0}; i < A.n_buckets() && records < sample_target; ++i) {
        probe.read(i);
        dropped += probe.mark_identical();
        records += probe.records();
    }
    return records != 0 && dedup_pays(dropped, records, A.k() - A.m())
        ? count_relations<true, store>(A, B, nthr) : count_relations<false, store>(A, B, nthr);
}

// Materialize the selected relation(s) into a VSKMER_4 file reusing the inputs' bucket layout, and
// return the number of result k-mers (equal to the matching *_size). Buckets are independent and run
// in parallel across `nthreads` workers; the result is byte-identical for any thread count (each
// bucket's output is a pure function of its inputs, and the writer emits buckets in id order).
// Per bucket: merge -> collect
// single-k-mer skmers -> re-compact into virtual super-k-mers via generate_sorted_list_from_enumeration
// (the same path construction uses; safe at b>0 since it touches only the quotient-regenerated masks)
// -> append. Records stay at the quotiented store width, so no extra truncation before writing.
// `no_compact`: skip the per-bucket super-k-mer re-compaction. The merge already emits the kept
// k-mers; we sort that bucket's single-k-mer skmers by skmer order and write them as-is.
// The result stays a valid, queryable sorted list (each record holds exactly one k-mer, valid at one
// column; within a column skmer order == k-mer order, so the per-column query invariant holds), but the
// file is larger (one record per k-mer instead of ~8 at k=31, ~16 at k=63).
// It is NOT a speed shortcut, despite being the phase that dominates the per-bucket wall time (49% of
// it for a difference up to 74% for a union, at -t1): the sort that replaces the chaining costs as much at k=31 and 1.3-1.6x more at k=63, and the
// 8-15x bigger write more than eats the difference -- end to end it lost in 395 of 400 measured
// configurations (benchmark/results/journals/SETOP_RECHAIN.md). Kept for callers that want the raw
// merge output.
template<typename store>
inline uint64_t materialize_setop(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B,
                                  const std::string& out_path,
                                  bool keep_inter, bool keep_only_a, bool keep_only_b,
                                  bool no_compact = false, unsigned nthreads = 8) {
    check_compatible(A, B);
    const uint64_t kmm {A.k() - A.m()};
    const unsigned nthr {std::max(1u, nthreads)};

    // 2 x nthreads buffered buckets are ample headroom over the nthreads in flight.
    OrderedPayloadWriter<store> writer(A, {out_path}, static_cast<size_t>(nthr) * 2 + 1);

    // Per-worker state, allocated once and reused across the buckets each worker happens to process.
    std::deque<RelationBuffer<store>> kept;                                // deque: never relocates
    for (unsigned t {0}; t < nthr; ++t) kept.emplace_back(A.k(), A.m(), A.quotient_bits());
    std::vector<uint64_t> kmers(nthr, 0);   // result k-mers per worker (== the matching _size, summed)
    std::vector<uint64_t> drop_dropped(nthr, 0), drop_records(nthr, 0);   // identical-record stats (telemetry)

    // Adaptive gate for the identical-record fast-path (xor/diff only, i.e. keep_inter is false): sample
    // ~0.4% of the records, then keep deduping iff it pays (dedup_pays). Dropping is always
    // correctness-safe (it removes only intersection k-mers, which xor/diff discard), so the gate
    // decision -- and any monothread/parallel difference in it -- changes only speed, never the output.
    const bool drop_both {!keep_inter};
    enum { SAMPLING, DEDUP_ON, DEDUP_OFF };
    std::atomic<int> dedup_state {drop_both ? SAMPLING : DEDUP_OFF};
    std::atomic<uint64_t> samp_rec {0}, samp_drop {0};
    const uint64_t sample_target {std::max<uint64_t>(uint64_t{1} << 14, drop_both ? total_records(A, B) / 256 : 0)};

    detail::SetopPhaseTimers tmr;
    const bool timing {nthr == 1 && detail::setop_phase_timing_enabled()};
    using phase_clock = detail::SetopPhaseTimers::clock;
    const auto now = [timing] { return timing ? phase_clock::now() : phase_clock::time_point{}; };
    for_each_bucket_pair<store>(A, B, nthr, [&](uint64_t i, unsigned tid, BucketPairWorker<store>& w) {
        const auto t0 {now()};
        w.read(i);
        RelationBuffer<store>& out {kept[tid]};
        out.clear();
        CollectSink<store> sink{w.manip, out, keep_inter, keep_only_a, keep_only_b};
        const auto t1 {now()};
        // xor/diff only: drop record pairs identical in A and B (all-intersection k-mers) before the
        // merge. Output stays byte-identical (those k-mers are never emitted); the win is a smaller
        // column merge, biggest when A and B overlap heavily (the merge-bound high-J regime).
        // Timed inside the merge phase (it is merge work).
        size_t dropped {0};
        if (dedup_state.load(std::memory_order_relaxed) != DEDUP_OFF) {
            dropped = w.mark_identical();
            drop_dropped[tid] += dropped;
            drop_records[tid] += w.records();
            if (dedup_state.load(std::memory_order_relaxed) == SAMPLING) {     // decide once
                const uint64_t r {samp_rec.fetch_add(w.records(), std::memory_order_relaxed) + w.records()};
                const uint64_t d {samp_drop.fetch_add(dropped, std::memory_order_relaxed) + dropped};
                int expected {SAMPLING};
                if (r >= sample_target)
                    dedup_state.compare_exchange_strong(expected, dedup_pays(d, r, kmm) ? DEDUP_ON : DEDUP_OFF,
                                                        std::memory_order_relaxed);
            }
        }
        w.merge(sink, dropped != 0);
        kmers[tid] += out.kmers.size();
        const auto t2 {now()};
        typename OrderedPayloadWriter<store>::Bundle bundle(1);
        bundle[0] = out.take_payload(no_compact);
        const auto t3 {now()};
        writer.submit(i, std::move(bundle));
        if (timing) {
            tmr.read      += detail::SetopPhaseTimers::secs(t0, t1);
            tmr.merge     += detail::SetopPhaseTimers::secs(t1, t2);
            tmr.recompact += detail::SetopPhaseTimers::secs(t2, t3);
            tmr.write     += detail::SetopPhaseTimers::secs(t3, now());
        }
    }, [&]{ writer.abort(); });
    if (timing) tmr.report("materialize");
    writer.finish();

    const auto sum = [](const std::vector<uint64_t>& v) { return std::accumulate(v.begin(), v.end(), uint64_t{0}); };
    if (drop_both && std::getenv("SKLIB_SETOP_DROP_STATS")) {
        const uint64_t nd {sum(drop_dropped)}, nr {sum(drop_records)};
        std::cerr << "[setop-drop] dropped_records=" << nd << "  scanned_records=" << nr
                  << "  drop_frac=" << (nr ? 2.0 * static_cast<double>(nd) / static_cast<double>(nr) : 0.0)
                  << "  (k-m)=" << kmm << "\n";
    }
    return sum(kmers);
}

// ---- public named operations (return the result k-mer count) ----
template<typename store>
inline uint64_t intersection(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B, const std::string& out, bool no_compact = false, unsigned nthreads = 8) {
    return materialize_setop<store>(A, B, out, /*inter*/ true, /*only_a*/ false, /*only_b*/ false, no_compact, nthreads);
}
template<typename store>
inline uint64_t set_union(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B, const std::string& out, bool no_compact = false, unsigned nthreads = 8) {
    return materialize_setop<store>(A, B, out, true, true, true, no_compact, nthreads);
}
// diff(A, B) = A \ B (asymmetric): keep only the k-mers present in A and absent from B.
template<typename store>
inline uint64_t difference(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B, const std::string& out, bool no_compact = false, unsigned nthreads = 8) {
    return materialize_setop<store>(A, B, out, false, true, false, no_compact, nthreads);
}
// symmetric_difference(A, B) = A △ B = (A \ B) ∪ (B \ A): keep the k-mers present in exactly one of
// the two lists (in the union but not the intersection). Symmetric — the A/B order is irrelevant.
template<typename store>
inline uint64_t symmetric_difference(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B, const std::string& out, bool no_compact = false, unsigned nthreads = 8) {
    return materialize_setop<store>(A, B, out, /*inter*/ false, /*only_a*/ true, /*only_b*/ true, no_compact, nthreads);
}

// ---- size-only variants (no materialization) ----
template<typename store>
inline uint64_t intersection_size(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B, unsigned nthreads = 8) {
    return set_sizes<store>(A, B, nthreads).inter;
}
template<typename store>
inline uint64_t union_size(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B, unsigned nthreads = 8) {
    return set_sizes<store>(A, B, nthreads).uni();
}
template<typename store>
inline uint64_t diff_size(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B, unsigned nthreads = 8) {
    return set_sizes<store>(A, B, nthreads).only_a;
}
template<typename store>
inline uint64_t sym_diff_size(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B, unsigned nthreads = 8) {
    return set_sizes<store>(A, B, nthreads).sym_diff();
}

// ======================= combined (single-pass) set operations =======================
//
// One merge pass over both lists yields the three DISJOINT relations (both / only_a / only_b), and
// every set operation is a union of a subset of them (intersection={both}, union={both,only_a,only_b},
// A\B={only_a}, B\A={only_b}, A△B={only_a,only_b}). So any requested subset of {A∩B, A∪B, A\B, B\A,
// A△B} — materialized and/or merely counted — can be produced in ONE pass instead of one pass per
// operation: the per-bucket read, the per-column CSR build and the merge are shared; only the
// per-output re-compaction is per-output. The cardinalities always come for free (three counters), so
// the combined call also reports all sizes. This is the multi-operation analogue of materialize_setop,
// built from the same pieces
// (merge_columns, read_bucket_into, generate_sorted_list_from_enumeration, parallel_for_dynamic) and
// carrying the same byte-identical-for-any-thread-count guarantee, per output file.

// A request: each set output path is optional (unset ⇒ that relation is not materialized). With every
// path unset the call is a pure combined count (delegated to set_sizes; no file is touched).
struct MultiSetOpRequest {
    std::optional<std::string> inter_out;     // A ∩ B
    std::optional<std::string> union_out;     // A ∪ B
    std::optional<std::string> diff_ab_out;   // A \ B
    std::optional<std::string> diff_ba_out;   // B \ A
    std::optional<std::string> sym_diff_out;  // A △ B = (A\B) ∪ (B\A)
    bool no_compact {false};
    bool any_output() const { return inter_out || union_out || diff_ab_out || diff_ba_out || sym_diff_out; }
};

// All four cardinalities (always filled) plus the materialized result k-mer counts. Each *_kmers
// equals the matching cardinality (set-op results carry no duplicate k-mers); it is reported whether
// or not that relation was materialized.
struct MultiSetOpResult {
    SetSizes sizes;
    uint64_t inter_kmers {0}, union_kmers {0}, diff_ab_kmers {0}, diff_ba_kmers {0}, sym_diff_kmers {0};
};

// Sink that fans each emitted k-mer out to every requested relation's buffer in one pass. A null
// target means that relation is not materialized (its count is still kept). The single-k-mer skmer is
// built once via get_skmer_of_kmer and copied into each target, so requesting union alongside a
// partition costs one extract, not two.
template<typename store>
struct MultiCollectSink {
    km::SkmerManipulator<store>& manip;
    RelationBuffer<store>* inter;     // nullable: A∩B
    RelationBuffer<store>* uni;       // nullable: A∪B
    RelationBuffer<store>* diff_ab;   // nullable: A\B
    RelationBuffer<store>* diff_ba;   // nullable: B\A
    RelationBuffer<store>* sym;       // nullable: A△B (fed by both only_a and only_b)
    SetSizes sizes {};

    void both  (const km::Skmer<store>& r, uint64_t c) { ++sizes.inter;  fan_out(r, c, inter, uni); }
    void only_a(const km::Skmer<store>& r, uint64_t c) { ++sizes.only_a; fan_out(r, c, diff_ab, uni, sym); }
    void only_b(const km::Skmer<store>& r, uint64_t c) { ++sizes.only_b; fan_out(r, c, diff_ba, uni, sym); }

private:
    void fan_out(const km::Skmer<store>& r, uint64_t c, auto*... targets) {
        if (!(targets || ...)) return;
        const km::Skmer<store> s {manip.get_skmer_of_kmer(r, c)};
        ((targets ? targets->push(s, c) : void()), ...);
    }
};

// Compute any requested subset of {A∩B, A∪B, A\B, B\A, A△B} in a single pass and return all sizes.
// With no output requested this is a pure count (set_sizes, nothing materialized). Otherwise each
// requested relation is written to its own VSKMER_4 file reusing the inputs' bucket layout; per
// output the file is byte-identical for any thread count. Buckets run in parallel across `nthreads`
// workers; each worker does ONE merge per bucket, fans the kept k-mers into per-output buffers, then
// re-compacts each (or, with no_compact, sorts each) reusing one SortedVirtualSkmerList sequentially,
// and submits the per-bucket bundle to the shared ordered writer.
template<typename store>
inline MultiSetOpResult multi_setop(BucketedSkmerListReader<store>& A, BucketedSkmerListReader<store>& B,
                                    const MultiSetOpRequest& req, unsigned nthreads = 8) {
    check_compatible(A, B);
    const auto result_of = [](const SetSizes& n) {
        return MultiSetOpResult{n, n.inter, n.uni(), n.only_a, n.only_b, n.sym_diff()};
    };

    // No materialization requested: a pure combined count. set_sizes is already the optimal
    // single-pass counter; reuse it and touch no files.
    if (!req.any_output()) return result_of(set_sizes<store>(A, B, nthreads));

    const unsigned nthr {std::max(1u, nthreads)};

    // One output file per requested relation: `slot[r]` is relation r's index in `paths` (hence in the
    // writer's bundles), or -1 if it is not requested. Relations are in MultiCollectSink's order.
    const std::array requested {&req.inter_out, &req.union_out, &req.diff_ab_out, &req.diff_ba_out, &req.sym_diff_out};
    std::array<int, requested.size()> slot;
    std::vector<std::string> paths;
    for (size_t r {0}; r < requested.size(); ++r) {
        slot[r] = -1;
        if (!*requested[r]) continue;
        const std::string& path {**requested[r]};
        // Two outputs writing to the same path would interleave and corrupt each other.
        if (std::find(paths.begin(), paths.end(), path) != paths.end())
            throw std::runtime_error("set operation: two results target the same output path: " + path);
        slot[r] = static_cast<int>(paths.size());
        paths.push_back(path);
    }
    OrderedPayloadWriter<store> writer(A, paths, static_cast<size_t>(nthr) * 2 + 1);

    // Per-worker state, reused across the buckets each worker processes: one buffer (with its own
    // recompactor, see RelationBuffer) per output file.
    std::vector<std::deque<RelationBuffer<store>>> kept(nthr);
    for (std::deque<RelationBuffer<store>>& buffers : kept)
        for (size_t f {0}; f < paths.size(); ++f) buffers.emplace_back(A.k(), A.m(), A.quotient_bits());
    std::vector<SetSizes> sizes(nthr);

    for_each_bucket_pair<store>(A, B, nthr, [&](uint64_t i, unsigned tid, BucketPairWorker<store>& w) {
        w.read(i);
        for (RelationBuffer<store>& buffer : kept[tid]) buffer.clear();
        const auto target = [&](size_t r) { return slot[r] < 0 ? nullptr : &kept[tid][static_cast<size_t>(slot[r])]; };
        MultiCollectSink<store> sink{w.manip, target(0), target(1), target(2), target(3), target(4)};
        w.merge(sink);
        sizes[tid] = sizes[tid] + sink.sizes;

        typename OrderedPayloadWriter<store>::Bundle bundle;
        for (RelationBuffer<store>& buffer : kept[tid]) bundle.push_back(buffer.take_payload(req.no_compact));
        writer.submit(i, std::move(bundle));
    }, [&]{ writer.abort(); });
    writer.finish();

    return result_of(std::accumulate(sizes.begin(), sizes.end(), SetSizes{}));
}

} // namespace sortedlist
} // namespace km
