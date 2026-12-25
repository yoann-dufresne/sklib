#include <vector>
#include <array>
#include <fstream>
#include <stdexcept>
#include <forward_list>
#include <algorithm>
#include <cstdint>
#include <atomic>
#include <mutex>
#include <memory>
#include <numeric>
#include <cassert>
#include <bit>
#ifdef __BMI2__
#include <immintrin.h>
#endif


#include <algorithms/ColinearChaining.hpp>
#include <io/Skmer.hpp>
#include <io/Skmerator.hpp>

#ifndef VIRTUALSKMER_H
#define VIRTUALSKMER_H

// FRIEND_TEST is provided by gtest (<gtest/gtest_prod.h>). Non-test
// translation units that include this header don't pull in gtest, so
// stub the macro out to a no-op declaration that absorbs the trailing ';'.
#ifndef FRIEND_TEST
#define FRIEND_TEST(test_case_name, test_name) static_assert(true, "")
#endif

#ifndef SKLIB_QUERY_OPT
// Streaming-query column-loop variant selector (search_kmers_in_span_into). Byte-identical output at
// every level; higher levels only remove per-column work on WIDE records:
//   0 = original loop (per-column kmer_compare) — kept for A/B and as the narrow-width path
//   1 = query-mask cache: precompute query&mask once per query, compare with pair::compare3
//   2 = 1 + XOR shared-high-bit short-circuit: when query and the probed record differ in the region
//       shared by all active columns, one compare3 resolves every column's direction (default).
// Only wide record integers (sizeof(store) >= 16, i.e. __uint128/kuint256) take the level-1/2 path;
// the narrow (uint32/uint64) instantiation keeps the original loop verbatim via `if constexpr`, so its
// codegen is unchanged (measured: search-loop time -0.0% at k31). Wide streaming query: ~+12-16% on the
// search loop, ~+5-10% end-to-end (benchmark/results/journals/QUERY_XOR_SPEEDUP.md).
#define SKLIB_QUERY_OPT 2
#endif

namespace km
{
namespace sortedlist
{

namespace util
{
// INTEGER USED TO CHECK THAT THE ENDIANESS IS CORRECT
// Doubles as a format-version marker: bumped from "VSKMER_M" to "VSKMER_2" when the
// on-disk minimizer slot became φ-permuted (minimizer-order hash). Old raw-order lists
// carry the previous magic, so load() rejects them (and vice-versa) instead of silently
// returning wrong query results.
constexpr uint64_t ENDIANNESS_SANITY_INTEGER = 0x56534B4D45525F32ULL; // "VSKMER_2" in ASCII
// Bumped to "VSKMER_3" when the on-disk layout gained a per-bucket directory: the sorted
// list is split into minimizer-prefix buckets, each a separately queryable sub-list. A V2
// file stays readable as a single bucket spanning the whole list (see load() / the reader).
constexpr uint64_t ENDIANNESS_SANITY_INTEGER_V3 = 0x56534B4D45525F33ULL; // "VSKMER_3" in ASCII
// Bumped to "VSKMER_4" when records became width-selectable and minimizer-prefix quotiented: the
// header now carries the record integer width (store_width, in bytes: 4/8/16/32) and the quotient bit
// count b (top-b φ-minimizer bits dropped, implied by the bucket id). V2/V3 read as 8-byte, b=0.
constexpr uint64_t ENDIANNESS_SANITY_INTEGER_V4 = 0x56534B4D45525F34ULL; // "VSKMER_4" in ASCII
// Bumped to "VSKMER_5" when the on-disk minimizer slot became ψ-permuted: ψ(min) = reverse_2m(φ(min)),
// i.e. φ followed by a bit-reversal of the 2m-bit minimizer. This puts φ(min)'s uniform LOW bits into
// the high-order bucket-prefix positions, fixing the badly-skewed / single-bucket (m>=33) distribution
// of the old φ-only layout. Byte layout is identical to V4; only the slot semantics (and thus the sort
// order + bucket assignment) differ, so a V5-aware reader MUST reject V2/V3/V4 for query — an old φ file
// read with ψ routing/decoding would silently return wrong results. Rebuild pre-V5 indexes.
constexpr uint64_t ENDIANNESS_SANITY_INTEGER_V5 = 0x56534B4D45525F35ULL; // "VSKMER_5" in ASCII
// Bumped to "VSKMER_6" when the per-bucket payload became SPLIT (SoA): each bucket stores its `n`
// interleaved pairs first, then `n` (prefix, suffix) byte pairs, instead of `n` padded AoS records.
// The C++ record was padded to alignof(kuint) — 16 bytes for 12 useful at uint32, 24/20 at uint64,
// 48/36 at __uint128, 72/68 at kuint256 — so 8 to 25 % of every byte read was padding. Splitting
// removes it (10/18/34/66 bytes per record) and matches the access pattern: the dichotomy, the
// closest-valid scan and the set-op column CSR each touch only one of the two arrays.
// Same header, same directory, same record CONTENT and same order — only the payload byte layout
// differs, which a V5 reader cannot detect, so V5 files must be rejected outright.
constexpr uint64_t ENDIANNESS_SANITY_INTEGER_V6 = 0x56534B4D45525F36ULL; // "VSKMER_6" in ASCII
// Upper bound on the number of k-mer columns in one super-k-mer, used to size the fixed
// stack arrays in search_kmers_in_span_into. A super-k-mer spans at most 2k-m nucleotides, so it
// holds at most k-m+1 k-mers. The widest record pair (kuint256, 512 bits) caps 2*(2k-m) <= 512,
// i.e. 2k-m <= 256, which bounds k-m+1 <= 128. (The previous value 64 matched the old __uint128_t
// cap of 2k-m <= 128; a longer super-k-mer overflows these arrays -> stack corruption / hang.)
constexpr uint64_t MAX_POSSIBLE_KMERS = 128;
// Minimum record-integer width (bytes) at which the streaming-query mask-cache / XOR short-circuit
// engages (SKLIB_QUERY_OPT>=1). Below it (uint32) the original per-column compare is kept, so the
// narrowest codegen is unchanged.
//
// Re-measured from scratch on chr1/chr21 (alternating A/B, N=9, noise floor +/-0.5% at t=1); the
// threshold used to be 16, which kept uint64 records on the original loop:
//     store  8 B (k=31)  +2.6% p50 / +2.3% p100 / +3.3% p0   -> engage
//     store  4 B (k=15)  -0.6%                                -> keep the original loop
// The 32-bit pair is two 32-bit words, so a compare is already a single 64-bit-ish operation and the
// per-column mask cache only adds bookkeeping; from 64-bit records up, masking once per query column
// instead of twice per probe pays. Mirrors SetOperations.hpp's WIDE_MERGE_MIN_STORE_BYTES, which is
// a different loop and keeps its own (16 B) threshold.
constexpr size_t QUERY_XOR_MIN_STORE_BYTES = 8;
// Helper function to check endianness
inline uint64_t swap_endian(uint64_t value) {
    return ((value & 0x00000000000000FFULL) << 56) |
           ((value & 0x000000000000FF00ULL) << 40) |
           ((value & 0x0000000000FF0000ULL) << 24) |
           ((value & 0x00000000FF000000ULL) << 8)  |
           ((value & 0x000000FF00000000ULL) >> 8)  |
           ((value & 0x0000FF0000000000ULL) >> 24) |
           ((value & 0x00FF000000000000ULL) >> 40) |
           ((value & 0xFF00000000000000ULL) >> 56);
}

// Accept only VSKMER_5 (the current ψ-permuted layout). Legacy V2/V3/V4 files carry a φ-only
// minimizer slot, so querying them with the ψ router/decoder would silently return wrong results;
// they must be rebuilt. Distinguishes a byte-swapped V5 (endianness mismatch) from a genuine legacy
// magic (rebuild required) from garbage. Centralized so open()/load()/read_list_header agree.
inline void require_v6_or_throw(uint64_t magic, const std::string& filename) {
    if (magic == ENDIANNESS_SANITY_INTEGER_V6) return;
    const uint64_t swapped = swap_endian(magic);
    if (swapped == ENDIANNESS_SANITY_INTEGER_V6)
        throw std::runtime_error("Endianness mismatch - file was written on a system with different endianness: " + filename);
    auto is_legacy = [](uint64_t v) {
        return v == ENDIANNESS_SANITY_INTEGER || v == ENDIANNESS_SANITY_INTEGER_V3 ||
               v == ENDIANNESS_SANITY_INTEGER_V4 || v == ENDIANNESS_SANITY_INTEGER_V5;
    };
    if (is_legacy(magic) || is_legacy(swapped))
        throw std::runtime_error("Legacy pre-VSKMER_6 index (built before the split payload layout); "
                                 "rebuild it with this version: " + filename);
    throw std::runtime_error("Invalid file format - ENDIANNESS_SANITY_INTEGER mismatch: " + filename);
}

template<typename T>
void print_vector(const std::vector<T>& my_v){
    std::cout << " {";
    bool first = true;
    for(const T& el: my_v){
        if (!first) std::cout << ", ";
        std::cout << el;
        first = false;
    }
    std::cout << "}\n";
}

// PAIR WRAPPER CLASS TO PROCESS PAIR OF COLUMNS
class SlidingWindow {
    std::vector<uint64_t> current;
    std::vector<uint64_t> next;

public:
    void slide(std::vector<uint64_t> new_next) {
        this->current = std::move(this->next);
        this->next = std::move(new_next);
    }
    const std::vector<uint64_t>& left() const {return current;}
    const std::vector<uint64_t>& right() const {return next;}
};

// HELPER FUNCTIONS FOR SKMER QUERY
inline void setFalse(uint8_t& val) {val = 0; }
inline void setTrue(uint8_t& val) {val = 1; }

/** Updates the vector containing the currently searchable k-mer positions.
 * @param position_to_search position on the virtual s-kmer list that will be searched
 * @param to_be_searched vector of flags (uint8 as bool) of k-mers that have been found yet or not
 * @param binary_search_positions bound for binary search for each k-mer at that position
 * @param searchable_positions the vector of positions to be searched
 * @param tot_kmers_to_search number of total kmers being searched
 * @return a vector of Virtual superkmer ids (if no kmer, no skmer id)
 **/
inline uint64_t update_searchable_positions(
const int64_t position_to_search,
const uint8_t* to_be_searched,
const std::pair<int64_t,int64_t>* binary_search_positions,
uint64_t* searchable_positions,
const uint64_t tot_kmers_to_search)
{
    uint64_t count {0};
    for(uint64_t position {0}; position < tot_kmers_to_search; position++){
        if (to_be_searched[position] != 0 &&
            position_to_search >= binary_search_positions[position].first &&
            position_to_search <= binary_search_positions[position].second) {
            searchable_positions[count++] = position;
        }
    }
    return count;
}

/** Gets the next position of k-mer in the super-k-mer to be prioritized for the binary search. To harness cache-locality, k-mer positions to be searched in the same range as the previous positions are first looked to choose the new value.
 * @param old_position position on the queried s-k-mer that was searched
 * @param searchable_positions vector of positions of k-mer in the s-k-mer that could be searched in the same range as the old_position
 * @param searchable_count num valid elements in searchable_positions array
 * @param to_search vector that flags with 0 elements not to be searched anymore if found or not found.
 * @param tot_kmers_to_search number of total kmers being searched
 * @return a vector of Virtual superkmer ids (if no kmer, no skmer id)
 **/
inline uint64_t get_new_priority_value(
    const uint64_t old_position,
    const uint64_t* searchable_positions,
    const uint64_t searchable_count,
    const uint8_t* to_search,
    const uint64_t tot_kmers_to_search) {
    // FIRST CHECK IN SEARCHABLE POSITIONS
    for(uint64_t i {0}; i < searchable_count; i++){
        const uint64_t position = searchable_positions[i];
        if (position != old_position && to_search[position] != 0) return position;
    }
    // IF NO ELEMENT IN SEARCHABLE POSIIONS IS GOOD, LOOK FOR KMER STILL TO BE SEARCHED.
    for (uint64_t i {0}; i < tot_kmers_to_search; i++){
        if (to_search[i] != 0) return i;
    }
    // IF NO POSITION IS GOOD, RETURN OLD POSITION (IF I GET HERE, THE SEARCH SHOULD BE END)
    return old_position;
}

inline void print_query_results(const std::vector<std::vector<uint8_t>> & result_vector, std::ostream & os = std::cout){
    std::cerr << "PRINTING RESULT" << std::endl;
    if(result_vector.size() == 0){
        std::cout << "EMPTY RESULT VECTOR!" << std::endl;
        return;
    }
    for (const std::vector<uint8_t> & skmer_result: result_vector){
        if (skmer_result.size() == 0) continue;
        os << (bool)skmer_result[0];
        for (size_t i {1}; i < skmer_result.size(); i++){
            os << "," << (bool)skmer_result[i];
        }
        os << std::endl;
    }
}

}

// ---- payload views -----------------------------------------------------------------------------
//
// A bucket payload is a run of records = (interleaved pair, prefix size, suffix size). Stored AoS,
// the C++ record is padded to alignof(kuint): 16 B for 12 useful at uint32, 24/20 at uint64, 48/36
// at __uint128, 72/68 at kuint256 — 8 to 25 % of every byte read is padding, on disk and in cache.
//
// VSKMER_6 stores it SPLIT instead: `n` pairs, then `n` (pref, suff) byte pairs. That removes the
// padding entirely (10/18/34/66 bytes per record) AND matches how the code reads it — every hot
// path needs only ONE of the two arrays at a time:
//   * the per-column dichotomy reads sizes (valid-k-mer window) then one pair (the comparison);
//   * find_closest_valid_skmer scans sizes ONLY — over a 2-byte-per-record array instead of the
//     full records;
//   * the set-op column CSR reads sizes ONLY, twice over the whole bucket;
//   * the set-op merge reads pairs ONLY, except when the sink materializes a k-mer.
//
// The search is templated on the view so the in-RAM list and the tests keep an AoS array with no
// duplicated algorithm and no runtime indirection.

// Split (SoA) view over a stored bucket payload.
template<typename kuint>
struct SkmerSpan {
    using kpair = typename Skmer<kuint>::pair;
    const kpair* m_pairs {nullptr};
    const uint8_t* m_sizes {nullptr};   // 2 bytes per record: [2i] = prefix, [2i+1] = suffix
    int64_t m_n {0};

    int64_t size() const { return m_n; }
    const kpair& pair_at(int64_t i) const { return m_pairs[i]; }
    uint64_t pref(int64_t i) const { return m_sizes[2 * i]; }
    uint64_t suff(int64_t i) const { return m_sizes[2 * i + 1]; }
    // Reassembled record, for the rare sites that need a whole Skmer (set-op sinks).
    Skmer<kuint> at(int64_t i) const {
        return Skmer<kuint>(m_pairs[i], static_cast<uint16_t>(pref(i)), static_cast<uint16_t>(suff(i)));
    }
};

// AoS view over a plain Skmer array (the in-RAM SortedVirtualSkmerList and the tests).
template<typename kuint>
struct SkmerAos {
    using kpair = typename Skmer<kuint>::pair;
    const Skmer<kuint>* m_recs {nullptr};
    int64_t m_n {0};

    int64_t size() const { return m_n; }
    const kpair& pair_at(int64_t i) const { return m_recs[i].m_pair; }
    uint64_t pref(int64_t i) const { return m_recs[i].m_pref_size; }
    uint64_t suff(int64_t i) const { return m_recs[i].m_suff_size; }
    Skmer<kuint> at(int64_t i) const { return m_recs[i]; }
};

// Bytes one record occupies in a VSKMER_6 payload: the pair, plus one byte per size. Prefix and
// suffix are both <= k - m <= 127 (MAX_POSSIBLE_KMERS), so a byte each is enough — asserted where
// the payload is written.
template<typename kuint>
constexpr uint64_t stored_record_bytes() { return 2 * sizeof(kuint) + 2; }

// One per-bucket directory entry of the VSKMER_3 on-disk format. `mini_lower_bound` is the
// inclusive lower bound (in φ-permuted minimizer space) of the bucket's minimizer interval;
// entries are stored for every bucket (empty ones too) in strictly increasing order so a
// query routes with a single upper_bound. `count` is the bucket's super-k-mer count, from
// which the reader derives byte offsets by prefix sum.
struct BucketDirEntry {
    uint64_t mini_lower_bound;
    uint64_t count;
};
static_assert(sizeof(BucketDirEntry) == 2 * sizeof(uint64_t), "BucketDirEntry must be tightly packed");

// Walk outward from `position_in_list` (down to `minimum`, then up to `maximum`) to the
// closest super-k-mer that actually carries a k-mer at `kmer_position_in_skmer`. Span-based
// twin of the former SortedVirtualSkmerList member, so the search below works on any
// contiguous skmer range (the whole in-RAM list or a single lazily-loaded bucket).
template<typename kuint, typename View>
inline int64_t find_closest_valid_skmer_in_span(
    const SkmerManipulator<kuint>& manip, const View& list,
    const uint64_t position_in_list, const uint64_t minimum, const uint64_t maximum,
    const uint64_t kmer_position_in_skmer)
{
    // Reads the SIZES only — on a split payload that is a 2-byte-per-record scan, not a walk over
    // whole records. `i` is unsigned, so the down-scan guards on `i == minimum` (a `>= minimum`
    // test would wrap past 0 to 2^64-1 and read out of bounds).
    for (uint64_t i {position_in_list}; ; i--){
        if (manip.has_valid_kmer_of(list.pref(i), list.suff(i), kmer_position_in_skmer)) return (int64_t)i;
        if (i == minimum) break;
    }
    for (uint64_t i {position_in_list}; i <= maximum; i++){
        if (manip.has_valid_kmer_of(list.pref(i), list.suff(i), kmer_position_in_skmer)) return (int64_t)i;
    }
    return -1L;
}

// Per-column dichotomic search: for every valid k-mer position of `query`, binary-search the
// sorted skmer range [list, list+list_size) and report whether that k-mer is present. One
// parallel binary search per k-mer position shares probes for cache locality. Shared by the
// in-RAM SortedVirtualSkmerList::query_skmer and the disk-backed BucketedSkmerListReader, so
// the algorithm lives in exactly one place. Returns one flag per queried k-mer position.
// Fills `out` with one presence flag per valid k-mer position of `query`, reusing out's capacity so
// callers can avoid a per-query heap allocation. search_kmers_in_span() is the wrapper that returns
// a fresh vector (in-RAM list path and single-query callers).
// `span_lo`/`span_hi` (inclusive) optionally restrict the search to a sub-range of the span. A
// matching record must carry the query's k-mer at the same column, and every column mask covers the
// WHOLE minimizer slot (a super-k-mer's k-mers all contain its minimizer), so any record whose
// minimizer differs from the query's compares unequal at every column. The bucket is sorted by
// m_pair, i.e. minimizer-major, so those records form one contiguous run and the caller can bound it
// from a small side table without changing which records can match — the result is identical, only
// the probed range shrinks. Defaults cover the whole span (in-RAM list, tests).
template<typename kuint, typename View>
inline void search_kmers_in_span_into(
    const SkmerManipulator<kuint>& manip, const View& list,
    const Skmer<kuint>& query, std::vector<uint8_t>& out,
    int64_t span_lo = 0, int64_t span_hi = -1)
{
    const int64_t list_size {list.size()};
    if (span_hi < 0) span_hi = list_size - 1;
    auto [query_start_position, query_end_position] = manip.get_valid_kmer_bounds(query);

    if(query_end_position < query_start_position) {
        out.clear();
        return;
    }
    const uint64_t tot_num_kmers_to_search {query_end_position - query_start_position + 1};
    // The search below indexes fixed-size stack arrays of length MAX_POSSIBLE_KMERS by this count;
    // a super-k-mer wider than the bound would silently corrupt the stack (manifesting as a hung
    // binary search). Guard the invariant loudly in debug builds.
    assert(tot_num_kmers_to_search <= km::sortedlist::util::MAX_POSSIBLE_KMERS &&
           "super-k-mer span exceeds MAX_POSSIBLE_KMERS; enlarge the search stack arrays");

    // RETURN ON EDGE CASES (SKMER DOES NOT CONTAIN A KMER OR LIST/BUCKET IS EMPTY)
    // An empty pre-narrowed range means no record carries the query's minimizer, so no k-mer of the
    // query can be present: answer without a single probe (the common case for absent queries).
    if (tot_num_kmers_to_search <= 0 || list_size == 0 || span_lo > span_hi){
        out.assign(std::max(0UL, tot_num_kmers_to_search), 0);
        return;
    }

    // PREPARE PARAMETERS FOR SEARCH
    uint64_t current_priority_offset {0};
    uint64_t searchable_position_count {tot_num_kmers_to_search};
    uint64_t num_kmers_to_search {tot_num_kmers_to_search};
    uint64_t current_searched_position_in_skmer;
    int64_t mean {0};

    // USING SMALL STACK ALLOCATED ARRAYS FOR FAST QUERY
    uint8_t result[km::sortedlist::util::MAX_POSSIBLE_KMERS];//'bool' to be returned
    uint8_t keep_searching[km::sortedlist::util::MAX_POSSIBLE_KMERS]; // keep track of which k-mers have been searched yet
    std::pair<int64_t,int64_t> binary_search_boundaries[km::sortedlist::util::MAX_POSSIBLE_KMERS];
    uint64_t positions_to_search[km::sortedlist::util::MAX_POSSIBLE_KMERS];
    // ARRAYS INITIALIZATION — only the tot_num_kmers_to_search used prefix, not all MAX_POSSIBLE_KMERS.
    // (The old `result[...] = {0}` zeroed the whole 128-entry array every query; the search reads only
    // result[0, tot) — `out.assign(result, result+tot)` below — so this is byte-identical and removes a
    // per-query 128-byte memset that showed at ~3% of stream-query time.)
    std::fill_n(result, tot_num_kmers_to_search, uint8_t{0});
    std::fill_n(keep_searching, tot_num_kmers_to_search, 1);
    std::fill_n(binary_search_boundaries, tot_num_kmers_to_search,
        std::make_pair(static_cast<int64_t>(span_lo), static_cast<int64_t>(span_hi)));
    for(size_t i {0}; i < tot_num_kmers_to_search; i++){
        positions_to_search[i] = i;
    }
#if SKLIB_QUERY_OPT >= 1
    // V1 (mask-cache): the query's masked k-mer at each column is constant across every probe, so
    // hoist it out of the inner loop and compute it once. Wide store only (narrow keeps the original
    // kmer_compare via the `if constexpr` below); the unused array is elided for the narrow path.
    decltype(query.m_pair) qk[km::sortedlist::util::MAX_POSSIBLE_KMERS];
    if constexpr (sizeof(kuint) >= km::sortedlist::util::QUERY_XOR_MIN_STORE_BYTES) {
        for (uint64_t off {0}; off < tot_num_kmers_to_search; ++off)
            qk[off] = manip.masked_kmer(query, query_start_position + off);
    }
#endif
    // START BINARY SEARCH
    while(num_kmers_to_search > 0){
        // VERIFY THAT THE CURRENT PRIORITY_POSITION IS STILL VALID AND UPDATE
        if (keep_searching[current_priority_offset] == 0) {
            current_priority_offset = km::sortedlist::util::get_new_priority_value(current_priority_offset, positions_to_search, searchable_position_count, keep_searching, tot_num_kmers_to_search);
        }

        // UPDATE MEAN
        const int64_t old_mean {mean};
        mean = (binary_search_boundaries[current_priority_offset].first + binary_search_boundaries[current_priority_offset].second) >> 1;
        if (mean == old_mean){
            int64_t new_pos = find_closest_valid_skmer_in_span<kuint>(manip, list, mean, binary_search_boundaries[current_priority_offset].first, binary_search_boundaries[current_priority_offset].second, query_start_position + current_priority_offset);
            if (new_pos < 0){
                // there are no positions left, flag as not found and continue
                km::sortedlist::util::setFalse(keep_searching[current_priority_offset]);
                num_kmers_to_search--;
                continue;
            }
            mean = (uint64_t)new_pos;
        }

        // Software-prefetch the two binary-search children of `mean` for the priority offset.
        // The next probe is (almost always) one of them, so issuing the record loads now hides
        // their memory latency: at large N / long-record workloads the bucket working set spills
        // the caches and each probe is otherwise an L3 miss (the dominant remaining query cost).
        {
            const int64_t plo {binary_search_boundaries[current_priority_offset].first};
            const int64_t phi {binary_search_boundaries[current_priority_offset].second};
            if (plo <= phi) {
                __builtin_prefetch(&list.pair_at((plo + mean) >> 1), 0, 1);
                __builtin_prefetch(&list.pair_at((mean + phi) >> 1), 0, 1);
            }
        }

        // COMPUTE POSITION TO UPDATE FOR BINARY SEARCH
        searchable_position_count = km::sortedlist::util::update_searchable_positions(mean, keep_searching, binary_search_boundaries, positions_to_search, tot_num_kmers_to_search);

        auto [queried_start_position, queried_end_position] = manip.valid_kmer_bounds_of(list.pref(mean), list.suff(mean));

#if SKLIB_QUERY_OPT >= 2
        if constexpr (sizeof(kuint) >= km::sortedlist::util::QUERY_XOR_MIN_STORE_BYTES) {
            // XOR shared-high-bit short-circuit. The active in-range columns are the contiguous
            // ascending slice [lo,hi) of positions_to_search whose absolute position falls in
            // list[mean]'s valid k-mer window (positions_to_search is built ascending, and the window
            // is an interval, so they are contiguous). S = Ma&Mb and V = Ma^Mb of the two extreme
            // columns' masks are, by the monotone sliding-window mask geometry, the bits shared by /
            // differing across ALL active masks. If D = query^list[mean] differs inside the shared
            // region (Dhi>Dlo), the highest differing bit is common to every active column, so they
            // all compare the same way and none can be equal — resolve them with ONE compare3.
            uint64_t lo {0};
            while (lo < searchable_position_count &&
                   query_start_position + positions_to_search[lo] < queried_start_position) ++lo;
            uint64_t hi {searchable_position_count};
            while (hi > lo &&
                   query_start_position + positions_to_search[hi - 1] > queried_end_position) --hi;
            if (lo < hi) {
                const auto& Ma {manip.kmer_mask(query_start_position + positions_to_search[lo])};
                const auto& Mb {manip.kmer_mask(query_start_position + positions_to_search[hi - 1])};
                const auto S {Ma & Mb};
                const auto Vd {Ma ^ Mb};
                const auto D {query.m_pair ^ list.pair_at(mean)};
                if ((D & S) > (D & Vd)) {
                    const int dir {(query.m_pair & S).compare3(list.pair_at(mean) & S)};   // != 0
                    for (uint64_t i {lo}; i < hi; ++i) {
                        const uint64_t offset {positions_to_search[i]};
                        if (dir < 0) binary_search_boundaries[offset].second = mean - 1;
                        else         binary_search_boundaries[offset].first  = mean + 1;
                        if (binary_search_boundaries[offset].first > binary_search_boundaries[offset].second) {
                            km::sortedlist::util::setFalse(keep_searching[offset]);
                            num_kmers_to_search--;
                        }
                    }
                    continue;
                }
            }
        }
#endif
        for(uint64_t i {0}; i < searchable_position_count; i++){
            const uint64_t offset {positions_to_search[i]};
            current_searched_position_in_skmer = query_start_position + offset;
            if(current_searched_position_in_skmer >= queried_start_position && current_searched_position_in_skmer <= queried_end_position){

#if SKLIB_QUERY_OPT >= 1
                int kmer_comparison;
                if constexpr (sizeof(kuint) >= km::sortedlist::util::QUERY_XOR_MIN_STORE_BYTES)
                    kmer_comparison = qk[offset].compare3(manip.masked_kmer_of(list.pair_at(mean), current_searched_position_in_skmer));
                else
                    kmer_comparison = manip.kmer_compare_of(query.m_pair, list.pair_at(mean), current_searched_position_in_skmer);
#else
                const int kmer_comparison {manip.kmer_compare_of(query.m_pair, list.pair_at(mean), current_searched_position_in_skmer)};
#endif
                if (kmer_comparison == 0){
                    // FOUND. SET RESULT TO TRUE, KEEP_SEARCHING TO FALSE, UPDATE PRIORITY POSITION IF NECESSARY
                    km::sortedlist::util::setTrue(result[offset]);
                    km::sortedlist::util::setFalse(keep_searching[offset]);
                    num_kmers_to_search--;
                    if (current_searched_position_in_skmer == current_priority_offset){
                        current_priority_offset = km::sortedlist::util::get_new_priority_value(current_priority_offset, positions_to_search, searchable_position_count, keep_searching, tot_num_kmers_to_search);
                    }
                    continue;
                }
                else if (kmer_comparison < 0){
                    // UPDATE BINARY SEARCH UPPER BOUNDARY FOR THIS POSITION
                    binary_search_boundaries[offset].second = mean - 1;
                }
                else{
                    // UPDATE BINARY SEARCH LOWER BOUNDARY FOR THIS POSITION
                    binary_search_boundaries[offset].first = mean + 1;
                }
                if (binary_search_boundaries[offset].first > binary_search_boundaries[offset].second) {
                    km::sortedlist::util::setFalse(keep_searching[offset]);
                    num_kmers_to_search--;
                }
            }
        }
    }

    out.assign(result, result + tot_num_kmers_to_search);
}

// Wrapper returning a fresh vector (in-RAM list path and single-query callers).
template<typename kuint, typename View>
inline std::vector<uint8_t> search_kmers_in_span(
    const SkmerManipulator<kuint>& manip, const View& list,
    const Skmer<kuint>& query, int64_t span_lo = 0, int64_t span_hi = -1)
{
    std::vector<uint8_t> out;
    search_kmers_in_span_into<kuint>(manip, list, query, out, span_lo, span_hi);
    return out;
}

// Back-compatible overloads taking a plain Skmer array (in-RAM list, tests).
template<typename kuint>
inline void search_kmers_in_span_into(
    const SkmerManipulator<kuint>& manip, const Skmer<kuint>* list, const int64_t list_size,
    const Skmer<kuint>& query, std::vector<uint8_t>& out,
    int64_t span_lo = 0, int64_t span_hi = -1)
{
    search_kmers_in_span_into<kuint>(manip, SkmerAos<kuint>{list, list_size}, query, out, span_lo, span_hi);
}

template<typename kuint>
inline std::vector<uint8_t> search_kmers_in_span(
    const SkmerManipulator<kuint>& manip, const Skmer<kuint>* list, const int64_t list_size,
    const Skmer<kuint>& query, int64_t span_lo = 0, int64_t span_hi = -1)
{
    return search_kmers_in_span<kuint>(manip, SkmerAos<kuint>{list, list_size}, query, span_lo, span_hi);
}

// VIRTUAL SUPERKMER CLASS
template<typename kuint>
struct Virtual_skmer {
    Skmer<kuint> skmer;
    // Index of the last enumerated super-k-mer merged into this virtual skmer.
    // It indexes the per-bucket (or whole-input, in-RAM path) enumeration, whose
    // size is far below 2^32, so 32 bits suffice and drop sizeof from 40 to 32
    // bytes (the 8-byte alignment floor) — shrinking the two ping-pong merge
    // buffers by 20%. Kept inline (not a parallel side-array) so the merge keeps
    // its locality.
    uint32_t last_id;
    bool expandable;

    Virtual_skmer() : skmer(), last_id(0), expandable(true) {}

    Virtual_skmer(km::Skmer<kuint>& passed_skmer, SkmerManipulator<kuint>& m_manip, uint64_t kmer_pos, uint64_t id_value)
        : skmer(m_manip.get_skmer_of_kmer(passed_skmer,kmer_pos)), last_id(id_value) {}

    Virtual_skmer(km::Skmer<kuint>::pair kmer, uint16_t prefix, uint16_t suffix, uint64_t id_value)
        : skmer(kmer, prefix, suffix), last_id(id_value), expandable(true) {}
    Virtual_skmer(km::Skmer<kuint>& passed_skmer, uint64_t id_value)
        : skmer(passed_skmer), last_id(id_value), expandable(true) {}
    Virtual_skmer(km::Skmer<kuint>&& passed_skmer, uint64_t id_value)
        : skmer(passed_skmer), last_id(id_value), expandable(true) {}

    bool operator==(const Virtual_skmer& other) const {
        return (skmer == other.skmer &&
                last_id == other.last_id);
    }

    friend std::ostream& operator<<(std::ostream& os, const Virtual_skmer<kuint>& vs)
    {
        os << vs.skmer << " last_id:" << vs.last_id;
        return os;
    }

    void inline add_kmer(std::vector<Skmer<kuint> > const & skmer_enumeration, SkmerManipulator<kuint>& m_manip, uint64_t skmer_id, uint64_t kmer_pos){
        using kpair = typename Skmer<kuint>::pair;
        // Free the nucleotide slot in the skmer to accomodate the nucleotide associated with the kmer
        // As it would contain 1s in not used slots
        m_manip.clean_nucleotide_position_skmer(this->skmer, kmer_pos + m_manip.k - 1);
        // Extract the nucleotide from the "contigous" corresponding skmer
        kpair nucleotide {m_manip.extract_nucleotide(skmer_enumeration[skmer_id],kmer_pos + m_manip.k - 1)};
        // Add the nucleotide by OR logical operation
        this->skmer.m_pair.m_value[0] |= nucleotide.m_value[0];
        this->skmer.m_pair.m_value[1] |= nucleotide.m_value[1];
        // HANDLING PREFIX / SUFFIX
        assert(this->skmer.m_suff_size < (2 * m_manip.k - m_manip.m + 1)/2 );
        this->skmer.m_suff_size += 1;
        return;
    }

};

// VIRTUAL SUPERKMER LIST CLASS
template<typename kuint> class VirtualSkmerSerializer;

template<typename kuint>
class SortedVirtualSkmerList {
    using LList = std::vector<Virtual_skmer<kuint>>;
    using overlap = std::pair<uint64_t, uint64_t>;

    public:

    // Constructor with manipulator. `b` (quotient bits) is forwarded to the manipulator so the
    // virtual-skmer build can re-compact records already truncated to a quotiented storage width
    // (b>0): generate_sorted_list_from_enumeration then drives kmer_compare/get_skmer_of_kmer on the
    // truncated masks. b defaults to 0 (full-width, unchanged behaviour for every existing caller).
    SortedVirtualSkmerList(uint64_t k, uint64_t m, uint64_t b = 0) : m_manip(k, m, b) {}

    void print_list() const{
        km::sortedlist::util::print_vector(m_skmer_list);
    }

    // `greedy_chain`: select compatible overlaps with the patience-sort chain (greedy_chaining) instead
    // of the Fenwick-tree colinear_chaining. Both return a maximum chain (equally compact result), but
    // greedy is faster; its different tie-breaking can change the super-k-mer packing, so it is opt-in
    // for the set-operation re-compaction (correctness = represented k-mer set). Default false keeps
    // construction's exact, test-pinned behaviour.
    void generate_sorted_list_from_enumeration(std::vector<Skmer<kuint> > const & skmer_enumeration,
                                               bool greedy_chain = false,
                                               const std::vector<uint64_t>* col_offsets = nullptr) {
        // initialize columns ids, sliding window of column ids, vectors to store overlaps
        uint64_t right_column_position {0};
        uint64_t left_column_position {0};
        km::sortedlist::util::SlidingWindow window;
        // Members, not locals: this routine runs once per bucket (thousands of them) and the chain
        // buffers were rebuilt from scratch each time — candidate_overlaps grew from zero on every
        // bucket, and valid_overlaps was re-declared INSIDE the column loop (below), so every column
        // of every bucket allocated a fresh result. perf put ~9.6% of a materializing set op in
        // vector reallocation on this path. Reused buffers keep the exact same contents.
        std::vector<overlap>& candidate_overlaps = m_candidate_overlaps;
        std::vector<overlap>& valid_overlaps = m_valid_overlaps;

        // Per-column valid-id list. The generic path (sort_column) re-scans the WHOLE enumeration for
        // each column (has_valid_kmer x n, the dominant recompaction cost — ~6% at k=31, ~22% at
        // k=63). When the caller already knows the column layout — the set-op re-compaction feeds a
        // column-grouped, per-column sorted+distinct enumeration and passes its prefix-sum offsets —
        // column `pos`'s ids are exactly the contiguous range [off[pos], off[pos+1]); the scan,
        // is_sorted and unique passes are all redundant and skipped. Produces the SAME ids sort_column
        // would for that input (ascending index == ascending k-mer, no duplicates), so the result is
        // byte-identical.
        // Without a caller-supplied layout (construction), the per-column valid-id lists come from a
        // column CSR built ONCE over the enumeration instead of re-scanning the whole enumeration for
        // each of the k-m+1 columns. See build_enumeration_csr / sort_column_from_csr: the slice is
        // the same ascending-id list sort_column's scan produced, so the sort/unique below sees
        // identical input and the output is byte-identical.
        if (!col_offsets)
            build_enumeration_csr(skmer_enumeration, m_manip.k - m_manip.m + 1);
        auto column_ids = [&](uint64_t pos) -> std::vector<uint64_t> {
            if (col_offsets) {
                const uint64_t lo {(*col_offsets)[pos]}, hi {(*col_offsets)[pos + 1]};
                std::vector<uint64_t> ids(hi - lo);
                std::iota(ids.begin(), ids.end(), lo);
                return ids;
            }
            return sort_column_from_csr(skmer_enumeration, pos);
        };

        // 0 - sort the column ids based on kmers of the first column
        window.slide(column_ids(right_column_position));
        // cout << "order col " << 0 << "\t";
        // for (const auto& x : window.right())
        //     cout << x << ",";
        // cout << endl;
        right_column_position++;

        LList vskmer_list;
        // SkmerPrettyPrinter<kuint> pp {5, 2};

        vskmer_list.reserve(window.right().size());
        for(const uint64_t el: window.right()){
            vskmer_list.emplace_back(m_manip.get_skmer_of_kmer(skmer_enumeration[el],0),el);
        }

        // cout << "VSkmer List " << 0 << endl;
        // for (const Virtual_skmer<kuint>& vskm : vskmer_list){
        //         pp << vskm.skmer;
        //         cout << pp << " last_id:" << vskm.last_id << endl;
        //         // cout << vskm << endl;
        //     }
        // cout << endl << endl;

        // while there are columns, compute the next column, compute valid overlaps, merge them into VirtualSkmer
        while(right_column_position <= m_manip.k - m_manip.m ){
            // 1 - sort the column ids based on kmers
            window.slide(column_ids(right_column_position));
            // cout << "order col " << right_column_position << "\t";
            // for (const auto& x : window.right())
            //     cout << x << ",";
            // cout << endl;

            // 2 - compute candidate overlaps for a pair of columns (into the reused buffer)
            get_candidate_overlaps(skmer_enumeration, left_column_position, window.left(), window.right(), candidate_overlaps);
            // cout << "candidate overlaps for " << right_column_position << "\t";
            // for (const auto& o : candidate_overlaps)
            //     cout << "(" << o.first << ";" << o.second << ") , ";
            // cout << endl;

            // 3 - get valid overlaps using colinear chaining (into the reused buffer)
            if(candidate_overlaps.size() != 0){
                if (greedy_chain)
                    km::chaining::greedy_chaining_into(candidate_overlaps.begin(), candidate_overlaps.end(),
                                                       valid_overlaps, m_greedy_scratch);
                else
                    valid_overlaps = km::chaining::colinear_chaining(candidate_overlaps.begin(), candidate_overlaps.end());
            }
            else { valid_overlaps.clear(); }
            // cout << "valid overlaps for " << right_column_position << "\t";
            // for (const auto& o : valid_overlaps)
            //     cout << "(" << o.first << ";" << o.second << ") , ";
            // cout << endl;


            // 4 - reconcile kmers by merging columns
            merge_LList_column(skmer_enumeration, vskmer_list, window.left(), window.right(), valid_overlaps, right_column_position);
            // cout << "VSkmer List " << right_column_position << endl;
            // for (const Virtual_skmer<kuint>& vskm : vskmer_list) {
            //     pp << vskm.skmer;
            //     cout << pp << " last_id:" << vskm.last_id << " expandable: " << vskm.expandable << endl;
            //     // cout << vskm << endl;
            // }
            // cout << endl;

            // go to next iteration
            left_column_position = right_column_position;
            right_column_position++;
            
            // cout << endl;
        }

        // Clear any prior content so the instance can be reused across many enumerations (the set-op
        // re-compaction reuses one object per bucket instead of allocating a fresh one each time). A
        // fresh instance starts empty, so this is a no-op for every existing single-use caller.
        m_skmer_list.clear();
        m_skmer_list.reserve(vskmer_list.size());

        for(km::sortedlist::Virtual_skmer<kuint>& vskmer: vskmer_list){
            m_skmer_list.emplace_back(std::move(vskmer.skmer));
        }

    }

    // Thin wrapper over the shared span search on the whole in-RAM list.
    std::vector<uint8_t> query_skmer(const Skmer<kuint> query) const{
        return km::sortedlist::search_kmers_in_span<kuint>(
            m_manip, m_skmer_list.data(), static_cast<int64_t>(m_skmer_list.size()), query);
    }

    // Query a group of super-k-mers, one after another, returning per-skmer results.
    std::vector<std::vector<uint8_t>> query_skmer_batch(std::vector<Skmer<kuint>> query_skmers) const{
        std::vector<std::vector<uint8_t>> result(query_skmers.size());
        for (size_t i {0}; i < query_skmers.size(); ++i)
            result[i] = query_skmer(query_skmers[i]);
        return result;
    }

    void query(const std::string filename, std::ostream& os = std::cout) {
        constexpr uint64_t MAX_INGESTED_SKMER {4096};
        // Enumerate super-k-mers from the file and query them one after another,
        // flushing results in bounded groups to keep memory flat.
        km::FileSkmerator<kuint> file_skmerator {m_manip, filename};

        std::vector<km::Skmer<kuint>> buffer;
        buffer.reserve(MAX_INGESTED_SKMER);

        for (km::Skmer<kuint> const skmer : file_skmerator){
          buffer.emplace_back(skmer);
          if (buffer.size() == MAX_INGESTED_SKMER){
            km::sortedlist::util::print_query_results(query_skmer_batch(buffer), os);
            buffer.clear();
          }
        }

        // taking care of the last elements, if present
        if (!buffer.empty())
          km::sortedlist::util::print_query_results(query_skmer_batch(buffer), os);
    }

    void add_list(std::vector<Skmer<kuint>>&  list){
        m_skmer_list = list;
    }

    // Getter for the list
    const std::vector<Skmer<kuint>>& get_list() const {
        return m_skmer_list;
    }

    // Move the list out, leaving the instance empty (the next generate_sorted_list_from_enumeration
    // clears+refills it anyway). Lets a caller take ownership of the result without copying — used by
    // the parallel set-op to hand each bucket's payload to the ordered writer.
    std::vector<Skmer<kuint>> take_list() {
        return std::move(m_skmer_list);
    }

    // Size getter
    size_t size() const {
        return m_skmer_list.size();
    }

    uint64_t k() const { return m_manip.k; }
    uint64_t m() const { return m_manip.m; }

    ~SortedVirtualSkmerList() = default;

    // Move constructor
    SortedVirtualSkmerList(SortedVirtualSkmerList&& other) noexcept = default;

    // Move assignment
    SortedVirtualSkmerList& operator=(SortedVirtualSkmerList&& other) noexcept = default;


    private:
    friend class VirtualSkmerSerializer<kuint>;
    friend class SortedVirtualSkmerListTest;

    // KMER SORTING
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, SortingColumnNoValidKmer1);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, SortingColumnNoValidKmer2);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, SortingColumnNoValidKmer3);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, SortingColumnNoValidKmer4);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, SingleKmerSorting);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, SingleKmerSorting2);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, SingleKmerSortingAndUnique);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, SingleKmerSortingReversed);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, ThreeKmerSorting);

    // OVERLAP DETECTION
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, GetCandidateOverlapNoOverlap);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, GetCandidateOverlap1Overlap);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, GetCandidateOverlap1Left2Right);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, GetCandidateOverlap2Left1Right);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, GetCandidateOverlap2Left2RightParallel);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, GetCandidateOverlap2Left2RightCrossed);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, GetCandidateOverlap2Left2RightCrossed1);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, GetCandidateOverlap2Left2RightCrossed2);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, GetCandidateOverlap2Left2RightCrossed3);

    // LISTS MERGING
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, MergeColumnFromEmpty1);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, MergeColumnFromEmpty2);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, MergeLeftRightColumnElements1);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, MergeLeftRightColumnsElements2);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, AddRightColumnElement);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, AddLeftColumnElement);
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, NoElementPointed);

    // QUERY - BINARY SEARCH HELPERS
    FRIEND_TEST(SortedVirtualSkmerListPrivateTest, FindClosestValidSkmerUnderflow);

    SkmerManipulator<kuint> m_manip;
    std::vector<Skmer<kuint>> m_skmer_list;           // Final storage, I do not need the uint in the virtual skmer
    LList m_merge_scratch;                            // Reused merge target (ping-pong with the working list)
    // Reused scratch for get_candidate_overlaps' hash join (array-based chaining over the right
    // column's overlap (k-1)-mer keys), so the join is O(R+L) with no per-column sort / binary search.
    std::vector<typename Skmer<kuint>::pair> m_gco_keys;   // right column's overlap keys (parallel to right_column)
    std::vector<int64_t> m_gco_head;                       // hash bucket -> first right index in its chain, or -1
    std::vector<int64_t> m_gco_next;                       // right index -> next index in the same chain, or -1
    // Column CSR over the enumeration (build_enumeration_csr): column c's valid ids are
    // m_csr_idx[m_csr_off[c] .. m_csr_off[c+1]). Members so the buffers are reused across the
    // buckets a single compactor processes instead of being reallocated per bucket.
    std::vector<uint32_t> m_csr_off;
    std::vector<uint32_t> m_csr_idx;
    struct KeyId { typename Skmer<kuint>::pair key; uint32_t id; };
    std::vector<KeyId> m_keybuf;                           // reused (key, id) sort buffer
    std::vector<uint32_t> m_csr_cur;                       // placement cursors (pass 2)
    std::vector<int64_t>  m_csr_diff;                      // per-column count difference array (pass 1)
    // Overlap/chain buffers, reused across every column of every bucket (see
    // generate_sorted_list_from_enumeration): they used to be locals rebuilt per bucket / per column.
    std::vector<overlap> m_candidate_overlaps;
    std::vector<overlap> m_valid_overlaps;
    km::chaining::GreedyScratch m_greedy_scratch;

    private:

    /** Column CSR over the whole enumeration: on return, the ids valid at column `c` are
     * m_csr_idx[m_csr_off[c] .. m_csr_off[c+1]) in ascending order.
     *
     * A record carries a k-mer at exactly the contiguous column interval get_valid_kmer_bounds
     * returns (has_valid_kmer(sk, c) is literally `start <= c && c <= end` on those bounds), so one
     * pass over the enumeration determines every column's membership. The previous code instead
     * re-scanned the WHOLE enumeration once per column, testing has_valid_kmer on every record:
     * O(n * ncols) record touches, i.e. n*ncols*sizeof(Skmer) bytes of traffic (48 B x 33 columns
     * at k=63). perf put sort_column at 11.1% (k=31) / 11.7% (k=63) of construct wall time. The CSR
     * touches each record once and then writes one uint32 per (record, column) pair: ~180 B/record
     * instead of ~1584 B/record at k=63.
     *
     * Counts come from a difference array (+1 at `start`, -1 past `end`, then a prefix sum) so the
     * count pass is O(1) per record rather than O(columns spanned). Buffers are members, reused
     * across the buckets one compactor processes.
     **/
    void build_enumeration_csr(std::vector<Skmer<kuint>> const& enumeration, uint64_t ncols) {
        const size_t n {enumeration.size()};
        m_csr_diff.assign(ncols + 1, 0);
        for (size_t i {0}; i < n; ++i) {
            const auto [s, e] {m_manip.get_valid_kmer_bounds(enumeration[i])};
            if (e < s) continue;                    // no valid k-mer (unsigned: a wrapped s>e is skipped)
            const uint64_t hi {e < ncols ? e : ncols - 1};
            ++m_csr_diff[s];
            --m_csr_diff[hi + 1];
        }
        m_csr_off.assign(ncols + 1, 0);
        int64_t running {0};
        for (uint64_t c {0}; c < ncols; ++c) {
            running += m_csr_diff[c];
            m_csr_off[c + 1] = m_csr_off[c] + static_cast<uint32_t>(running);
        }
        m_csr_idx.resize(m_csr_off[ncols]);
        m_csr_cur.assign(m_csr_off.begin(), m_csr_off.end() - 1);
        for (size_t i {0}; i < n; ++i) {
            const auto [s, e] {m_manip.get_valid_kmer_bounds(enumeration[i])};
            if (e < s) continue;
            for (uint64_t c {s}; c <= e && c < ncols; ++c) m_csr_idx[m_csr_cur[c]++] = static_cast<uint32_t>(i);
        }
    }

    /** sort_column's result for column `pos`, taken from the prebuilt CSR slice instead of a fresh
     * scan. The slice holds exactly the ids sort_column's first pass collected, in the same
     * ascending order, so the is_sorted / sort / unique steps below are the untouched originals and
     * the returned vector is identical element for element. **/
    std::vector<uint64_t> sort_column_from_csr(std::vector<Skmer<kuint>> const& enumeration, uint64_t pos) {
        const uint32_t lo {m_csr_off[pos]}, hi {m_csr_off[pos + 1]};
        const uint32_t n {hi - lo};
        // Sort on PRE-EXTRACTED keys rather than through kmer_compare. The old comparator masked
        // BOTH operands on every comparison and made two random accesses into the enumeration
        // (24-72 B records, scattered) — O(n log n) cache-missing indirections per column. Extracting
        // masked_kmer once per element up front turns the sort into a scan over one contiguous array.
        //
        // Byte-identical by construction, not by luck: element i of the key array corresponds to
        // element i of the old id array, and the two comparators return the same boolean for
        // corresponding elements, so introsort executes the same comparisons and the same swaps and
        // produces the same permutation — including how it resolves equal keys, which matters
        // because std::unique below keeps the first of each equal run and that id becomes a
        // virtual skmer's last_id.
        m_keybuf.resize(n);
        for (uint32_t i {0}; i < n; ++i) {
            const uint32_t id {m_csr_idx[lo + i]};
            m_keybuf[i] = { m_manip.masked_kmer(enumeration[id], pos), id };
        }
        const auto key_less = [](const KeyId& a, const KeyId& b){ return a.key < b.key; };
        if (!std::is_sorted(m_keybuf.begin(), m_keybuf.end(), key_less))
            std::sort(m_keybuf.begin(), m_keybuf.end(), key_less);
        auto last = std::unique(m_keybuf.begin(), m_keybuf.end(),
            [](const KeyId& a, const KeyId& b){ return a.key == b.key; });
        std::vector<uint64_t> valid_skmer_ids(static_cast<size_t>(last - m_keybuf.begin()));
        for (size_t i {0}; i < valid_skmer_ids.size(); ++i) valid_skmer_ids[i] = m_keybuf[i].id;
        return valid_skmer_ids;
    }

    /** Sorts skmer ids based on the kmers they contain at a given positon.
     * @param start start_position in the skmer generator
     * @param end end_positon in the skmer generator
     * @param kmer_pos position of the kmer in the skmer (column position)
     * @return a vector of Virtual superkmer ids (if no kmer, no skmer id)
     *
     * Reference implementation, pinned by the SortingColumn* tests. The construction path takes the
     * equivalent CSR route above (sort_column_from_csr); this one keeps the straightforward
     * per-column scan.
     **/
    template <class It>
    std::vector<uint64_t> sort_column(It start, It end, uint64_t kmer_pos){
        // Accessing and comparing kmers in skmers (less than) is done by kmer_lt_kmer of skmermanipulator
        // 1st pass over the column: check which skmers are ok to be processed
        // Check if the first skmer has a kmer in this position
        std::vector<uint64_t> valid_skmer_ids;
        uint64_t sk_id = 0;

        //Iterating over the range [start, end)
        for(It skmer = start; skmer != end; ++skmer)
        {
            if (m_manip.has_valid_kmer(*skmer, kmer_pos)){
                valid_skmer_ids.push_back(sk_id);
            }
            sk_id++;
        }

        // 2nd pass over the column: return ordered list
        // For every "column" i.e. possible kmer in the skmer size
        // For every skmer that has a kmer in that column.
        // Skip the sort when the ids are already in k-mer order — the set-op re-compaction feeds an
        // enumeration grouped by column where each block is emitted in merge (sorted) order, so this
        // O(n) is_sorted check replaces an O(n log n) sort on that path. Construction's enumeration is
        // not pre-sorted per column, so the check fails there and the sort runs as before.
        const auto col_less = [this, kmer_pos, start](uint64_t id1, uint64_t id2){
            return m_manip.kmer_compare(*(start + id1), *(start + id2), kmer_pos) < 0;
        };
        if (!std::is_sorted(valid_skmer_ids.begin(), valid_skmer_ids.end(), col_less))
            std::sort(valid_skmer_ids.begin(), valid_skmer_ids.end(), col_less);

        // 3rd pass, remove k-mer duplicates
        auto last_value = std::unique(valid_skmer_ids.begin(), valid_skmer_ids.end(),
            [this, kmer_pos, start](uint64_t id1, uint64_t id2){
                return m_manip.kmer_compare(*(start + id1), *(start+id2), kmer_pos) == 0;
            });

        valid_skmer_ids.erase(last_value, valid_skmer_ids.end());

        return valid_skmer_ids;
    }

    // Hash a Skmer pair (an overlap (k-1)-mer key) to 64 bits, folding each kuint word so it works at
    // every store width (uint64 / __uint128 / kuint256). Collisions are resolved by comparing the full
    // key on the chain, so the hash only needs to spread.
    static size_t hash_kpair(typename Skmer<kuint>::pair const& k) {
        auto fold = [](kuint x) -> uint64_t {
            uint64_t h {static_cast<uint64_t>(x)};
            if constexpr (sizeof(kuint) > 8)
                for (size_t i {8}; i < sizeof(kuint); i += 8) { x >>= 64; h ^= static_cast<uint64_t>(x); }
            return h;
        };
        uint64_t h {(fold(k.m_value[0]) + 0x9E3779B97F4A7C15ULL) * 0xff51afd7ed558ccdULL};
        h ^= (fold(k.m_value[1]) + 0x9E3779B97F4A7C15ULL) * 0xc4ceb9fe1a85ec53ULL;
        h ^= h >> 33;
        return static_cast<size_t>(h);
    }

    /** Returns candidate overlaps between two columns of Virtual skmer ids
     * @param skmer_enumeration the enumeration of skmer from the iterator
     * @param left_position the "column" position: i.e. the starting point of leftmost kmer considered for the overlap
     * @param left_column the list of skmer_ids that have a valid kmer at the left position
     * @param right_column the list of skmer_ids that have a valid kmer at the left position + 1 (contigous one)
     * @return a vector of pairs of candidate overlaps between the two columns
     **/
    // Fills `candidate_overlaps` (cleared first; its capacity is reused across the k-m columns of a
    // bucket, so this per-column join no longer reallocates a fresh result vector each call — the
    // recompaction is the set-op/construction hotspot). Content is byte-identical to the previous
    // return-by-value form.
    void get_candidate_overlaps(std::vector<Skmer<kuint> > const & skmer_enumeration, uint64_t left_position, std::vector<uint64_t> const & left_column, std::vector<uint64_t> const & right_column, std::vector<overlap>& candidate_overlaps){
        using kpair = typename Skmer<kuint>::pair;

        candidate_overlaps.clear();
        const size_t R {right_column.size()};
        const size_t L {left_column.size()};
        if (R == 0 || L == 0) return;

        // Join the two columns on their shared overlap (k-1)-mer (key = extract_prefix_suffix at
        // left_position+1) with an array-based chaining hash instead of a sort + per-left binary
        // search: O(R+L) rather than O((R+L)·log R) — the previous get_candidate_overlaps was ~40 %
        // of the union (the sort + lower_bound both hammer the wide pair compare). The old per-key
        // std::unordered_map blew up peak RAM on repeat-rich buckets; this is two flat int arrays
        // (head/next, O(R), reused across columns). Both colinear_chaining and greedy_chaining sort
        // their input, so this (different) emit order selects the SAME chain — byte-identical output
        // for construction and set-ops alike.
        m_gco_keys.resize(R);
        for (size_t j {0}; j < R; ++j) {
            assert(right_column[j] < skmer_enumeration.size());
            m_gco_keys[j] = m_manip.extract_prefix_suffix(skmer_enumeration[right_column[j]], left_position + 1);
        }
        size_t cap {1};
        while (cap < (R << 1)) cap <<= 1;                 // power-of-two table, load factor < 0.5
        const size_t mask {cap - 1};
        m_gco_head.assign(cap, -1);
        m_gco_next.resize(R);
        for (size_t j {0}; j < R; ++j) {
            const size_t h {hash_kpair(m_gco_keys[j]) & mask};
            m_gco_next[j] = m_gco_head[h];
            m_gco_head[h] = static_cast<int64_t>(j);
        }

        for (size_t suffix_pos {0}; suffix_pos < L; ++suffix_pos) {
            assert(left_column[suffix_pos] < skmer_enumeration.size());
            const kpair key {m_manip.extract_prefix_suffix(skmer_enumeration[left_column[suffix_pos]], left_position + 1)};
            for (int64_t j {m_gco_head[hash_kpair(key) & mask]}; j >= 0; j = m_gco_next[static_cast<size_t>(j)])
                if (m_gco_keys[static_cast<size_t>(j)] == key)
                    candidate_overlaps.emplace_back(suffix_pos, static_cast<uint64_t>(j));
        }
    }

    // Thin wrapper over the shared span helper, kept for the in-RAM list and its tests.
    int64_t find_closest_valid_skmer(const uint64_t position_in_list, const uint64_t minimum, const uint64_t maximum, const uint64_t kmer_position_in_skmer) const{
        return km::sortedlist::find_closest_valid_skmer_in_span<kuint>(
            m_manip, SkmerAos<kuint>{m_skmer_list.data(), static_cast<int64_t>(m_skmer_list.size())},
            position_in_list, minimum, maximum, kmer_position_in_skmer);
    }

    // Take a pair of Virtual skmer columns (their position), the valid overlaps from the colinear chaining, the skmers in input. It outputs a linked-list of Virtual skmers

    /** Returns the linked list resulting in the merging of the 2 columns
     * @param skmer_enumeration the enumeration of skmer from the iterator
     * @param list the linked list of skmers that have a valid kmer at the left position
     * @param column the list of skmers that have a valid kmer at the left position + 1 (contigous one)
     * @param valid_overlaps the list of overlaps between kmers of the two columns produced by the colinear chaining
     * @param column_pos the position of the column being introduced in the linked_list
     * @return a vector of pairs of candidate overlaps between the two columns
     **/
    void merge_LList_column(std::vector<Skmer<kuint>> const & skmer_enumeration,
                       std::vector<Virtual_skmer<kuint>>& list,
                       std::vector<uint64_t> const & left_column, // BUG here ? Remaining of old version ?
                       std::vector<uint64_t> const & column,
                       std::vector<overlap> const & valid_overlaps,
                       uint64_t const column_pos)
{
    assert(column_pos <= (m_manip.k - m_manip.m));

    // Merge into a reused scratch buffer (ping-pong): we read from `list` and
    // write to `m_merge_scratch`, then swap. Reusing the member buffer across
    // all k-m columns avoids reallocating a list-sized buffer each column,
    // which otherwise churns RSS and fragments the heap.
    LList& merged = m_merge_scratch;
    merged.clear();
    merged.reserve(list.size() + column.size());

    size_t list_idx = 0;
    size_t col_idx = 0;
    size_t overlap_idx = 0;

    // Main merge loop
    while (list_idx < list.size() && col_idx < column.size() &&
           overlap_idx < valid_overlaps.size()) {

        bool is_left = list[list_idx].expandable and (list[list_idx].last_id == left_column[valid_overlaps[overlap_idx].first] );
        bool is_right = (column[col_idx] == column[valid_overlaps[overlap_idx].second] );

        if (is_left && is_right) {
            // CASE A: Both elements are in overlap - merge
            list[list_idx].add_kmer(skmer_enumeration, m_manip, column[col_idx], column_pos);
            list[list_idx].last_id = column[col_idx];
            merged.push_back(std::move(list[list_idx]));
            list_idx++;
            col_idx++;
            overlap_idx++;
        }
        else if (is_left) {
            // CASE B: Only list element in overlap - emit column element,
            // keep list element pending against the same overlap entry.
            assert(column[col_idx] < skmer_enumeration.size());
            auto skmer = m_manip.get_skmer_of_kmer(skmer_enumeration[column[col_idx]], column_pos);
            merged.emplace_back(
                skmer.m_pair,
                skmer.m_pref_size,
                skmer.m_suff_size,
                column[col_idx]
            );
            col_idx++;
        }
        else if (is_right) {
            // CASE C: Only column element in overlap - advance list
            // Close the skmer
            list[list_idx].expandable = false;
            merged.push_back(std::move(list[list_idx]));
            list_idx++;
        }
        else {
            // CASE D: Neither in overlap - compare and emit smaller
            assert(column[col_idx] < skmer_enumeration.size());
            auto col_skmer = m_manip.get_skmer_of_kmer(
                skmer_enumeration[column[col_idx]], column_pos);

            if (list[list_idx].skmer <= col_skmer) {
                // Close the skmer
                list[list_idx].expandable = false;
                merged.push_back(std::move(list[list_idx]));
                list_idx++;
            } else {
                merged.emplace_back(
                    col_skmer.m_pair,
                    col_skmer.m_pref_size,
                    col_skmer.m_suff_size,
                    column[col_idx]
                );
                col_idx++;
            }
        }
    }

    // Every list element passed through below is NOT extended at column_pos, so it is closed, as in
    // CASE C / CASE D above. Leaving it expandable is a bug: one raw super-k-mer contributes k-mers to
    // several columns under the SAME enumeration id, so a later column's overlap whose left id is
    // that id would match this stale record (is_left compares last_id only) before the record that
    // really ends at the left column, extend it past a gap and leave it at a list position that is no
    // longer sorted for its new columns. The k-mer set stays exact, but the per-column sorted
    // invariant breaks, so set-op merges miss shared k-mers (seen on ocean k=63 --buckets 262144).
    // Handle remaining elements when overlaps are exhausted but both lists have elements
    while (list_idx < list.size() && col_idx < column.size()) {
        assert(column[col_idx] < skmer_enumeration.size());
        auto col_skmer = m_manip.get_skmer_of_kmer(
            skmer_enumeration[column[col_idx]], column_pos);

        if (list[list_idx].skmer <= col_skmer) {
            list[list_idx].expandable = false;
            merged.push_back(std::move(list[list_idx]));
            list_idx++;
        } else {
            merged.emplace_back(
                col_skmer.m_pair,
                col_skmer.m_pref_size,
                col_skmer.m_suff_size,
                column[col_idx]
            );
            col_idx++;
        }
    }

    // Append any remaining column elements
    while (col_idx < column.size()) {
        assert(column[col_idx] < skmer_enumeration.size());
        auto skmer = m_manip.get_skmer_of_kmer(skmer_enumeration[column[col_idx]], column_pos);
        merged.emplace_back(
            skmer.m_pair,
            skmer.m_pref_size,
            skmer.m_suff_size,
            column[col_idx]
        );
        col_idx++;
    }

    // Append any remaining list elements (not extended at column_pos either: close them)
    while (list_idx < list.size()) {
        list[list_idx].expandable = false;
        merged.push_back(std::move(list[list_idx]));
        list_idx++;
    }

    // Hand the merged result back to the caller and keep the now-stale `list`
    // storage as the scratch buffer for the next column.
    std::swap(list, merged);
}

}; // end of my class


// VIRTUAL SUPERKMER LIST SERIALIZER
template<typename kuint>
class VirtualSkmerSerializer {
public:
    static void save(const SortedVirtualSkmerList<kuint>& list, const std::string& filename) {
        std::ofstream outFile(filename, std::ios::binary);

        if (outFile.fail()) {
            std::cerr << "Error opening file for writing: " << filename << std::endl;
            return outFile.close();
        }

        // VSKMER_4 header with a single bucket covering the whole list (lower bound 0). The record
        // width (this kuint) is recorded so the query side re-selects it; the in-RAM path never
        // quotients, so b = 0. Written inline with no seek, so non-seekable targets like
        // /dev/stdout still work.
        const uint64_t count = list.size();
        const uint64_t n_buckets = 1;
        const uint64_t store_width = sizeof(kuint);
        const uint64_t quotient_bits = 0;
        outFile.write(reinterpret_cast<const char*>(&km::sortedlist::util::ENDIANNESS_SANITY_INTEGER_V6), sizeof(uint64_t));
        outFile.write(reinterpret_cast<const char*>(&list.m_manip.k), sizeof(uint64_t));
        outFile.write(reinterpret_cast<const char*>(&list.m_manip.m), sizeof(uint64_t));
        outFile.write(reinterpret_cast<const char*>(&count), sizeof(uint64_t));
        outFile.write(reinterpret_cast<const char*>(&n_buckets), sizeof(uint64_t));
        outFile.write(reinterpret_cast<const char*>(&store_width), sizeof(uint64_t));
        outFile.write(reinterpret_cast<const char*>(&quotient_bits), sizeof(uint64_t));
        const BucketDirEntry only{0, count};
        outFile.write(reinterpret_cast<const char*>(&only), sizeof(BucketDirEntry));

        if (!outFile) {
            std::cerr << "Error writing header to file: " << filename << std::endl;
            return;
        }

        // Payload in the VSKMER_6 split layout (pairs, then size bytes).
        {
            std::string bytes;
            serialize_payload(list.m_skmer_list, bytes);
            if (!bytes.empty()) outFile.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
        }

        int went_good = outFile.good() ? true : false;
        if(!went_good){
            std::cerr << "Error in the writing of the skmer to disk to file: " << filename << std::endl;
        }
        return outFile.close();
    }

    // ---- Incremental binary serialization (VSKMER_4, bucketed) ----
    // Streams the payload out one minimizer bucket at a time without ever holding the whole
    // list in RAM. Header layout: MAGIC(8) + k(8) + m(8) + count(8) + n_buckets(8) +
    // store_width(8) + quotient_bits(8), then the per-bucket directory (n_buckets ×
    // BucketDirEntry), then the raw Skmer<store> payload in bucket-id order. The total count and
    // the directory are unknown when the header is written, so reserve them and patch at the end.
    // Requires a seekable (regular) file.
    static constexpr std::streamoff COUNT_OFFSET = 3 * sizeof(uint64_t);     // after magic, k, m
    // after magic, k, m, count, n_buckets, store_width, quotient_bits
    static constexpr std::streamoff DIRECTORY_OFFSET = 7 * sizeof(uint64_t);

    // Byte size of the header (everything before the skmer payload) for a bucket count.
    static std::streamoff header_bytes(uint64_t n_buckets) {
        return DIRECTORY_OFFSET +
               static_cast<std::streamoff>(n_buckets) * static_cast<std::streamoff>(sizeof(BucketDirEntry));
    }

    // store_width = record integer width in bytes (sizeof(kuint)); quotient_bits = b (top-b
    // φ-minimizer bits dropped from each record, implied by the bucket id).
    static void write_header(std::ofstream& out, uint64_t k, uint64_t m, uint64_t count,
                             uint64_t n_buckets, uint64_t store_width = sizeof(kuint),
                             uint64_t quotient_bits = 0) {
        out.write(reinterpret_cast<const char*>(&km::sortedlist::util::ENDIANNESS_SANITY_INTEGER_V6), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&k), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&m), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&count), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&n_buckets), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&store_width), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&quotient_bits), sizeof(uint64_t));
        // Reserve the directory; patch_directory() fills it once per-bucket counts are known.
        const std::vector<BucketDirEntry> placeholder(n_buckets, BucketDirEntry{0, 0});
        if (n_buckets)
            out.write(reinterpret_cast<const char*>(placeholder.data()),
                      static_cast<std::streamsize>(n_buckets * sizeof(BucketDirEntry)));
    }

    // VSKMER_6 payload for one bucket: the `n` interleaved pairs, then the `n` (prefix, suffix)
    // byte pairs. Splitting drops the AoS alignment padding (8-25 % of the file) and lets the
    // readers touch only the array they need. Sizes are bytes: both are <= k - m <= 127.
    static void append_payload(std::ofstream& out, const std::vector<Skmer<kuint>>& list) {
        if (list.empty()) return;
        std::string bytes;
        serialize_payload(list, bytes);
        out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    }

    // Same layout, appended to a byte buffer (the parallel writers assemble a bucket blob first).
    static void serialize_payload(const std::vector<Skmer<kuint>>& list, std::string& bytes) {
        if (list.empty()) return;
        const size_t n {list.size()};
        const size_t base {bytes.size()};
        bytes.resize(base + n * (2 * sizeof(kuint)) + 2 * n);
        char* p {bytes.data() + base};
        for (size_t i {0}; i < n; ++i) {
            std::memcpy(p + i * 2 * sizeof(kuint), list[i].m_pair.m_value.data(), 2 * sizeof(kuint));
            assert(list[i].m_pref_size <= 255 && list[i].m_suff_size <= 255 &&
                   "prefix/suffix size must fit a byte in the VSKMER_6 payload");
        }
        char* sz {p + n * 2 * sizeof(kuint)};
        for (size_t i {0}; i < n; ++i) {
            sz[2 * i]     = static_cast<char>(static_cast<uint8_t>(list[i].m_pref_size));
            sz[2 * i + 1] = static_cast<char>(static_cast<uint8_t>(list[i].m_suff_size));
        }
    }

    static void patch_count(std::ofstream& out, uint64_t total) {
        out.seekp(COUNT_OFFSET, std::ios::beg);
        out.write(reinterpret_cast<const char*>(&total), sizeof(uint64_t));
    }

    // Overwrite the reserved directory with the final per-bucket entries (one per bucket id,
    // empty buckets included, in increasing minimizer-lower-bound order).
    static void patch_directory(std::ofstream& out, const std::vector<BucketDirEntry>& dir) {
        out.seekp(DIRECTORY_OFFSET, std::ios::beg);
        if (!dir.empty())
            out.write(reinterpret_cast<const char*>(dir.data()),
                      static_cast<std::streamsize>(dir.size() * sizeof(BucketDirEntry)));
    }

    static void save_ascii(const SortedVirtualSkmerList<kuint>& list, const std::string& filename) {
        std::ofstream outFile(filename);

        if (outFile.fail()) {
            std::cerr << "Error opening file for writing: " << filename << std::endl;
            return outFile.close();
        }

        const uint64_t k = list.m_manip.k;
        const uint64_t m = list.m_manip.m;
        const uint64_t sk_size = 2 * k - m;
        const uint64_t flank = k - m;
        const uint64_t buf_pref = (sk_size + 1) / 2;
        const uint64_t buf_suff = sk_size / 2;
        uint64_t count = list.size();
        outFile << k << " " << m << " " << count << "\n";

        if (!outFile) {
            std::cerr << "Error writing header to file: " << filename << std::endl;
            return;
        }

        static const char nucleotides[] = {'A', 'C', 'T', 'G'};

        // The interleaved layout stores position p of the superkmer as follows:
        //   p in [0, buf_pref)   -> prefix slot p        at bits [4p+1 : 4p]
        //   p in [buf_pref, sk_size) -> suffix slot (sk_size-1-p) at bits [4s+3 : 4s+2]
        // The minimizer positions [flank, flank+m-1] are split across prefix and
        // suffix slots (not a contiguous bit block), so we iterate slots and the
        // minimizer nucleotides are interleaved along with the flanks.
        for (uint64_t i = 0; i < count; i++) {
            // The stored minimizer slot is φ-permuted; undo it (φ⁻¹) before decoding so
            // the printed nucleotides are the real minimizer, not the mixed value. Bind a
            // const ref for the decode below (a non-const m_pair would make pair's implicit
            // operator uint64_t() viable and the `>>` overload ambiguous).
            Skmer<kuint> sk_decoded = list.m_skmer_list[i];
            list.m_manip.unpermute_minimizer_slot(sk_decoded);
            const Skmer<kuint>& sk = sk_decoded;

            // Prefix side: positions [flank - m_pref_size, buf_pref - 1]
            // (valid prefix flank, then prefix-side minimizer nucleotides)
            for (uint64_t slot = flank - sk.m_pref_size; slot < buf_pref; slot++)
                outFile << nucleotides[(sk.m_pair >> (4 * slot)) & 0b11UL];

            // Suffix side: positions (buf_pref, sk_size - 1 - (flank - m_suff_size)]
            // Iterate slot from (buf_suff - 1) down to (flank - m_suff_size).
            for (int64_t slot = static_cast<int64_t>(buf_suff) - 1;
                 slot >= static_cast<int64_t>(flank) - static_cast<int64_t>(sk.m_suff_size);
                 slot--)
                outFile << nucleotides[(sk.m_pair >> (4 * slot + 2)) & 0b11UL];

            outFile << " " << sk.m_pref_size << " " << sk.m_suff_size;
            outFile << "\n";
        }

        if (!outFile.good())
            std::cerr << "Error writing skmers to file: " << filename << std::endl;
        return outFile.close();
    }

    /** Loads the sorted virtual skmer list from disk and creates a new manipulator
     * @returns a Sorted_Virtual_Skmer_List object
     * @param filename the path to the binary file to load
     * @throws std::runtime_error if file cannot be opened, is corrupted, or has endianness mismatch
     */
    static SortedVirtualSkmerList<kuint> load(const std::string& filename) {
        std::ifstream inFile(filename, std::ios::binary);

        if (inFile.fail()) {
            throw std::runtime_error("Error opening file for reading: " + filename);
        }

        // Read and check read_endianess_int
        uint64_t read_endianess_int;
        inFile.read(reinterpret_cast<char*>(&read_endianess_int), sizeof(uint64_t));

        if (inFile.fail()) {
            throw std::runtime_error("Error reading magic number from file: " + filename);
        }

        // Only VSKMER_5 is accepted (ψ-permuted layout). load() returns the whole concatenated
        // list (it ignores the bucket directory); the lazy per-bucket reader lives in
        // BucketedSkmerListReader. Legacy V2/V3/V4 are rejected (rebuild required).
        km::sortedlist::util::require_v6_or_throw(read_endianess_int, filename);

        uint64_t file_k, file_m;
        inFile.read(reinterpret_cast<char*>(&file_k), sizeof(uint64_t));
        inFile.read(reinterpret_cast<char*>(&file_m), sizeof(uint64_t));

        if (inFile.fail()) {
            throw std::runtime_error("Error reading k and m values from file: " + filename);
        }

        SortedVirtualSkmerList<kuint> m_virtual_skmer_list(file_k, file_m);

        uint64_t count;
        inFile.read(reinterpret_cast<char*>(&count), sizeof(uint64_t));

        if (inFile.fail()) {
            throw std::runtime_error("Error reading count from file: " + filename);
        }

        {
            // Skip n_buckets + width/quotient + the per-bucket directory; we read the full payload
            // below. load() returns one concatenated globally-sorted list, which only holds for a
            // non-quotiented file (b==0); a quotiented list must be queried per-bucket.
            uint64_t n_buckets, store_width, quotient_bits;
            inFile.read(reinterpret_cast<char*>(&n_buckets), sizeof(uint64_t));
            inFile.read(reinterpret_cast<char*>(&store_width), sizeof(uint64_t));
            inFile.read(reinterpret_cast<char*>(&quotient_bits), sizeof(uint64_t));
            if (inFile.fail())
                throw std::runtime_error("Error reading V5 header from file: " + filename);
            if (store_width != sizeof(kuint))
                throw std::runtime_error("Record width mismatch: file stores " + std::to_string(store_width) +
                                         "-byte skmers but load() was instantiated for " + std::to_string(sizeof(kuint)));
            if (quotient_bits != 0)
                throw std::runtime_error("load() cannot read a quotiented list (b=" + std::to_string(quotient_bits) +
                                         ") as one global list; query it via BucketedSkmerListReader");
            inFile.seekg(static_cast<std::streamoff>(n_buckets) * static_cast<std::streamoff>(sizeof(BucketDirEntry)),
                         std::ios::cur);
        }

        // Read the split payload back into AoS records (this legacy whole-list path keeps the
        // in-RAM SortedVirtualSkmerList representation).
        {
            std::vector<typename Skmer<kuint>::pair> pairs(count);
            std::vector<uint8_t> sizes(2 * count);
            if (count) {
                inFile.read(reinterpret_cast<char*>(pairs.data()),
                            static_cast<std::streamsize>(count * 2 * sizeof(kuint)));
                inFile.read(reinterpret_cast<char*>(sizes.data()),
                            static_cast<std::streamsize>(2 * count));
            }
            m_virtual_skmer_list.m_skmer_list.resize(count);
            for (uint64_t i {0}; i < count; ++i)
                m_virtual_skmer_list.m_skmer_list[i] =
                    Skmer<kuint>(pairs[i], sizes[2 * i], sizes[2 * i + 1]);
        }

        if (inFile.fail()) {
            throw std::runtime_error("Error reading virtual skmer data from file: " + filename);
        }

        inFile.close();
        return m_virtual_skmer_list;
    }
};


// Disk-backed, lazily-loaded reader over a bucketed (VSKMER_3) sorted skmer list. Each query
// is routed to its minimizer-prefix bucket and only that bucket's sub-list is read from disk
// (and cached), so query RAM is bounded by the touched buckets, not the whole index. A
// VSKMER_2 file is read as a single bucket spanning the whole list (queries load it all on
// first touch). Move-only (owns an ifstream); obtained via open().
template<typename kuint>
class BucketedSkmerListReader {
public:
    static BucketedSkmerListReader open(const std::string& filename) {
        std::ifstream in(filename, std::ios::binary);
        if (in.fail())
            throw std::runtime_error("Error opening file for reading: " + filename);

        uint64_t magic;
        in.read(reinterpret_cast<char*>(&magic), sizeof(uint64_t));
        if (in.fail())
            throw std::runtime_error("Error reading magic number from file: " + filename);

        km::sortedlist::util::require_v6_or_throw(magic, filename);

        uint64_t file_k, file_m, count;
        in.read(reinterpret_cast<char*>(&file_k), sizeof(uint64_t));
        in.read(reinterpret_cast<char*>(&file_m), sizeof(uint64_t));
        in.read(reinterpret_cast<char*>(&count), sizeof(uint64_t));
        if (in.fail())
            throw std::runtime_error("Error reading header from file: " + filename);

        std::vector<BucketDirEntry> dir;
        std::streamoff payload_start;
        uint64_t quotient_bits = 0;
        {
            uint64_t n_buckets, store_width;
            in.read(reinterpret_cast<char*>(&n_buckets), sizeof(uint64_t));
            in.read(reinterpret_cast<char*>(&store_width), sizeof(uint64_t));
            in.read(reinterpret_cast<char*>(&quotient_bits), sizeof(uint64_t));
            if (in.fail())
                throw std::runtime_error("Error reading V5 header from file: " + filename);
            if (store_width != sizeof(kuint))
                throw std::runtime_error("Record width mismatch: file stores " + std::to_string(store_width) +
                                         "-byte skmers but the reader was instantiated for " + std::to_string(sizeof(kuint)));
            dir.resize(n_buckets);
            if (n_buckets)
                in.read(reinterpret_cast<char*>(dir.data()),
                        static_cast<std::streamsize>(n_buckets * sizeof(BucketDirEntry)));
            if (in.fail())
                throw std::runtime_error("Error reading bucket directory from file: " + filename);
            payload_start = VirtualSkmerSerializer<kuint>::header_bytes(n_buckets);
        }

        BucketedSkmerListReader reader(file_k, file_m, quotient_bits, std::move(in), std::move(dir), payload_start);
        reader.m_path = filename;   // remembered so set-ops can open private per-worker read handles
        return reader;
    }

    uint64_t k() const { return m_manip.k; }
    uint64_t m() const { return m_manip.m; }
    uint64_t n_buckets() const { return m_n_buckets; }
    uint64_t quotient_bits() const { return m_quotient_bits; }

    // Set-operation support: a merge walks both lists bucket by bucket, so it needs the same lazy,
    // cached per-bucket span the query path uses (load_bucket wraps the private loader) plus the
    // directory entries to assemble the output file. bucket_count/bucket_lower are the on-disk
    // {count, mini_lower_bound} of bucket `b`; with matching construction parameters the two lists'
    // directories are identical, which set_operations validates before merging.
    SkmerSpan<kuint> load_bucket(uint64_t b) { return bucket(b); }
    uint64_t bucket_count(uint64_t b) const { return m_count[b]; }
    uint64_t bucket_lower(uint64_t b) const { return m_lower[b]; }

    // The file this reader was opened from, and bucket b's byte offset in it. Together they let a
    // set operation read each bucket through its own ifstream (concurrent positional reads are safe;
    // the shared bucket() cache is not safe to release concurrently). Both touch only immutable
    // state, so they are safe to call from any thread.
    const std::string& path() const { return m_path; }
    std::streamoff bucket_byte_offset(uint64_t b) const { return m_byte_offset[b]; }

    // Drop bucket `b`'s cached sub-list so a one-pass consumer that touches every bucket once (a set
    // operation) keeps only the buckets in flight resident instead of the whole list. NOT thread-safe
    // and meant for sequential batch use only: it races with the lock-free cache-hit path of bucket().
    void release_bucket(uint64_t b) {
        std::vector<typename Skmer<kuint>::pair>().swap(m_cache_pairs[b]);
        std::vector<uint8_t>().swap(m_cache_sizes[b]);
        std::vector<uint32_t>().swap(m_ptbl[b]);
        m_ptbl_t[b] = 0;
        std::vector<uint32_t>().swap(m_col_tbl[b]);
        m_col_t[b].store(0, std::memory_order_relaxed);
        m_searches[b].store(0, std::memory_order_relaxed);
        m_loaded[b].store(0, std::memory_order_relaxed);
    }

    // Bucket id whose minimizer interval contains the given (≤64-bit) ψ-minimizer value, via the
    // directory's monotone lower bounds. Used only for non-fixed-prefix layouts (single bucket or a
    // legacy adaptive ≤64-bit split); fixed-prefix routing goes through route_minimizer (formula).
    // m_lower is strictly increasing with m_lower[0] == 0, so upper_bound() - 1 lands on the right
    // bucket. Const and touches only immutable routing state, so it is safe to call concurrently.
    uint64_t bucket_of_phi_min(uint64_t phi_min) const {
        if (m_n_buckets <= 1) return 0;
        const auto it = std::upper_bound(m_lower.begin(), m_lower.end(), phi_min);
        return static_cast<uint64_t>(it - m_lower.begin()) - 1;
    }

    // Bucket id for a FULL (un-truncated) ψ-minimizer of ANY width >= the stored width — its slot
    // still carries all 2m bits. For a fixed minimizer-prefix layout the bucket is exactly the top
    // b bits, computed at full width (mini >> shift) so it survives 2m>64 (the directory uint64
    // cannot). The top-b bits are identical in the generation (gen) and store representations — the
    // store truncation only drops bits BELOW the bucket prefix — so routing a gen-width minimizer is
    // correct against a store-width reader. Templated on the minimizer's width W.
    template<typename W>
    uint64_t route_minimizer(W full_minimizer) const {
        if (m_fixed_prefix) {
            // Same guard, and the same reasoning, as make_prefix_bucketing's bucket_of: when the
            // shift reaches the width of the value, the whole bucket prefix sits in the region that
            // permute_minimizer_slot leaves zero for EVERY record (2m > bits(gen)), so bucket 0 is
            // the exact answer. Without the guard the shift is undefined behaviour and the router
            // hands back an out-of-range bucket id. The construction side must agree bit for bit or
            // queries would look in the wrong bucket.
            if (m_route_shift >= sizeof(W) * 8) return 0;
            return static_cast<uint64_t>(full_minimizer >> m_route_shift); // top b bits fit a uint64
        }
        return bucket_of_phi_min(static_cast<uint64_t>(full_minimizer));
    }

    // Bucket id for a FULL (un-truncated) store-width skmer (its minimizer slot carries all 2m bits).
    //
    // Routed on the PAIR, not on minimizer()'s low word. The minimizer occupies the TOP 2m bits of
    // the skmer's 2*(2k-m) meaningful bits, so the bucket prefix — the top b bits of the minimizer —
    // is also the top b bits of the whole skmer, and `pair >> (2*(2k-m) - b)` extracts it through
    // pair::operator>>, which is defined for any shift. Going through minimizer() instead truncated
    // to one word and then shifted past the word width whenever 2m - b exceeds it (small k - m),
    // which is undefined behaviour and returned an out-of-range bucket. The result is < 2^b, so it
    // fits the uint64 return.
    uint64_t bucket_of(const Skmer<kuint>& query) const {
        if (!m_fixed_prefix) return route_minimizer(m_manip.minimizer(query));
        const uint64_t k {m_manip.k}, m {m_manip.m};
        return static_cast<uint64_t>((query.m_pair >> (2 * (2 * k - m) - m_quotient_bits)).to_kuint());
    }

    // Look up every k-mer of `query` (a FULL, un-truncated skmer), restricted to its bucket's
    // sub-list (loaded on demand). Routes on the full minimizer, then down-converts the query to
    // the stored (quotiented) representation before searching. With b == 0 the truncation is a
    // width-preserving copy, so this matches the pre-quotient behaviour exactly.
    std::vector<uint8_t> query_skmer(const Skmer<kuint>& query) {
        const uint64_t bid {bucket_of(query)};
        const Skmer<kuint> trunc {km::truncate_skmer<kuint, kuint>(m_manip.k, m_manip.m, m_quotient_bits, query)};
        std::vector<uint8_t> out;
        query_into(bid, trunc, out);
        return out;
    }

    // Like query_skmer but writes flags into `out`, reusing its capacity (no per-query allocation).
    void query_skmer_into(const Skmer<kuint>& query, std::vector<uint8_t>& out) {
        const uint64_t bid {bucket_of(query)};
        const Skmer<kuint> trunc {km::truncate_skmer<kuint, kuint>(m_manip.k, m_manip.m, m_quotient_bits, query)};
        query_into(bid, trunc, out);
    }

    // Driver path for gen > store (the wide query is parsed and routed elsewhere): search a known
    // bucket with an ALREADY-truncated store-width query. `bucket_id` must come from the full
    // minimizer (bucket_of_phi_min) computed before down-conversion.
    void query_into(uint64_t bucket_id, const Skmer<kuint>& truncated_query, std::vector<uint8_t>& out) {
        const SkmerSpan<kuint> span = bucket(bucket_id);
        const auto [first, last] {m_manip.get_valid_kmer_bounds(truncated_query)};
        out.assign(last < first ? 0 : last - first + 1, 0);
        if (out.empty()) return;
        if (long_minimizer_runs(bucket_id)) {
            // Exactly one search reaches the threshold, so exactly one thread builds the table.
            if (m_searches[bucket_id].fetch_add(1, std::memory_order_relaxed) == COLUMN_TABLE_MIN_QUERIES)
                build_column_tables(bucket_id);
            if (m_col_t[bucket_id].load(std::memory_order_acquire) != 0) {
                search_with_column_tables(bucket_id, span, truncated_query, first, last, out.data());
                return;
            }
        }
        const auto [lo, hi] {prefix_range(bucket_id, truncated_query)};
        if (hi - lo < SCAN_MAX_RECORDS) {
            scan_records(span, lo, hi, truncated_query, m_mini_mask, first, last, out.data());
            return;
        }
        for (uint64_t c {first}; c <= last; ++c)
            if (!out[c - first])                     // else settled by the record that answered a previous column
                search_column(span, lo, hi, truncated_query, c, first, last, out.data());
    }

    std::vector<std::vector<uint8_t>> query_skmer_batch(const std::vector<Skmer<kuint>>& query_skmers) {
        std::vector<std::vector<uint8_t>> result(query_skmers.size());
        for (size_t i {0}; i < query_skmers.size(); ++i)
            result[i] = query_skmer(query_skmers[i]);
        return result;
    }

    // Enumerate super-k-mers from a file and query them, flushing results in bounded groups.
    void query(const std::string& filename, std::ostream& os = std::cout) {
        constexpr uint64_t MAX_INGESTED_SKMER {4096};
        km::FileSkmerator<kuint> file_skmerator {m_manip, filename};

        std::vector<km::Skmer<kuint>> buffer;
        buffer.reserve(MAX_INGESTED_SKMER);

        for (km::Skmer<kuint> const skmer : file_skmerator){
            buffer.emplace_back(skmer);
            if (buffer.size() == MAX_INGESTED_SKMER){
                km::sortedlist::util::print_query_results(query_skmer_batch(buffer), os);
                buffer.clear();
            }
        }

        if (!buffer.empty())
            km::sortedlist::util::print_query_results(query_skmer_batch(buffer), os);
    }

private:
    BucketedSkmerListReader(uint64_t k, uint64_t m, uint64_t quotient_bits, std::ifstream&& in,
                            std::vector<BucketDirEntry> dir, std::streamoff payload_start)
        : m_manip(k, m, quotient_bits), m_quotient_bits(quotient_bits), m_in(std::move(in)), m_n_buckets(dir.size())
    {
        m_lower.resize(m_n_buckets);
        m_count.resize(m_n_buckets);
        m_byte_offset.resize(m_n_buckets);
        std::streamoff off = payload_start;
        for (uint64_t b {0}; b < m_n_buckets; ++b) {
            m_lower[b] = dir[b].mini_lower_bound;
            m_count[b] = dir[b].count;
            m_byte_offset[b] = off;
            off += static_cast<std::streamoff>(dir[b].count) * static_cast<std::streamoff>(stored_record_bytes<kuint>());
        }
        m_cache_pairs.assign(m_n_buckets, {});
        m_cache_sizes.assign(m_n_buckets, {});
        m_ptbl.assign(m_n_buckets, {});
        m_ptbl_t.assign(m_n_buckets, 0);
        m_col_tbl.assign(m_n_buckets, {});
        m_col_t = std::make_unique<std::atomic<uint8_t>[]>(m_n_buckets);
        m_searches = std::make_unique<std::atomic<uint32_t>[]>(m_n_buckets);
        m_mini_mask = m_manip.kmer_mask(0);
        for (uint64_t c {1}; c <= k - m; ++c) m_mini_mask &= m_manip.kmer_mask(c);
        const uint64_t record_bits {2 * (2 * k - m) - quotient_bits};
        m_top_shift = record_bits > 64 ? record_bits - 64 : 0;
        // Column key masks: the t most significant bits of each column's k-mer mask, for every t.
        m_col_masks.resize((COLUMN_TABLE_MAX_BITS + 1) * (k - m + 1));
        for (uint64_t c {0}; c <= k - m; ++c) {
            uint64_t left {top_word(m_manip.kmer_mask(c))}, mask {0};
            for (uint64_t t {1}; t <= COLUMN_TABLE_MAX_BITS; ++t) {
                mask |= std::bit_floor(left);
                left &= ~mask;
                m_col_masks[t * (k - m + 1) + c] = mask;
            }
        }
        m_mini_bits = (2 * m >= quotient_bits) ? (2 * m - quotient_bits) : 0;
        m_loaded = std::make_unique<std::atomic<uint8_t>[]>(m_n_buckets); // value-initialized to 0
        m_load_mtx = std::make_unique<std::mutex>();

        // Fixed minimizer-prefix bucketing: bucket id == the top b = quotient_bits bits of the stored
        // ψ-minimizer (a power-of-two split, n_buckets == 2^b). Route arithmetically (mini >> shift)
        // at FULL width — the directory's mini_lower_bound is uint64 and cannot hold a >64-bit prefix
        // for 2m>64, and a static_cast<uint64_t>(minimizer) would truncate. Non-fixed cases (single
        // bucket, or a legacy adaptive ≤64-bit layout) fall back to the uint64 directory upper_bound.
        m_fixed_prefix = (m_quotient_bits > 0) && (m_n_buckets == (uint64_t{1} << m_quotient_bits));
        m_route_shift = (2 * m >= m_quotient_bits) ? (2 * m - m_quotient_bits) : 0;
    }

    // Lazily read bucket `b`'s sub-list from disk into the cache, then return it. Thread-safe:
    // cache hits are lock-free (acquire-load of the per-bucket flag); the first load of a bucket
    // takes m_load_mtx so concurrent consumers don't race on m_in / m_cache. m_cache is pre-sized
    // and never resized, and each entry is written exactly once before its flag is released, so the
    // returned reference stays valid for the reader's lifetime even as other buckets load.
    SkmerSpan<kuint> bucket(uint64_t b) {
        if (m_loaded[b].load(std::memory_order_acquire))
            return span_of(b);
        std::lock_guard<std::mutex> lock(*m_load_mtx);
        if (!m_loaded[b].load(std::memory_order_relaxed)) {
            const uint64_t n {m_count[b]};
            m_cache_pairs[b].resize(n);
            m_cache_sizes[b].resize(2 * n);
            if (n) {
                m_in.clear(); // drop any EOF/fail flag from a previous read
                m_in.seekg(m_byte_offset[b], std::ios::beg);
                m_in.read(reinterpret_cast<char*>(m_cache_pairs[b].data()),
                          static_cast<std::streamsize>(n * 2 * sizeof(kuint)));
                m_in.read(reinterpret_cast<char*>(m_cache_sizes[b].data()),
                          static_cast<std::streamsize>(2 * n));
                if (m_in.fail())
                    throw std::runtime_error("Error reading bucket payload from sorted skmer list");
            }
            build_prefix_table(b);
            m_loaded[b].store(1, std::memory_order_release);
        }
        return span_of(b);
    }

    SkmerSpan<kuint> span_of(uint64_t b) const {
        return SkmerSpan<kuint>{m_cache_pairs[b].data(), m_cache_sizes[b].data(),
                                static_cast<int64_t>(m_count[b])};
    }

    // Per-bucket minimizer-prefix table. Records in a bucket are sorted by m_pair, whose most
    // significant field is the (quotiented) minimizer slot, so records sharing the top `m_ptbl_t`
    // bits of that slot form one contiguous run: m_ptbl[b][p] is the first index of run p, and
    // m_ptbl[b][p+1] its end. A query can therefore start its per-column binary searches on that run
    // instead of the whole bucket.
    //
    // Why it is worth a side table: perf attributes ~16% of stream-query wall time at k=31 to the
    // single line that reads a probed record's prefix/suffix sizes — that is the L3 miss on the
    // record, and the search pays ~log2(bucket) of them per column group. Narrowing by 2^t records
    // removes t of those probes and leaves the rest inside a range of a few cache lines. The table
    // itself is ~n/8 uint32 entries (a few KB), built in one O(n) pass at load, and is RAM-only —
    // no on-disk format change.
    //
    // t is chosen so the table stays ~1/8 of the bucket and never exceeds the minimizer width; a
    // bucket below PTBL_MIN_RECORDS keeps t=0 (whole-bucket range, i.e. exactly the old behaviour).
    void build_prefix_table(uint64_t b) {
        static constexpr uint64_t PTBL_MIN_RECORDS {32};
        static constexpr uint64_t PTBL_MAX_BITS {20};
        std::vector<uint32_t>& tbl = m_ptbl[b];
        const uint64_t n {m_count[b]};
        m_ptbl_t[b] = 0;
        tbl.clear();
        if (n < PTBL_MIN_RECORDS || m_mini_bits == 0) return;
        // The table indexes the TOP bits of the stored minimizer, read through
        // SkmerManipulator::minimizer() — which returns the pair's LOW WORD. When the stored
        // minimizer is wider than one word (2m - b > 8*sizeof(kuint), reachable as soon as k - m is
        // small: k=31 m=29 stores a 46-bit minimizer in a uint32 record) that read truncates, and
        // `minimizer >> (m_mini_bits - t)` shifts by more than the word width — undefined behaviour,
        // and on x86 the masked count yielded an index far past the end of `tbl`: SIGSEGV.
        // The top bits simply are not reachable in one word, so there is no table to build; t stays
        // 0 and prefix_range hands back the whole bucket, i.e. exactly the pre-table behaviour.
        if (m_mini_bits > sizeof(kuint) * 8) return;
        uint64_t t {0};
        while (t + 1 <= PTBL_MAX_BITS && t + 1 <= m_mini_bits && (uint64_t{1} << (t + 1)) <= n / 8) ++t;
        if (t == 0) return;
        const uint64_t slots {uint64_t{1} << t};
        const uint64_t shift {m_mini_bits - t};
        // Reads the PAIRS only — the sizes array is irrelevant here.
        const std::vector<typename Skmer<kuint>::pair>& rec = m_cache_pairs[b];
        const uint64_t mini_shift {4 * (m_manip.k - m_manip.m)};
        tbl.assign(slots + 1, 0);
        // Counting pass, then prefix sum: records are already grouped, but counting is O(n) with a
        // single pass either way and does not assume anything beyond the sort order.
        for (uint64_t i {0}; i < n; ++i) {
            const uint64_t p {static_cast<uint64_t>((rec[i] >> mini_shift).to_kuint() >> shift)};
            ++tbl[p + 1];
        }
        for (uint64_t p {0}; p < slots; ++p) tbl[p + 1] += tbl[p];
        m_ptbl_t[b] = t;
    }

    // Flags the k-mers of `query` (columns [first, last]) carried by the records [lo, hi] that agree
    // with it on `filter`. One XOR settles every column of a record at once (see equal_columns), so
    // over a few cache lines this beats any binary search: no unpredictable branch, no hole to skip.
    void scan_records(const SkmerSpan<kuint>& span, int64_t lo, int64_t hi, const Skmer<kuint>& query,
                      const typename Skmer<kuint>::pair& filter, uint64_t first, uint64_t last,
                      uint8_t* found) const {
        const auto key {query.m_pair & filter};
        for (int64_t i {lo}; i <= hi; ++i) {
            if (!((span.pair_at(i) & filter) == key)) continue;
            const auto [eq_lo, eq_hi] {m_manip.equal_columns(span.pair_at(i) ^ query.m_pair)};
            const auto [rec_lo, rec_hi] {m_manip.valid_kmer_bounds_of(span.pref(i), span.suff(i))};
            const uint64_t c_lo {std::max({eq_lo, rec_lo, first})}, c_hi {std::min({eq_hi, rec_hi, last})};
            for (uint64_t c {c_lo}; c <= c_hi; ++c) found[c - first] = 1;
        }
    }

    // Whether bucket `b` keeps too few minimizer bits to tell its records apart (small m): at k=15 m=7
    // the bucket id has consumed 12 of the 14 bits.
    bool long_minimizer_runs(uint64_t b) const {
        return m_mini_bits < 32 && (m_count[b] >> m_mini_bits) >= COLUMN_TABLE_MIN_RUN;
    }

    // Per-column tables, the way out for such buckets. The records valid at column c are sorted by
    // their k-mer at c, so those sharing its top `t` bits lie between two bounds: slot p of column c
    // holds the first valid record whose key is >= p. About n/16 slots per column, i.e. ~2 bytes per
    // record at k=15 m=7. Built once a bucket has been searched enough to repay the pass over it.
    void build_column_tables(uint64_t b) {
        const uint64_t n {m_count[b]}, ncols {m_manip.k - m_manip.m + 1};
        const uint64_t key_bits {std::min(m_mini_bits + 2 * (ncols - 1), COLUMN_TABLE_MAX_BITS)};
        uint64_t t {0};
        while (t < key_bits && (uint64_t{2} << t) <= n / COLUMN_TABLE_RECORDS_PER_SLOT) ++t;
        const SkmerSpan<kuint> span {span_of(b)};
        const uint64_t stride {(uint64_t{1} << t) + 1};
        const uint64_t* masks {m_col_masks.data() + t * ncols};
        std::vector<uint32_t>& tbl = m_col_tbl[b];
        tbl.assign(ncols * stride, static_cast<uint32_t>(n));
        for (uint64_t i {n}; i-- > 0; ) {
            const uint64_t w {top_word(span.pair_at(i))};
            const auto [s, e] {m_manip.valid_kmer_bounds_of(span.pref(i), span.suff(i))};
            for (uint64_t c {s}; c <= e; ++c) tbl[c * stride + extract_bits(w, masks[c])] = static_cast<uint32_t>(i);
        }
        for (uint64_t c {0}; c < ncols; ++c)
            for (uint64_t p {stride - 1}; p-- > 0; )
                tbl[c * stride + p] = std::min(tbl[c * stride + p], tbl[c * stride + p + 1]);
        m_col_t[b].store(static_cast<uint8_t>(t), std::memory_order_release);
    }

    void search_with_column_tables(uint64_t b, const SkmerSpan<kuint>& span, const Skmer<kuint>& query,
                                   uint64_t first, uint64_t last, uint8_t* found) const {
        const uint64_t t {m_col_t[b].load(std::memory_order_relaxed)}, stride {(uint64_t{1} << t) + 1};
        const uint64_t* masks {m_col_masks.data() + t * (m_manip.k - m_manip.m + 1)};
        const uint64_t w {top_word(query.m_pair)};
        // Three passes, so that the cache misses of the columns (table slot, then record) overlap.
        const uint32_t* slot[util::MAX_POSSIBLE_KMERS];
        for (uint64_t c {first}; c <= last; ++c) {
            slot[c] = m_col_tbl[b].data() + c * stride + extract_bits(w, masks[c]);
            __builtin_prefetch(slot[c]);
        }
        for (uint64_t c {first}; c <= last; ++c) __builtin_prefetch(&span.pair_at(slot[c][0]));
        for (uint64_t c {first}; c <= last; ++c)
            if (!found[c - first])                   // else settled by the record that answered a previous column
                search_column(span, slot[c][0], static_cast<int64_t>(slot[c][1]) - 1, query, c, first, last, found);
    }

    // Binary search of the k-mer at column c among the records [lo, hi], down to a run short enough to
    // scan. Records without a k-mer at c are skipped: `mid` moves up to the next one that has it.
    void search_column(const SkmerSpan<kuint>& span, int64_t lo, int64_t hi, const Skmer<kuint>& query,
                       uint64_t c, uint64_t first, uint64_t last, uint8_t* found) const {
        const auto& mask {m_manip.kmer_mask(c)};
        const auto key {query.m_pair & mask};
        while (hi - lo >= SCAN_MAX_RECORDS) {
            const int64_t mid {(lo + hi) >> 1};
            int64_t i {mid};
            while (i <= hi && !m_manip.has_valid_kmer_of(span.pref(i), span.suff(i), c)) ++i;
            const int order {i > hi ? -1 : key.compare3(span.pair_at(i) & mask)};
            if (order < 0)      hi = mid - 1;
            else if (order > 0) lo = i + 1;
            else                lo = hi = i;
        }
        scan_records(span, lo, hi, query, mask, first, last, found);
    }

    // The 64 most significant bits of a stored record (all of them when it is narrower).
    uint64_t top_word(const typename Skmer<kuint>::pair& p) const {
        if constexpr (sizeof(kuint) == 4) return (static_cast<uint64_t>(p.m_value[1]) << 32) | p.m_value[0];
        else return static_cast<uint64_t>((p >> m_top_shift).m_value[0]);
    }

    // Gathers the bits of `x` selected by `mask` into the low bits (order-preserving).
    static uint64_t extract_bits(uint64_t x, uint64_t mask) {
#ifdef __BMI2__
        return _pext_u64(x, mask);
#else
        uint64_t r {0};
        for (uint64_t out_bit {1}; mask != 0; mask &= mask - 1, out_bit <<= 1)
            if (x & mask & -mask) r |= out_bit;
        return r;
#endif
    }

    // [lo, hi] (inclusive) of the records that can match `truncated_query` in bucket `b`, from the
    // prefix table. Falls back to the whole bucket when the bucket has no table.
    std::pair<int64_t, int64_t> prefix_range(uint64_t b, const Skmer<kuint>& truncated_query) const {
        const uint64_t t {m_ptbl_t[b]};
        if (t == 0) return {0, static_cast<int64_t>(m_count[b]) - 1};
        const uint64_t shift {m_mini_bits - t};
        const uint64_t p {static_cast<uint64_t>(m_manip.minimizer(truncated_query) >> shift)};
        const std::vector<uint32_t>& tbl = m_ptbl[b];
        return {static_cast<int64_t>(tbl[p]), static_cast<int64_t>(tbl[p + 1]) - 1};
    }

    static constexpr int64_t SCAN_MAX_RECORDS {32};              // above: binary search, then scan
    static constexpr uint64_t COLUMN_TABLE_MIN_RUN {64};         // mean records per minimizer value
    static constexpr uint64_t COLUMN_TABLE_RECORDS_PER_SLOT {16};
    static constexpr uint64_t COLUMN_TABLE_MAX_BITS {20};
    static constexpr uint32_t COLUMN_TABLE_MIN_QUERIES {16};     // searches in a bucket before its table pays off

    SkmerManipulator<kuint> m_manip;
    uint64_t m_quotient_bits {0};            // top-b ψ-minimizer bits dropped from stored records
    bool m_fixed_prefix {false};             // power-of-two minimizer-prefix bucketing (route by formula)
    uint64_t m_route_shift {0};              // 2m - b: shift to extract the top-b bucket bits
    std::string m_path;                      // file this reader was opened from (for per-worker reads)
    std::ifstream m_in;
    uint64_t m_n_buckets {1};
    std::vector<uint64_t> m_lower;        // per-bucket minimizer lower bound (routing table)
    std::vector<uint64_t> m_count;        // per-bucket super-k-mer count
    std::vector<std::streamoff> m_byte_offset; // per-bucket payload offset in the file
    std::vector<std::vector<typename Skmer<kuint>::pair>> m_cache_pairs; // lazily-filled, split payload
    std::vector<std::vector<uint8_t>> m_cache_sizes;                    // 2 bytes per record
    std::vector<std::vector<uint32_t>> m_ptbl;      // per-bucket minimizer-prefix table (see build_prefix_table)
    std::vector<uint64_t> m_ptbl_t;                 // per-bucket prefix width in bits (0 = no table)
    std::vector<std::vector<uint32_t>> m_col_tbl;   // per-bucket column tables (see build_column_tables)
    std::unique_ptr<std::atomic<uint8_t>[]> m_col_t;        // their key width in bits (0 = not built), set last
    std::unique_ptr<std::atomic<uint32_t>[]> m_searches;    // searches seen by each bucket with long minimizer runs
    std::vector<uint64_t> m_col_masks;              // [t * ncols + c]: top t bits of column c's k-mer mask
    typename Skmer<kuint>::pair m_mini_mask;        // stored minimizer slot
    uint64_t m_top_shift {0};                       // shift putting a record's 64 top bits in the low word
    uint64_t m_mini_bits {0};                       // bits of the STORED minimizer slot = 2m - b
    // Per-bucket "is m_cache[b] populated" flags, atomic so query threads can check without taking
    // the lock. Held via unique_ptr (atomics aren't movable) to keep the reader move-constructible.
    std::unique_ptr<std::atomic<uint8_t>[]> m_loaded;
    std::unique_ptr<std::mutex> m_load_mtx; // serializes the first disk load of each bucket
};


// Minimal, width-agnostic view of a list-file header. Lets the CLI/query side read k/m and the
// record width before instantiating a width-specific reader (the templates can't be chosen until
// the width is known). V2/V3 files report store_width_bytes = 8 and quotient_bits = 0.
struct ListHeaderInfo {
    uint64_t k {0};
    uint64_t m {0};
    uint64_t count {0};
    uint64_t n_buckets {1};
    uint64_t store_width_bytes {8};
    uint64_t quotient_bits {0};
};

inline ListHeaderInfo read_list_header(const std::string& filename) {
    std::ifstream in(filename, std::ios::binary);
    if (in.fail())
        throw std::runtime_error("Error opening file for reading: " + filename);

    uint64_t magic;
    in.read(reinterpret_cast<char*>(&magic), sizeof(uint64_t));
    if (in.fail())
        throw std::runtime_error("Error reading magic number from file: " + filename);

    km::sortedlist::util::require_v6_or_throw(magic, filename);

    ListHeaderInfo info{};
    in.read(reinterpret_cast<char*>(&info.k), sizeof(uint64_t));
    in.read(reinterpret_cast<char*>(&info.m), sizeof(uint64_t));
    in.read(reinterpret_cast<char*>(&info.count), sizeof(uint64_t));
    in.read(reinterpret_cast<char*>(&info.n_buckets), sizeof(uint64_t));
    in.read(reinterpret_cast<char*>(&info.store_width_bytes), sizeof(uint64_t));
    in.read(reinterpret_cast<char*>(&info.quotient_bits), sizeof(uint64_t));
    if (in.fail())
        throw std::runtime_error("Error reading header from file: " + filename);
    return info;
}


} // namespace sortedlist
} // namespace km

#endif
