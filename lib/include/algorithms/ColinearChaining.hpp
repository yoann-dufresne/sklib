#include <vector>
#include <unordered_map>
#include <algorithm>
#include <stdint.h>

#ifndef COLINEARCHAINING_H
#define COLINEARCHAINING_H

namespace std {
    template <>
    struct hash<std::pair<unsigned long, unsigned long>> {
        std::size_t operator()(const std::pair<unsigned long, unsigned long>& p) const noexcept {
            return std::hash<unsigned long>{}(p.first) ^ (std::hash<unsigned long>{}(p.second) << 1);
        }
    };
}

// --- Colienar chaining algorithm and data structures---
namespace km
{
namespace chaining
{

using overlap = std::pair<uint64_t, uint64_t>;

/** Colinear chaining algorithm to select a compatible set of overlaps. The overlaps are compatible if their 
 * coordinates are not crossing and if they do not have common coordinates.
 * WARNING: The algorithme will change the order of the input vector.
 * 
 * @param begin iterator to the first element of the vector
 * @param end iterator to the last element of the vector
 * 
 * @return a vector of overlaps containing compatible overlaps
 **/
std::vector<overlap> colinear_chaining(std::vector<overlap>::iterator begin, std::vector<overlap>::iterator end);


/** Maximum chain of overlaps with STRICTLY increasing first AND second coordinate, via patience
 * sorting (longest strictly-increasing subsequence with reconstruction). Same optimization target as
 * colinear_chaining — a maximum chain, so the resulting super-k-mers are just as compact — but with
 * smaller constants: a single sort + one binary search per overlap, with no coordinate compression and
 * no Fenwick tree. The tie-breaking among equally-long chains may differ from colinear_chaining, so the
 * super-k-mer packing can differ (same k-mer SET); used on the set-operation re-compaction path, whose
 * correctness is the represented set, not the byte layout. WARNING: reorders the input range.
 */
/** Reusable scratch for greedy_chaining_into. The chain is recomputed for EVERY column of EVERY
 * bucket (k-m calls per bucket, thousands of buckets), and the by-value greedy_chaining below
 * allocates `parent`, `tail` and the result on each of them. Hoisting the buffers into a
 * caller-owned scratch turns that churn into a resize: perf attributed ~9.6% of a materializing
 * set op to vector reallocation on this path. **/
struct GreedyScratch {
    std::vector<size_t> parent;
    std::vector<size_t> tail;
    std::vector<uint64_t> tail_second;   // begin[tail[l]].second, contiguous for the binary search
};

/** greedy_chaining writing into `out` (cleared first) and reusing `scr`'s buffers. Identical
 * result — same sort, same LIS, same backtrack — with no per-call allocation. **/
inline void greedy_chaining_into(std::vector<overlap>::iterator begin,
                                 std::vector<overlap>::iterator end,
                                 std::vector<overlap>& out, GreedyScratch& scr)
{
    out.clear();
    const size_t n = static_cast<size_t>(end - begin);
    if (n == 0) return;
    auto chain_less = [](const overlap& a, const overlap& b) {
        return a.first != b.first ? a.first < b.first : a.second > b.second;
    };
    if (!std::is_sorted(begin, end, chain_less))
        std::sort(begin, end, chain_less);
    std::vector<size_t>& parent = scr.parent;
    std::vector<size_t>& tail = scr.tail;
    std::vector<uint64_t>& tail_second = scr.tail_second;
    parent.resize(n);
    tail.clear();
    tail_second.clear();
    for (size_t i = 0; i < n; ++i) {
        const uint64_t s = begin[i].second;
        // Both columns are sorted, so most overlaps just extend the longest chain.
        size_t lo = tail.size();
        if (lo > 0 && tail_second.back() >= s)
            lo = static_cast<size_t>(std::lower_bound(tail_second.begin(), tail_second.end(), s) - tail_second.begin());
        parent[i] = lo > 0 ? tail[lo - 1] : SIZE_MAX;
        if (lo == tail.size()) { tail.push_back(i); tail_second.push_back(s); }
        else                   { tail[lo] = i; tail_second[lo] = s; }
    }
    out.reserve(tail.size());
    for (size_t cur = tail.back(); ; cur = parent[cur]) {
        out.push_back(begin[cur]);
        if (parent[cur] == SIZE_MAX) break;
    }
    std::reverse(out.begin(), out.end());
}

/** Allocating wrapper, kept for the tests and the in-RAM callers. **/
inline std::vector<overlap> greedy_chaining(std::vector<overlap>::iterator begin,
                                            std::vector<overlap>::iterator end)
{
    std::vector<overlap> chain;
    GreedyScratch scratch;
    greedy_chaining_into(begin, end, chain, scratch);
    return chain;
}


} // namespace chaining
} // namespace km

#endif
