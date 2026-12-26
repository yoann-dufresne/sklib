#ifndef SKLIB_NUCLEOTIDE_RUNS_HPP
#define SKLIB_NUCLEOTIDE_RUNS_HPP

#include <cstddef>
#include <cstdint>
#include <string>

namespace km
{

// The letters that encode a base: A, C, G, T, and U (read as T), upper or lower case. A k-mer holding
// any other character (N, IUPAC codes, gaps, spaces...) does not exist: sequences are cut there.
inline constexpr bool is_nucleotide(char c)
{
    const uint8_t u {static_cast<uint8_t>(static_cast<uint8_t>(c) & 0xDFu)}; // upper case
    return (u == 'A') | (u == 'C') | (u == 'G') | (u == 'T') | (u == 'U');
}

// Index of the first character of `seq` at or after `pos` that is not a nucleotide (size if none).
inline size_t find_non_nucleotide(const std::string& seq, size_t pos)
{
    // Whole blocks first: no early exit inside a block, so the compiler vectorizes the test.
    constexpr size_t BLOCK {64};
    const char* const s {seq.data()};
    const size_t n {seq.size()};
    for (; pos + BLOCK <= n; pos += BLOCK)
    {
        uint8_t ok {1};
        for (size_t i {0}; i < BLOCK; i++)
            ok &= static_cast<uint8_t>(is_nucleotide(s[pos + i]));
        if (!ok) break;
    }
    while (pos < n && is_nucleotide(s[pos])) pos++;
    return pos;
}

struct NucleotideRun
{
    size_t begin;
    size_t end; // exclusive; begin == end when there is no run left
};

// First maximal run of at least `min_length` nucleotides of `seq` starting at or after `pos`, which
// must be 0 or the end of a previous run.
inline NucleotideRun next_nucleotide_run(const std::string& seq, size_t pos, size_t min_length)
{
    const size_t n {seq.size()};
    while (pos < n)
    {
        while (pos < n && !is_nucleotide(seq[pos])) pos++;
        const size_t end {find_non_nucleotide(seq, pos)};
        if (end > pos && end - pos >= min_length) return {pos, end};
        pos = end;
    }
    return {n, n};
}

} // namespace km

#endif // SKLIB_NUCLEOTIDE_RUNS_HPP
