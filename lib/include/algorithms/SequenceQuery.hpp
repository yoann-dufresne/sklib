#ifndef SKLIB_SEQUENCE_QUERY_HPP
#define SKLIB_SEQUENCE_QUERY_HPP

// Membership queries of whole sequences and files, shared by every query entry point (in-RAM list,
// bucketed reader, sequential_query, parallel_query, command line), so that all of them write the same
// text: one line per query super-k-mer (a run of consecutive k-mers sharing a minimizer), holding one
// comma-separated 0/1 per k-mer. Lines, and values inside a line, follow the order of the sequence.

#include <algorithm>
#include <cstdint>
#include <ostream>
#include <string>
#include <vector>

#include <kseq++/seqio.hpp>
#include <io/SequenceReader.hpp>
#include <io/Skmer.hpp>
#include <io/Skmerator.hpp>

namespace km
{
namespace sortedlist
{
namespace util
{

// Append one line of presence flags, or nothing for an empty result (a super-k-mer with no valid
// k-mer). `flags` follows the stored orientation of the super-k-mer; `forward` is that orientation
// (see SeqSkmerator::Iterator::is_forward), so the text always follows the sequence.
inline void append_result(std::string& out, const std::vector<uint8_t>& flags, bool forward = true) {
    const size_t n {flags.size()};
    if (n == 0) return;
    const size_t base {out.size()};
    out.resize(base + 2 * n, ',');
    char* const p {out.data() + base};
    if (forward)
        for (size_t i {0}; i < n; ++i) p[2 * i] = flags[i] ? '1' : '0';
    else
        for (size_t i {0}; i < n; ++i) p[2 * i] = flags[n - 1 - i] ? '1' : '0';
    p[2 * n - 1] = '\n';
}

// Queries sequences one after the other, reusing its buffers. `search(skmer, flags)` looks up one
// super-k-mer (generated at the width `kuint`, minimizer slot complete) and fills its presence flags.
template<typename kuint>
class SequenceQuerier {
public:
    explicit SequenceQuerier(km::SkmerManipulator<kuint>& manip)
        : m_k(manip.k), m_rator(manip, m_seq), m_it(m_rator.begin()) {}
    SequenceQuerier(const SequenceQuerier&) = delete;
    SequenceQuerier& operator=(const SequenceQuerier&) = delete;

    // Append the lines of `seq` to `out` (nothing if it is shorter than k).
    template<typename Search>
    void query(const std::string& seq, Search&& search, std::string& out) {
        if (seq.length() < m_k) return;
        m_seq.assign(seq);
        for (m_it.reset(); !m_it.consumed(); ++m_it) {
            search(*m_it, m_flags);
            append_result(out, m_flags, m_it.is_forward());
        }
    }

private:
    const uint64_t m_k;
    std::string m_seq;
    std::vector<uint8_t> m_flags;
    km::SeqSkmerator<kuint> m_rator;                 // bound to m_seq
    typename km::SeqSkmerator<kuint>::Iterator m_it;
};

// Query every record of a FASTA/FASTQ file, in order. Throws if the file cannot be read.
template<typename kuint, typename Search>
void query_file(km::SkmerManipulator<kuint>& manip, const std::string& filename, std::ostream& os, Search&& search) {
    constexpr size_t FLUSH_BYTES {1 << 16};
    SequenceQuerier<kuint> querier{manip};
    km::SequenceReader input(filename);
    klibpp::KSeq record;
    std::string text;
    auto flush = [&]() {
        os.write(text.data(), static_cast<std::streamsize>(text.size()));
        text.clear();
    };
    while (input.next(record)) {
        querier.query(record.seq, search, text);
        if (text.size() >= FLUSH_BYTES) flush();
    }
    flush();
}

} // namespace util
} // namespace sortedlist
} // namespace km

#endif // SKLIB_SEQUENCE_QUERY_HPP
