// Regression test: the 0/1 values of a query line used to follow the orientation in which the
// super-k-mer is stored, i.e. often the reverse of the query. The values must be those of the k-mers
// of the query, in order. Checked against a string-based reference.

#include <gtest/gtest.h>

#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

#include "list_fixture.hpp"

using namespace list_fixture;

namespace {

// Random and repetitive sequences: repeats and small m make ambiguous minimizers, whose super-k-mers
// are split into several pieces.
std::vector<std::string> make_sequences(uint32_t seed) {
    std::vector<std::string> seqs;
    for (uint32_t i {0}; i < 6; ++i) seqs.push_back(random_dna(300, seed + i));
    for (uint32_t i {0}; i < 6; ++i) {
        const std::string unit {random_dna(2 + 5 * i, seed + 100 + i)};
        std::string s;
        while (s.size() < 200) s += unit;
        s[90] = s[90] == 'A' ? 'C' : 'A';
        seqs.push_back(s + random_dna(40, seed + 200 + i));
    }
    seqs.push_back(random_dna(300, seed + 300, "AT"));
    seqs.push_back(std::string(150, 'A') + std::string(150, 'T'));
    return seqs;
}

std::string fasta(const std::vector<std::string>& seqs) {
    std::string out;
    for (const std::string& s : seqs) out += ">s\n" + s + "\n";
    return out;
}

} // namespace

TEST(QueryOrder, ValuesFollowTheQuerySequence) {
    const std::vector<std::pair<uint64_t, uint64_t>> params {
        {21, 11}, {21, 4}, {16, 8}, {15, 15}, {31, 15}, {5, 2}, {12, 1}, {63, 31}, {95, 41}};
    for (const auto& [k, m] : params) {
        SCOPED_TRACE("k=" + std::to_string(k) + " m=" + std::to_string(m));
        const std::vector<std::string> indexed {make_sequences(k)};
        // Queries: indexed sequences with substitutions (runs of 0 inside runs of 1), on both strands.
        std::vector<std::string> queries;
        for (std::string s : indexed) {
            for (size_t p {37}; p < s.size(); p += 113) s[p] = s[p] == 'G' ? 'T' : 'G';
            queries.push_back(s);
            std::string rc(s.rbegin(), s.rend());
            for (char& c : rc) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
            queries.push_back(rc);
        }
        const auto kmers = kmer_set(indexed, k);
        std::string expected;
        for (const std::string& q : queries) expected += expected_flags(kmers, q, k);
        ASSERT_NE(expected.find('0'), std::string::npos);
        ASSERT_NE(expected.find('1'), std::string::npos);

        const std::string list {tmp("order.sskm")};
        build(build_params(k, m, write_file("order.fa", fasta(indexed)), list));
        const std::string qfa {write_file("order_q.fa", fasta(queries))};
        const std::string sequential {query(list, qfa, 1)};
        EXPECT_EQ(flags_of(sequential), expected);
        EXPECT_EQ(query(list, qfa, 3), sequential);
        setenv("SKLIB_QUERY_CHUNK_BP", "50", 1);   // long records cut into chunks
        EXPECT_EQ(query(list, qfa, 3), sequential);
        unsetenv("SKLIB_QUERY_CHUNK_BP");
    }
}
