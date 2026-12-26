// Regression test: N and the other non-ACGT characters used to be encoded as one of the four bases, so
// false k-mers entered the list. K-mers holding one of them do not exist: they are left out of the
// list and always absent from a query, which still gives one value per position. Checked against a
// string-based reference.

#include <gtest/gtest.h>

#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

#include <algorithms/SetOperations.hpp>
#include <io/NucleotideRuns.hpp>

#include "list_fixture.hpp"

using namespace list_fixture;

TEST(OtherLetters, NucleotideRuns) {
    for (int c {0}; c < 256; ++c)
        EXPECT_EQ(km::is_nucleotide(static_cast<char>(c)),
                  c != 0 && std::string("ACGTUacgtu").find(static_cast<char>(c)) != std::string::npos) << c;
    // Every position of the interruption, around the 64-character blocks.
    for (size_t n : {1u, 5u, 63u, 64u, 65u, 130u, 200u})
        for (size_t p {0}; p < n; ++p) {
            std::string s {random_dna(n, 7)};
            EXPECT_EQ(km::find_non_nucleotide(s, p), n);
            s[p] = 'N';
            for (size_t from {0}; from <= p; ++from) ASSERT_EQ(km::find_non_nucleotide(s, from), p);
        }
    const std::string s {"NNACGTNACNNNACGTA"};
    EXPECT_EQ(km::next_nucleotide_run(s, 0, 3).begin, 2u);
    EXPECT_EQ(km::next_nucleotide_run(s, 0, 3).end, 6u);
    EXPECT_EQ(km::next_nucleotide_run(s, 6, 3).begin, 12u);   // AC is too short
    EXPECT_EQ(km::next_nucleotide_run(s, 6, 3).end, 17u);
    EXPECT_EQ(km::next_nucleotide_run(s, 17, 3).begin, km::next_nucleotide_run(s, 17, 3).end);
}

TEST(OtherLetters, ListsAndQueriesMatchTheReference) {
    const std::vector<std::pair<uint64_t, uint64_t>> params {{21, 11}, {15, 4}, {8, 8}, {31, 15}, {63, 31}};
    for (const auto& [k, m] : params) {
        SCOPED_TRACE("k=" + std::to_string(k) + " m=" + std::to_string(m));
        const std::string dna {random_dna(4000, static_cast<uint32_t>(k))};
        auto with = [&](size_t from, size_t length, const std::string& letters, uint32_t seed) {
            std::string s {dna.substr(from, length)};
            std::mt19937 rng(seed);
            for (size_t p {rng() % (3 * k)}; p < s.size(); p += 1 + rng() % (4 * k))
                s[p] = letters[rng() % letters.size()];
            return s;
        };
        std::string lower {dna.substr(3000, 300)};
        for (char& c : lower) c = c == 'T' ? 'u' : static_cast<char>(std::tolower(c));
        const std::vector<std::string> indexed {
            with(0, 1500, "N", 1), with(1500, 800, "RYKMSWBDHVNryn-*. ", 2), lower,
            std::string(50, 'N') + dna.substr(3300, 100) + std::string(200, 'N'), std::string(300, 'N')};
        const std::vector<std::string> queries {
            with(0, 1700, "NX", 3), dna, "N" + dna.substr(3300, k) + "N", std::string(1000, 'N'),
            dna.substr(3300, k - 1) + "N", dna.substr(0, k - 1), lower, "N" + dna.substr(3000, 200)};

        std::string fa, qfa, expected;
        for (const std::string& s : indexed) fa += ">s\n" + s + "\n";
        const auto kmers = kmer_set(indexed, k);
        for (const std::string& q : queries) {
            qfa += ">q\n" + q + "\n";
            expected += expected_flags(kmers, q, k);
        }
        const std::string fa_path {write_file("letters.fa", fa)}, qfa_path {write_file("letters_q.fa", qfa)};

        const std::string list {tmp("letters.sskm")}, other {tmp("letters_2.sskm")};
        build(build_params(k, m, fa_path, list, 1));
        build(build_params(k, m, fa_path, other, 4));
        EXPECT_EQ(read_file(list), read_file(other)) << "the list depends on the number of threads";
        km::sortedlist::dispatch_width_bytes(km::sortedlist::read_list_header(list).store_width_bytes, [&]<typename store>() {
            auto A = km::sortedlist::BucketedSkmerListReader<store>::open(list);
            EXPECT_EQ(km::sortedlist::union_size(A, A), kmers.size());
        });

        const std::string sequential {query(list, qfa_path, 1)};
        EXPECT_EQ(flags_of(sequential), expected);
        for (const char* chunk : {"1000000", "100", "7"}) {
            setenv("SKLIB_QUERY_CHUNK_BP", chunk, 1);
            EXPECT_EQ(query(list, qfa_path, 3), sequential) << "chunk " << chunk;
        }
        unsetenv("SKLIB_QUERY_CHUNK_BP");
    }
}
