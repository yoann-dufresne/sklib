#pragma once

// Helpers shared by the end-to-end tests: write small files, build a list the way `sskm construct` does.

#include <gtest/gtest.h>

#include <cstdint>
#include <fstream>
#include <algorithm>
#include <cctype>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <algorithms/ParallelQuery.hpp>
#include <algorithms/SortedSkmerListBuilder.hpp>
#include <algorithms/WidthDispatch.hpp>

namespace list_fixture
{

inline std::string tmp(const std::string& name) { return ::testing::TempDir() + "sklib_fixture_" + name; }

inline std::string random_dna(uint64_t n, uint32_t seed, const std::string& alphabet = "ACGT") {
    std::mt19937 rng(seed);
    std::string s;
    for (uint64_t i {0}; i < n; ++i) s.push_back(alphabet[rng() % alphabet.size()]);
    return s;
}

inline std::string write_file(const std::string& name, const std::string& content) {
    const std::string path {tmp(name)};
    std::ofstream(path, std::ios::binary) << content;
    return path;
}

inline std::string read_file(const std::string& path) {
    std::ostringstream ss;
    ss << std::ifstream(path, std::ios::binary).rdbuf();
    return ss.str();
}

inline km::sortedlist::SortedListBuildParams build_params(uint64_t k, uint64_t m, const std::string& input,
                                                          const std::string& output, unsigned threads = 2) {
    km::sortedlist::SortedListBuildParams p;
    p.k = k;
    p.m = m;
    p.input_path = input;
    p.output_path = output;
    p.has_output_file = true;
    p.buckets = 16;
    p.n_threads = threads;
    return p;
}

inline void build(const km::sortedlist::SortedListBuildParams& p) {
    using namespace km::sortedlist;
    const uint64_t b {quotient_bits_for(p)};
    dispatch_width_bytes(select_generation_width_bytes(p.k, p.m), [&]<typename gen>() {
        dispatch_width_bytes(select_width_bytes(2 * (2 * p.k - p.m) - b), [&]<typename store>() {
            build_sorted_list<gen, store>(p, b);
        });
    });
}

// Text written by `sskm query -l list -i fasta -t threads`.
inline std::string query(const std::string& list, const std::string& fasta, unsigned threads) {
    using namespace km::sortedlist;
    const ListHeaderInfo h {read_list_header(list)};
    const uint64_t gen_w {std::max<uint64_t>(select_generation_width_bytes(h.k, h.m), h.store_width_bytes)};
    std::ostringstream os;
    dispatch_width_bytes(gen_w, [&]<typename gen>() {
        dispatch_width_bytes(h.store_width_bytes, [&]<typename store>() {
            auto reader = BucketedSkmerListReader<store>::open(list);
            if (threads == 1) sequential_query<gen, store>(reader, fasta, os);
            else              parallel_query<gen, store>(reader, fasta, os, threads);
        });
    });
    return os.str();
}

// ---- reference implementation, independent of the library: plain strings and std::set ----

inline std::string canonical(const std::string& kmer) {
    std::string rc(kmer.rbegin(), kmer.rend());
    for (char& c : rc) c = c == 'A' ? 'T' : c == 'C' ? 'G' : c == 'G' ? 'C' : 'A';
    return std::min(kmer, rc);
}

// Upper case, U read as T.
inline std::string normalized(std::string s) {
    for (char& c : s) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        if (c == 'U') c = 'T';
    }
    return s;
}

inline bool acgt_only(const std::string& s) { return s.find_first_not_of("ACGT") == std::string::npos; }

// The k-mers holding any other letter do not exist.
inline std::set<std::string> kmer_set(const std::vector<std::string>& seqs, uint64_t k) {
    std::set<std::string> out;
    for (const std::string& s : seqs)
        for (uint64_t i {0}; i + k <= s.size(); ++i) {
            const std::string kmer {normalized(s.substr(i, k))};
            if (acgt_only(kmer)) out.insert(canonical(kmer));
        }
    return out;
}

// One '0'/'1' per k-mer of `seq`, in order.
inline std::string expected_flags(const std::set<std::string>& kmers, const std::string& seq, uint64_t k) {
    std::string out;
    for (uint64_t i {0}; i + k <= seq.size(); ++i) {
        const std::string kmer {normalized(seq.substr(i, k))};
        out += acgt_only(kmer) && kmers.count(canonical(kmer)) ? '1' : '0';
    }
    return out;
}

// The flags of a query output, without its commas and line breaks.
inline std::string flags_of(const std::string& text) {
    std::string out;
    for (char c : text) if (c != ',' && c != '\n') out += c;
    return out;
}

} // namespace list_fixture
