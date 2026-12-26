#pragma once

// Helpers shared by the end-to-end tests: write small files, build a list the way `sskm construct` does.

#include <gtest/gtest.h>

#include <cstdint>
#include <fstream>
#include <random>
#include <sstream>
#include <string>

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

} // namespace list_fixture
