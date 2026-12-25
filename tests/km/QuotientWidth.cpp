// Tests for minimizer-prefix quotienting (VSKMER_4) and runtime-selected record width.
//
// Core invariant: dropping the top b φ-minimizer bits from each record (they are implied by the
// bucket id) and storing in the narrowest integer that fits must NOT change any query result.
// We verify that the query output of a quotiented list is byte-identical to a full-width list
// built with the same k/m/buckets, across same-width (u32/u64/u256) and width-dropping
// (u128 -> u64, u256 -> u128) configurations, plus the bit-level behaviour of truncate_skmer and
// the width selectors.

#include <gtest/gtest.h>

#include <cstdint>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

#include <io/Skmer.hpp>
#include <io/Skmerator.hpp>
#include <io/wide_int.hpp>
#include <algorithms/VirtualSkmer.hpp>
#include <algorithms/ParallelQuery.hpp>
#include <algorithms/SortedSkmerListBuilder.hpp>
#include <algorithms/WidthDispatch.hpp>

namespace {

std::string random_dna(uint64_t n, uint32_t seed) {
    std::mt19937 rng(seed);
    static const char alphabet[] = {'A', 'C', 'G', 'T'};
    std::string s;
    s.reserve(n);
    for (uint64_t i = 0; i < n; ++i) s.push_back(alphabet[rng() & 3u]);
    return s;
}

void write_fasta(const std::string& path, const std::string& seq) {
    std::ofstream f(path);
    f << ">seq\n" << seq << "\n";
}

// Build a list with explicit generation/storage widths and quotient bits (the dual-width path the
// CLI drives), returning its path.
template<typename gen, typename store>
std::string build_list(uint64_t k, uint64_t m, const std::string& seq,
                       uint64_t buckets, uint64_t b, const std::string& tag) {
    const std::string in_path  = ::testing::TempDir() + "qw_in_"  + tag + ".fa";
    const std::string out_path = ::testing::TempDir() + "qw_out_" + tag + ".sskm";
    write_fasta(in_path, seq);

    km::sortedlist::SortedListBuildParams params;
    params.k = k;
    params.m = m;
    params.input_path = in_path;
    params.output_path = out_path;
    params.ascii = false;
    params.buckets = buckets;
    params.has_output_file = true;
    km::sortedlist::build_sorted_list<gen, store>(params, b);
    return out_path;
}

// Query every super-k-mer of `qfa` against the list, returning the full presence-flag output as a
// string (the gen-aware sequential driver: parse at gen, route, down-convert to store, search).
template<typename gen, typename store>
std::string query_all(const std::string& list_path, const std::string& qfa) {
    auto reader = km::sortedlist::BucketedSkmerListReader<store>::open(list_path);
    std::stringstream ss;
    km::sortedlist::sequential_query<gen, store>(reader, qfa, ss);
    return ss.str();
}

uint64_t file_size(const std::string& p) {
    std::ifstream f(p, std::ios::binary | std::ios::ate);
    return static_cast<uint64_t>(f.tellg());
}

} // namespace

// ---- truncate_skmer bit behaviour ------------------------------------------------------------

// b == 0, store == gen: a width-preserving copy (pair and sizes unchanged).
TEST(TruncateSkmer, IdentityWhenNoQuotient) {
    const uint64_t k = 15, m = 5; // eff = 2*(2k-m) = 50 bits
    using kuint = uint64_t;
    km::Skmer<kuint>::pair p{0x0123456789ABCDEFull & ((1ull << 50) - 1), 0};
    km::Skmer<kuint> s{p, 3, 4};
    km::Skmer<kuint> t = km::truncate_skmer<kuint, kuint>(k, m, 0, s);
    EXPECT_EQ(t.m_pair.m_value[0], s.m_pair.m_value[0]);
    EXPECT_EQ(t.m_pair.m_value[1], s.m_pair.m_value[1]);
    EXPECT_EQ(t.m_pref_size, 3);
    EXPECT_EQ(t.m_suff_size, 4);
}

// b > 0, same width: keeps exactly the low 2*(2k-m)-b bits, clears the rest, keeps the sizes.
TEST(TruncateSkmer, DropsTopBitsSameWidth) {
    const uint64_t k = 15, m = 5, b = 6; // eff = 50 - 6 = 44 bits retained
    using kuint = uint64_t;
    const uint64_t raw = 0xFFFFFFFFFFFFFFFFull & ((1ull << 50) - 1);
    km::Skmer<kuint> s{km::Skmer<kuint>::pair{raw, 0}, 2, 1};
    km::Skmer<kuint> t = km::truncate_skmer<kuint, kuint>(k, m, b, s);
    EXPECT_EQ(t.m_pair.m_value[0], raw & ((1ull << 44) - 1));
    EXPECT_EQ(t.m_pref_size, 2);
    EXPECT_EQ(t.m_suff_size, 1);
}

// Width drop u128 -> u64: the low (2*(2k-m)-b) bits move into the narrower pair unchanged.
TEST(TruncateSkmer, WidthDrop128To64) {
    const uint64_t k = 40, m = 10, b = 12; // eff = 140 - 12 = 128 bits -> fits a u64 pair exactly
    using gen = __uint128_t;
    using store = uint64_t;
    // A value occupying bits across both 64-bit halves of the meaningful 128-bit range.
    __uint128_t lo = 0xDEADBEEF12345678ull;
    __uint128_t hi = 0x0FEDCBA987654321ull; // 60 bits -> within the retained 128 (lo 64 + hi 64)
    km::Skmer<gen>::pair p{static_cast<gen>(lo | (hi << 64))};
    km::Skmer<gen> s{p, 5, 6};
    km::Skmer<store> t = km::truncate_skmer<gen, store>(k, m, b, s);
    EXPECT_EQ(t.m_pair.m_value[0], static_cast<uint64_t>(lo));
    EXPECT_EQ(t.m_pair.m_value[1], static_cast<uint64_t>(hi));
    EXPECT_EQ(t.m_pref_size, 5);
    EXPECT_EQ(t.m_suff_size, 6);
}

// ---- width selectors --------------------------------------------------------------------------

TEST(WidthDispatch, SelectWidthBoundaries) {
    using km::sortedlist::select_width_bytes;
    EXPECT_EQ(select_width_bytes(1), 4u);
    EXPECT_EQ(select_width_bytes(64), 4u);
    EXPECT_EQ(select_width_bytes(65), 8u);
    EXPECT_EQ(select_width_bytes(128), 8u);
    EXPECT_EQ(select_width_bytes(129), 16u);
    EXPECT_EQ(select_width_bytes(256), 16u);
    EXPECT_EQ(select_width_bytes(257), 32u);   // beyond the __uint128_t pair -> kuint256
    EXPECT_EQ(select_width_bytes(512), 32u);
    EXPECT_THROW(select_width_bytes(513), std::runtime_error);
}

TEST(WidthDispatch, EffectiveBucketBits) {
    using km::sortedlist::effective_bucket_bits;
    EXPECT_EQ(effective_bucket_bits(10, 1), 0u);      // 1 bucket -> no prefix
    EXPECT_EQ(effective_bucket_bits(10, 4096), 12u);  // log2(4096), 12 < 2m=20
    EXPECT_EQ(effective_bucket_bits(3, 4096), 6u);    // clamped to 2m = 6
    EXPECT_EQ(effective_bucket_bits(8, 256), 8u);     // log2(256) == 2m
}

// ---- query equivalence: quotiented == full-width ----------------------------------------------

// Same width (u64): a quotiented list (b>0) returns exactly what the full-width list returns.
TEST(QuotientEquivalence, SameWidthU64) {
    constexpr uint64_t k = 25, m = 11; // 4k-2m = 78 -> u64; b = log2(256)=8 < 2m=22
    const std::string seq = random_dna(3000, 4242);
    const std::string qfa = ::testing::TempDir() + "qw_q_u64.fa";
    write_fasta(qfa, seq + random_dna(1500, 99)); // present + mostly-absent

    const std::string full = build_list<uint64_t, uint64_t>(k, m, seq, 256, 0, "u64_full");
    const std::string quot = build_list<uint64_t, uint64_t>(k, m, seq, 256, 8, "u64_quot");

    EXPECT_EQ((query_all<uint64_t, uint64_t>(full, qfa)),
              (query_all<uint64_t, uint64_t>(quot, qfa)));
}

// Small width (u32) quotient is also transparent.
TEST(QuotientEquivalence, SameWidthU32) {
    constexpr uint64_t k = 15, m = 5; // 4k-2m = 50 -> u32; b = log2(64)=6 < 2m=10
    const std::string seq = random_dna(2000, 7);
    const std::string qfa = ::testing::TempDir() + "qw_q_u32.fa";
    write_fasta(qfa, seq + random_dna(1000, 77));

    const std::string full = build_list<uint32_t, uint32_t>(k, m, seq, 64, 0, "u32_full");
    const std::string quot = build_list<uint32_t, uint32_t>(k, m, seq, 64, 6, "u32_quot");

    EXPECT_EQ((query_all<uint32_t, uint32_t>(full, qfa)),
              (query_all<uint32_t, uint32_t>(quot, qfa)));
}

// Width drop u128 -> u64: generate wide, store narrow. Output matches the full u128 list, and the
// quotiented file is strictly smaller on disk (24-byte vs 40-byte records).
TEST(QuotientEquivalence, WidthDrop128To64) {
    constexpr uint64_t k = 40, m = 10; // 4k-2m = 140 -> u128; b = log2(4096)=12; store 128 -> u64
    const std::string seq = random_dna(6000, 2024);
    const std::string qfa = ::testing::TempDir() + "qw_q_drop.fa";
    write_fasta(qfa, seq + random_dna(2500, 31));

    const std::string full = build_list<__uint128_t, __uint128_t>(k, m, seq, 4096, 0, "drop_full");
    const std::string quot = build_list<__uint128_t, uint64_t>(k, m, seq, 4096, 12, "drop_quot");

    EXPECT_EQ((query_all<__uint128_t, __uint128_t>(full, qfa)),
              (query_all<__uint128_t, uint64_t>(quot, qfa)));

    EXPECT_LT(file_size(quot), file_size(full)) << "narrower records should shrink the file";
}

// The quotiented (width-dropping) list must give identical parallel and sequential query output.
TEST(QuotientEquivalence, ParallelMatchesSequentialQuotiented) {
    constexpr uint64_t k = 40, m = 10;
    const std::string seq = random_dna(5000, 55);
    const std::string qfa = ::testing::TempDir() + "qw_par.fa";
    write_fasta(qfa, seq + random_dna(2000, 66));

    const std::string quot = build_list<__uint128_t, uint64_t>(k, m, seq, 4096, 12, "par_quot");

    const std::string expected = query_all<__uint128_t, uint64_t>(quot, qfa);
    for (unsigned threads : {2u, 4u, 8u}) {
        auto reader = km::sortedlist::BucketedSkmerListReader<uint64_t>::open(quot);
        std::stringstream got;
        km::sortedlist::parallel_query<__uint128_t, uint64_t>(reader, qfa, got, threads);
        ASSERT_EQ(expected, got.str()) << "parallel diverges at threads=" << threads;
    }
}

// Every k-mer of the source sequence is reported present in a quotiented list built from it.
TEST(QuotientEquivalence, AllSourceKmersPresent) {
    constexpr uint64_t k = 40, m = 10;
    const std::string seq = random_dna(4000, 9);
    const std::string qfa = ::testing::TempDir() + "qw_present.fa";
    write_fasta(qfa, seq);

    const std::string quot = build_list<__uint128_t, uint64_t>(k, m, seq, 4096, 12, "present_quot");
    const std::string out = query_all<__uint128_t, uint64_t>(quot, qfa);
    ASSERT_FALSE(out.empty());
    for (char c : out)
        ASSERT_TRUE(c == '1' || c == ',' || c == '\n')
            << "a source k-mer is reported absent ('0') in its own quotiented list";
}

// ---- 256-bit backend: large-k lists exceeding the __uint128_t pair (256-bit) -------------------

// Same width (kuint256): a quotiented large-k list (b>0) returns exactly what the full-width list
// returns. k=75 needs 2*(2k-m)=278 bits, beyond the 256-bit __uint128_t pair -> 32-byte records.
TEST(QuotientEquivalence, SameWidthU256) {
    constexpr uint64_t k = 75, m = 11; // 2*(2k-m)=278 -> kuint256; b=log2(4096)=12 < 2m=22
    const std::string seq = random_dna(8000, 1234);
    const std::string qfa = ::testing::TempDir() + "qw_q_u256.fa";
    write_fasta(qfa, seq + random_dna(3000, 88)); // present + mostly-absent

    const std::string full = build_list<km::kuint256, km::kuint256>(k, m, seq, 4096, 0, "u256_full");
    const std::string quot = build_list<km::kuint256, km::kuint256>(k, m, seq, 4096, 12, "u256_quot");

    EXPECT_EQ((query_all<km::kuint256, km::kuint256>(full, qfa)),
              (query_all<km::kuint256, km::kuint256>(quot, qfa)));
}

// Width drop kuint256 -> u128: generate at 512-bit, store at 256-bit. k=70 needs 258 bits (gen
// kuint256); after dropping b=12 the record fits 246 bits -> a __uint128_t store. Output matches
// the full kuint256 list and the narrower store shrinks the file. This is the case where the
// quotient-mask reference MUST be kuint256: the 258-bit full skmer overflows a __uint128_t pair.
TEST(QuotientEquivalence, WidthDrop256To128) {
    constexpr uint64_t k = 70, m = 11; // 2*(2k-m)=258 -> kuint256; b=12; store 246 -> __uint128_t
    const std::string seq = random_dna(8000, 2025);
    const std::string qfa = ::testing::TempDir() + "qw_q_drop256.fa";
    write_fasta(qfa, seq + random_dna(3000, 41));

    const std::string full = build_list<km::kuint256, km::kuint256>(k, m, seq, 4096, 0, "drop256_full");
    const std::string quot = build_list<km::kuint256, __uint128_t>(k, m, seq, 4096, 12, "drop256_quot");

    EXPECT_EQ((query_all<km::kuint256, km::kuint256>(full, qfa)),
              (query_all<km::kuint256, __uint128_t>(quot, qfa)));

    EXPECT_LT(file_size(quot), file_size(full)) << "narrower records should shrink the file";
}

// Every k-mer of the source sequence is reported present in a quotiented 256-bit list built from it.
TEST(QuotientEquivalence, AllSourceKmersPresentU256) {
    constexpr uint64_t k = 75, m = 11;
    const std::string seq = random_dna(6000, 17);
    const std::string qfa = ::testing::TempDir() + "qw_present_u256.fa";
    write_fasta(qfa, seq);

    const std::string quot = build_list<km::kuint256, km::kuint256>(k, m, seq, 4096, 12, "present_u256");
    const std::string out = query_all<km::kuint256, km::kuint256>(quot, qfa);
    ASSERT_FALSE(out.empty());
    for (char c : out)
        ASSERT_TRUE(c == '1' || c == ',' || c == '\n')
            << "a source k-mer is reported absent ('0') in its own quotiented 256-bit list";
}

// ---- backward compatibility: a hand-written VSKMER_3 file still reads as 64-bit, b=0 ----------

// Legacy VSKMER_3 files carry a φ-only minimizer slot; the ψ-permuted reader (VSKMER_5) MUST
// reject them (rebuild required). (Pre-V5 this read the V3 file as a single bucket.)
TEST(QuotientWidth, RejectsLegacyV3) {
    constexpr uint64_t k = 15, m = 5;

    // Hand-write the legacy V3 layout: magic, k, m, count(0), n_buckets, directory — no payload.
    const std::string v3_path = ::testing::TempDir() + "legacy_v3.bin";
    {
        std::ofstream out(v3_path, std::ios::binary);
        const uint64_t magic = km::sortedlist::util::ENDIANNESS_SANITY_INTEGER_V3;
        const uint64_t kk = k, mm = m, count = 0, n_buckets = 1;
        const km::sortedlist::BucketDirEntry dir{0, count};
        out.write(reinterpret_cast<const char*>(&magic), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&kk), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&mm), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&count), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&n_buckets), sizeof(uint64_t));
        out.write(reinterpret_cast<const char*>(&dir), sizeof(km::sortedlist::BucketDirEntry));
    }

    EXPECT_THROW(km::sortedlist::read_list_header(v3_path), std::runtime_error);
    EXPECT_THROW(km::sortedlist::BucketedSkmerListReader<uint64_t>::open(v3_path), std::runtime_error);
}

// ---- reader search strategies ------------------------------------------------------------------

// The reader picks a scan, a binary search or the lazily built column tables from the bucket's
// shape. Whichever answers, the flags are those of the generic span search over the whole bucket.
// Small m gives the long minimizer runs that trigger the tables. The 4 threads share one reader, so
// the tables of a bucket are built while others search it.
template<typename kuint>
void expect_reader_matches_span_search(uint64_t k, uint64_t m, uint64_t buckets, uint64_t b, const std::string& tag) {
    const std::string seq = random_dna(40000, 7);
    std::string mutated = seq.substr(0, 10000);
    for (size_t i = 0; i < mutated.size(); i += 40) mutated[i] = mutated[i] == 'A' ? 'C' : 'A';
    const std::string qfa = ::testing::TempDir() + "qw_search_" + tag + ".fa";
    write_fasta(qfa, mutated + random_dna(3000, 8) + seq.substr(35000));
    auto reader = km::sortedlist::BucketedSkmerListReader<kuint>::open(
        build_list<kuint, kuint>(k, m, seq, buckets, b, "search_" + tag));

    km::SkmerManipulator<kuint> full {k, m}, stored {k, m, b};
    std::vector<km::Skmer<kuint>> queries;
    std::vector<std::vector<uint8_t>> expected;
    km::FileSkmerator<kuint> skmerator {full, qfa};
    size_t present = 0, absent = 0;
    for (const km::Skmer<kuint> q : skmerator) {
        queries.push_back(q);
        expected.push_back(km::sortedlist::search_kmers_in_span<kuint>(
            stored, reader.load_bucket(reader.bucket_of(q)), km::truncate_skmer<kuint, kuint>(k, m, b, q)));
        for (uint8_t f : expected.back()) ++(f ? present : absent);
    }
    ASSERT_GT(present, 1000u);
    ASSERT_GT(absent, 1000u);

    std::vector<size_t> wrong(4, 0);
    std::vector<std::thread> threads;
    for (size_t t = 0; t < wrong.size(); ++t)
        threads.emplace_back([&, t] {
            for (size_t i = 0; i < queries.size(); ++i) wrong[t] += reader.query_skmer(queries[i]) != expected[i];
        });
    for (std::thread& t : threads) t.join();
    for (size_t w : wrong) EXPECT_EQ(w, 0u) << tag;

    // Releasing and reloading must work with and without column-table storage.
    for (uint64_t id = 0; id < reader.n_buckets(); ++id) reader.release_bucket(id);
    for (size_t i = 0; i < queries.size(); ++i)
        ASSERT_EQ(reader.query_skmer(queries[i]), expected[i]) << tag;
}

TEST(ReaderSearch, MatchesSpanSearch) {
    expect_reader_matches_span_search<uint32_t>(15, 2, 4, 2, "u32_tables");
    expect_reader_matches_span_search<uint32_t>(15, 9, 4, 2, "u32_scan");
    expect_reader_matches_span_search<uint64_t>(31, 1, 1, 0, "u64_tables");
    expect_reader_matches_span_search<uint64_t>(31, 3, 1, 0, "u64_binary");
    expect_reader_matches_span_search<uint64_t>(31, 21, 16, 4, "u64_scan");
    expect_reader_matches_span_search<__uint128_t>(63, 1, 1, 0, "u128_tables");
    expect_reader_matches_span_search<km::kuint256>(95, 1, 1, 0, "u256_tables");
}
