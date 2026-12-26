// Regression test: a set operation (or a construction) whose output is one of its inputs used to
// truncate that input before reading it, then fail. It must be refused with every file intact.

#include <gtest/gtest.h>

#include <filesystem>
#include <functional>
#include <stdexcept>
#include <string>
#include <vector>

#include <algorithms/SetOperations.hpp>

#include "list_fixture.hpp"

using namespace list_fixture;

TEST(OutputIsInput, SetOperationsRefuseAndKeepTheInputs) {
    using namespace km::sortedlist;
    const std::string fa {write_file("inplace_a.fa", ">a\n" + random_dna(500, 1) + "\n")};
    const std::string fb {write_file("inplace_b.fa", ">b\n" + random_dna(500, 2) + "\n")};
    const std::string a {tmp("inplace_A.sskm")}, b {tmp("inplace_B.sskm")}, link {tmp("inplace_link")};
    const std::string other {tmp("inplace_other")};
    build(build_params(21, 11, fa, a));
    build(build_params(21, 11, fb, b));
    std::filesystem::remove(link);
    std::filesystem::create_symlink(a, link);
    const std::string bytes_a {read_file(a)}, bytes_b {read_file(b)};

    dispatch_width_bytes(read_list_header(a).store_width_bytes, [&]<typename store>() {
        auto A = BucketedSkmerListReader<store>::open(a);
        auto B = BucketedSkmerListReader<store>::open(b);
        for (const std::string& out : {a, b, link, ::testing::TempDir() + "./sklib_fixture_inplace_A.sskm"}) {
            EXPECT_THROW(intersection(A, B, out), std::runtime_error) << out;
            EXPECT_THROW(set_union(A, B, out), std::runtime_error) << out;
            EXPECT_THROW(difference(A, B, out), std::runtime_error) << out;
            EXPECT_THROW(symmetric_difference(A, B, out), std::runtime_error) << out;
            MultiSetOpRequest req;
            req.inter_out = other;
            req.union_out = out;
            write_file("inplace_other", "untouched");
            EXPECT_THROW(multi_setop(A, B, req), std::runtime_error) << out;
            EXPECT_EQ(read_file(other), "untouched");
            EXPECT_EQ(read_file(a), bytes_a);
            EXPECT_EQ(read_file(b), bytes_b);
        }
        // Overwriting any other existing file stays allowed.
        EXPECT_NO_THROW(set_union(A, B, other));
        EXPECT_EQ(read_list_header(other).k, 21u);
    });
}

TEST(OutputIsInput, ConstructionRefusesAndKeepsTheInput) {
    const std::string fa {write_file("inplace_c.fa", ">c\n" + random_dna(500, 3) + "\n")};
    const std::string bytes {read_file(fa)};
    for (bool ascii : {false, true}) {
        auto p = build_params(21, 11, fa, fa);
        p.ascii = ascii;
        EXPECT_THROW(build(p), std::runtime_error);
        EXPECT_EQ(read_file(fa), bytes);
    }
}
