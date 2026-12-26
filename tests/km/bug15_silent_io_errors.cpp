// Regression tests: a missing, truncated or malformed input used to behave like an empty (or shorter)
// one, and some unwritable outputs were only reported on stderr. All must throw, for any thread count.

#include <gtest/gtest.h>
#include <zlib.h>

#include <filesystem>
#include <stdexcept>
#include <string>

#include "list_fixture.hpp"

using namespace list_fixture;

namespace {

std::string write_truncated_gzip(const std::string& name) {
    const std::string path {tmp(name)};
    gzFile gz {gzopen(path.c_str(), "w")};
    for (uint32_t i {0}; i < 20; ++i) {
        const std::string record {">r\n" + random_dna(20000, i) + "\n"};
        gzwrite(gz, record.data(), static_cast<unsigned>(record.size()));
    }
    gzclose(gz);
    std::filesystem::resize_file(path, std::filesystem::file_size(path) / 2);
    return path;
}

} // namespace

TEST(SilentIoErrors, UnreadableInputThrows) {
    const std::string list {tmp("io.sskm")}, out {tmp("io_out.sskm")};
    build(build_params(21, 11, write_file("io.fa", ">s\n" + random_dna(300, 1) + "\n"), list));

    const std::string dna {random_dna(100, 2)};
    const std::string inputs[] {
        tmp("does_not_exist.fa"),
        ::testing::TempDir(),                                                         // a directory
        write_truncated_gzip("io_truncated.fa.gz"),
        write_file("io_bad.fq", "@r\n" + dna + "\n+\n" + std::string(40, 'I') + "\n"), // quality too short
    };
    for (const std::string& input : inputs) {
        SCOPED_TRACE(input);
        for (unsigned threads : {1u, 4u}) {
            EXPECT_THROW(build(build_params(21, 11, input, out, threads)), std::runtime_error);
            setenv("SKLIB_QUERY_CHUNK_BP", "5000", 1);   // many items queued when the error comes
            EXPECT_THROW(query(list, input, threads), std::runtime_error);
            unsetenv("SKLIB_QUERY_CHUNK_BP");
        }
        auto p = build_params(21, 11, input, out);
        p.max_ram_bytes = 1 << 20;
        EXPECT_THROW(build(p), std::runtime_error);
        p.max_ram_bytes = 0;
        p.ascii = true;
        EXPECT_THROW(build(p), std::runtime_error);
    }
}

TEST(SilentIoErrors, UnwritableOutputThrows) {
    const std::string fa {write_file("io.fa", ">s\n" + random_dna(300, 1) + "\n")};
    std::vector<std::string> outputs {::testing::TempDir()};
    if (std::filesystem::exists("/dev/full")) outputs.push_back("/dev/full");
    for (const std::string& out : outputs) {
        SCOPED_TRACE(out);
        for (bool ascii : {false, true}) {
            auto p = build_params(21, 11, fa, out);
            p.ascii = ascii;
            p.tmp_dir = ::testing::TempDir();
            EXPECT_THROW(build(p), std::runtime_error);
        }
    }
}
