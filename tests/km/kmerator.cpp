#include <iostream>
#include <cstdlib>
#include <gtest/gtest.h>
#include <string>

#include <io/Kmerator.hpp>
#include "test_data.hpp"

using namespace std;


static const std::string fa0 {test_data("fasta0.fa")};


TEST(Kmerator, init)
{
    using kuint = uint64_t;

    km::KmerManipulator<kuint> manip {5};
    km::FileKmerator<kuint> kmerator {fa0, manip};

    uint64_t nb_kmer {0};
    for ([[maybe_unused]]km::Kmer<kuint> kmer : kmerator)
        nb_kmer += 1;
 
    EXPECT_EQ(nb_kmer, 24);
}

TEST(Kmerator, SkipAmbiguousWindows)
{
    const std::string path {test_data("kmerator-ambiguous.fa")};
    km::KmerManipulator<uint64_t> manip {5};
    km::FileKmerator<uint64_t> kmers {path, manip};
    size_t count {0};
    for ([[maybe_unused]] auto kmer : kmers)
        ++count;
    EXPECT_EQ(count, 4u);
}
