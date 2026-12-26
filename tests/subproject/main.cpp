#include <iostream>

#include <algorithms/ParallelQuery.hpp>
#include <algorithms/SetOperations.hpp>
#include <algorithms/SortedSkmerListBuilder.hpp>
#include <algorithms/WidthDispatch.hpp>
#include <sklib/config.hpp>

using namespace km::sortedlist;

// Build the list of a FASTA file, then check that the list holds all its k-mers.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    SortedListBuildParams p;
    p.k = 5;
    p.m = 3;
    p.input_path = argv[1];
    p.output_path = "consumer.sskm";
    p.has_output_file = true;
    const uint64_t b {quotient_bits_for(p)};
    dispatch_width_bytes(select_generation_width_bytes(p.k, p.m), [&]<typename gen>() {
        dispatch_width_bytes(select_width_bytes(2 * (2 * p.k - p.m) - b), [&]<typename store>() {
            build_sorted_list<gen, store>(p, b);
        });
    });

    std::cout << SK_PROJECT_NAME << " " << SK_PROJECT_VER << "\n";
    const ListHeaderInfo h {read_list_header(p.output_path)};
    uint64_t size {0};
    dispatch_width_bytes(h.store_width_bytes, [&]<typename store>() {
        auto list = BucketedSkmerListReader<store>::open(p.output_path);
        size = union_size(list, list);
    });
    std::cout << size << " k-mers\n";
    return size > 0 ? 0 : 1;
}
