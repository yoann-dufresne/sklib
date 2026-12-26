#include "cli.hpp"
#include "commands.hpp"

#include <iostream>

static int run(const CLIResult& parsed) {
    if (parsed.construct) {
        return run_construct(*parsed.construct);
    }
    if (parsed.query) {
        return run_query(*parsed.query);
    }
    if (parsed.setop) {
        return run_setop(*parsed.setop);
    }

    return 0;
}

int main(int argc, char* argv[]) {
    const int status {run(parse_cli(argc, argv))};

    std::cout.flush();
    if (status == 0 && !std::cout) {
        std::cerr << "Error writing to the standard output" << std::endl;
        return 1;
    }
    return status;
}
