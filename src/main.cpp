#include <iostream>
#include <string>
#include "turbo_grid_interface.h"

static void print_usage(const char* prog) {
    std::cout << "Usage: " << prog << " <config.txt>\n"
              << "  <config.txt>  case configuration file. Input sections are read from\n"
              << "                <case_dir>/Airfoils/sections/, where <case_dir> is the\n"
              << "                directory of the config file (or `path_for_run` if set).\n"
              << "                Output files are written to the current directory.\n";
}

int main(int argc, char* argv[]) {
    if (argc < 2) {
        print_usage(argv[0]);
        return 1;
    }
    const std::string arg = argv[1];
    if (arg == "-h" || arg == "--help") {
        print_usage(argv[0]);
        return 0;
    }

    if (grid_type == 1) {
        return turbo_grid_interface(arg);
    }
    std::cout << "IARM - AirfoilGrid: not implemented yet." << std::endl;
    return 0;
}
