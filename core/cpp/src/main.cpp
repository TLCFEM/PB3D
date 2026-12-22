//
//  main.cpp -- entry point.  Usage:  pb3d <model.in> [history.dat]
//
#include "analysis.hpp"
#include "model.hpp"

#include <format>
#include <iostream>
#include <string>

int main(int argc, char** argv) {
    try {
        std::string input;
        if(argc < 2) {
            std::cout << " INPUT BUILDING MODEL FILE:\n";
            std::getline(std::cin, input);
        }
        else {
            input = argv[1];
        }
        const std::string history = argc > 2 ? argv[2] : "";
        pb3d::Analysis analysis(pb3d::parse(input, history));
        analysis.run();
    }
    catch(const std::exception& e) {
        std::cerr << std::format("\n *** {} ***\n", e.what());
        return 1;
    }
    return 0;
}
