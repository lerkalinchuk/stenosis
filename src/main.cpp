#include "experiments.hpp"
#include <exception>
#include <iostream>

int main() {
    try {
        run_all_experiments("results");
    } catch (const std::exception& e) {
        std::cerr << "Simulation error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}