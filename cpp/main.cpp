#include "az_topology.hpp"
#include <iostream>

using namespace az;

void run_example_1() {
    std::cout << "--- Example 1: Basic running example (n = 3) ---" << std::endl;
    CoveringSpace space(3);
    space.add_granule({1, 2});
    space.add_granule({2, 3});

    AlexandrovPoset poset(space);
    IncidenceAlgebra algebra(poset);
    
    int64_t D_az = algebra.compute_az_obstruction();
    size_t gamma = CechStabilization::compute_gamma(space);
    bool ppb = SimplicialComplex::check_ppb(space);

    std::cout << "AZ-Obstruction Trace (D_az): " << D_az << std::endl;
    std::cout << "Cech Stabilization (gamma): " << gamma << std::endl;
    std::cout << "Principal Posetic Basis (PPB): " << (ppb ? "Satisfied" : "Failed") << std::endl;
    
    std::cout << "\nMobius Inversion Matrix mu(x,y):" << std::endl;
    for (size_t i = 0; i < algebra.dim; ++i) {
        for (size_t j = 0; j < algebra.dim; ++j) {
            std::cout << std::setw(3) << algebra.mu[i][j] << " ";
        }
        std::cout << std::endl;
    }
    std::cout << std::endl;
}

void run_example_2() {
    std::cout << "--- Example 2: Extended running example (n = 4) ---" << std::endl;
    CoveringSpace space(4);
    space.add_granule({1, 2});
    space.add_granule({2, 3});
    space.add_granule({3, 4});

    AlexandrovPoset poset(space);
    IncidenceAlgebra algebra(poset);
    
    int64_t D_az = algebra.compute_az_obstruction();
    size_t gamma = CechStabilization::compute_gamma(space);
    bool ppb = SimplicialComplex::check_ppb(space);

    std::cout << "AZ-Obstruction Trace (D_az): " << D_az << std::endl;
    std::cout << "Cech Stabilization (gamma): " << gamma << std::endl;
    std::cout << "Principal Posetic Basis (PPB): " << (ppb ? "Satisfied" : "Failed") << std::endl;
    
    std::cout << "\nMobius Inversion Matrix mu(x,y):" << std::endl;
    for (size_t i = 0; i < algebra.dim; ++i) {
        for (size_t j = 0; j < algebra.dim; ++j) {
            std::cout << std::setw(3) << algebra.mu[i][j] << " ";
        }
        std::cout << std::endl;
    }
    std::cout << std::endl;
}

void run_example_3() {
    std::cout << "--- Example 3: S^1 Periodic Ring (n = 4) ---" << std::endl;
    CoveringSpace space(4);
    space.add_granule({1, 2});
    space.add_granule({2, 3});
    space.add_granule({3, 4});
    space.add_granule({4, 1});

    AlexandrovPoset poset(space);
    IncidenceAlgebra algebra(poset);
    
    int64_t D_az = algebra.compute_az_obstruction();
    size_t gamma = CechStabilization::compute_gamma(space);
    bool ppb = SimplicialComplex::check_ppb(space);

    std::cout << "AZ-Obstruction Trace (D_az): " << D_az << std::endl;
    std::cout << "Cech Stabilization (gamma): " << gamma << std::endl;
    std::cout << "Principal Posetic Basis (PPB): " << (ppb ? "Satisfied" : "Failed") << std::endl;
    
    if (D_az == 0 && gamma == 2 && !ppb) {
        std::cout << "[SUCCESS] Mathematical predictions for periodic S^1 flawlessly confirmed." << std::endl;
    } else {
        std::cout << "[FAILURE] Expected D_az = 0, gamma = 2, PPB=false." << std::endl;
    }
    std::cout << std::endl;
}

int main() {
    std::cout << "==================================================" << std::endl;
    std::cout << "   AZ-Obstruction Topology Computational Engine   " << std::endl;
    std::cout << "==================================================\n" << std::endl;
    
    run_example_1();
    run_example_2();
    run_example_3();
    
    return 0;
}
