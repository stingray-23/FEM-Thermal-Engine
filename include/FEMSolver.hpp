#ifndef FEM_SOLVER_HPP
#define FEM_SOLVER_HPP

#include "Mesh.hpp"
#include "SparseMatrixCSR.hpp" // Crucial link to map global container data structures
#include <vector>

class FEMSolver {
private:
    const Mesh& mesh;
    double thermal_diffusivity;

public:
    // Constructor
    FEMSolver(const Mesh& mesh_input, double diffusivity);

    // Assembly loop maps local elements into global CSR containers
    void assembleSystem(SparseMatrixCSR& K_global, SparseMatrixCSR& M_global) const;

    // Numerical solver execution routine
    std::vector<double> solveCG(const SparseMatrixCSR& A, const std::vector<double>& b) const;
};

#endif // FEM_SOLVER_HPP