#include <iostream>
#include <vector>
#include <fstream>
#include <string>
#include <cmath>
#include "Mesh.hpp"
#include "SparseMatrixCSR.hpp"
#include "FEMSolver.hpp"

int main() {
    std::cout << "====================================================" << std::endl;
    std::cout << "    EXECUTING 2D IMPLICIT FEM COMPUTATIONAL HEAT SOLVER" << std::endl;
    std::cout << "====================================================" << std::endl;

    // 1. Automatically generate a high-resolution refined mesh grid
    Mesh sim_mesh;
    int divisions = 20; // Slices the plate into a 20x20 element grid (441 nodes)
    double step_size = 1.0 / divisions;

    for (int j = 0; j <= divisions; ++j) {
        for (int i = 0; i <= divisions; ++i) {
            // Reverted coordinate bounds scale to crisp 0.0 to 1.0 meter boundary limits
            sim_mesh.nodes.push_back({i * step_size, j * step_size});
        }
    }

    for (int j = 0; j < divisions; ++j) {
        for (int i = 0; i < divisions; ++i) {
            int row_offset = divisions + 1;
            int n0 = j * row_offset + i;
            int n1 = n0 + 1;
            int n2 = (j + 1) * row_offset + i;
            int n3 = n2 + 1;

            sim_mesh.elements.push_back({{n0, n1, n3}, 1}); 
            sim_mesh.elements.push_back({{n0, n3, n2}, 1}); 
        }
    }
    sim_mesh.printSummary();

    // Export Mesh Layout for MATLAB
    std::ofstream mesh_file("mesh_config.txt");
    if (mesh_file.is_open()) {
        mesh_file << sim_mesh.nodes.size() << " " << sim_mesh.elements.size() << "\n";
        for (const auto& node : sim_mesh.nodes) mesh_file << node.x << " " << node.y << "\n";
        for (const auto& elem : sim_mesh.elements) {
            mesh_file << elem.node_ids[0] << " " << elem.node_ids[1] << " " << elem.node_ids[2] << "\n";
        }
        mesh_file.close();
    }

    // Initialize Solver with high thermal diffusivity parameters
    double alpha = 0.5;
    FEMSolver solver(sim_mesh, alpha);

    SparseMatrixCSR K_matrix;
    SparseMatrixCSR M_matrix;
    solver.assembleSystem(K_matrix, M_matrix);
    K_matrix.printStats();

    // Initial Temperatures setup
    int total_nodes = sim_mesh.nodes.size();
    std::vector<double> temperature(total_nodes, 20.0); // Ambient start at 20°C
    temperature[0] = 100.0;                             // Fixed thermal source boundary condition

    // --- UNCONDITIONALLY STABLE IMPLICIT TIME PARAMETERS ---
    double dt = 0.01;       // Massive 100ms step size (Completely bypasses CFL explicit limit!)
    int total_steps = 1000; // 100 steps * 0.1s = 10.0 full seconds of deep heat propagation
    
    std::cout << "Assembling Implicit System Matrix (A = M + dt*K)..." << std::endl;
    
    // Construct Global System Matrix A = M + dt * K
    SparseMatrixCSR A_implicit = M_matrix; 
    for (size_t i = 0; i < A_implicit.values.size(); ++i) {
        A_implicit.values[i] += dt * K_matrix.values[i];
    }

    // Enforce Dirichlet Boundary Conditions on the Left-Hand Side Matrix A
    // Force Node 0 row to behave as an Identity matrix row
    for (int j = A_implicit.row_ptr[0]; j < A_implicit.row_ptr[1]; ++j) {
        A_implicit.values[j] = (A_implicit.col_indices[j] == 0) ? 1.0 : 0.0;
    }

    std::cout << "Starting implicit transient simulation loop..." << std::endl;

    for (int step = 1; step <= total_steps; ++step) {
        std::vector<double> RHS(total_nodes, 0.0);

        // Implicit Formulation RHS: b = M * Tn
        M_matrix.multiply(temperature, RHS);

        // Hard lock the fixed boundary condition value inside the RHS load vector
        RHS[0] = 100.0;

        // Solve the implicit system: (M + dt*K) * T^{n+1} = M * T^n via Conjugate Gradient
        temperature = solver.solveCG(A_implicit, RHS);
        
        // Ensure explicit boundary verification lock post-solve
        temperature[0] = 100.0; 

        // Export every single step frame since our steps are physically meaningful now
        std::string filename = "heat_step_" + std::to_string(step) + ".txt";
        std::ofstream step_file(filename);
        if (step_file.is_open()) {
            for (double T : temperature) step_file << T << "\n";
            step_file.close();
            std::cout << " >> Saved frame tracking to '" << filename << "' (Time: " << step * dt << "s)" << std::endl;
        }
    }

    std::cout << "\n====================================================" << std::endl;
    std::cout << "    SIMULATION SUCCESSFUL. IMPLICIT SOLVE MET!      " << std::endl;
    std::cout << "====================================================" << std::endl;

    return 0;
}