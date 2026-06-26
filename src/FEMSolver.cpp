#include "FEMSolver.hpp"
#include <cmath>
#include <array>
#include <iostream>

FEMSolver::FEMSolver(const Mesh& mesh_input, double diffusivity) 
    : mesh(mesh_input) {
    thermal_diffusivity = diffusivity;
}

void FEMSolver::assembleSystem(SparseMatrixCSR& K_global, SparseMatrixCSR& M_global) const {
    int num_nodes = mesh.nodes.size();
    
    // Create clear, temporary dense matrices to accumulate shared nodal element values correctly
    std::vector<std::vector<double>> dense_K(num_nodes, std::vector<double>(num_nodes, 0.0));
    std::vector<std::vector<double>> dense_M(num_nodes, std::vector<double>(num_nodes, 0.0));

    // Loop over elements and sum up contributions natively without duplicates
    for (const auto& elem : mesh.elements) {
        int i1 = elem.node_ids[0];
        int i2 = elem.node_ids[1];
        int i3 = elem.node_ids[2];

        const Node& n1 = mesh.nodes[i1];
        const Node& n2 = mesh.nodes[i2];
        const Node& n3 = mesh.nodes[i3];

        // Triangle Area calculation
        double area = 0.5 * std::abs(n1.x * (n2.y - n3.y) + n2.x * (n3.y - n1.y) + n3.x * (n1.y - n2.y));
        if (area < 1e-12) continue;

        std::array<double, 3> b = {n2.y - n3.y, n3.y - n1.y, n1.y - n2.y};
        std::array<double, 3> c = {n3.x - n2.x, n1.x - n3.x, n2.x - n1.x};

        double stiffness_factor = thermal_diffusivity / (4.0 * area);
        double mass_factor = area / 12.0;

        // Accumulate values inside our temporary dense grid map cleanly
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                int row = elem.node_ids[i];
                int col = elem.node_ids[j];
                
                dense_K[row][col] += stiffness_factor * (b[i] * b[j] + c[i] * c[j]);
                dense_M[row][col] += (i == j) ? (mass_factor * 2.0) : mass_factor;
            }
        }
    }

    // Now, flatten the clean dense arrays directly into structured CSR storage
    K_global.num_rows = num_nodes;
    M_global.num_rows = num_nodes;
    K_global.row_ptr.assign(num_nodes + 1, 0);
    M_global.row_ptr.assign(num_nodes + 1, 0);

    K_global.values.clear(); K_global.col_indices.clear();
    M_global.values.clear(); M_global.col_indices.clear();

    int nz_count = 0;
    for (int i = 0; i < num_nodes; ++i) {
        K_global.row_ptr[i] = nz_count;
        M_global.row_ptr[i] = nz_count;
        for (int j = 0; j < num_nodes; ++j) {
            // Store all structural entries to keep row sizes uniform for our CG matrix multiplication loop
            K_global.values.push_back(dense_K[i][j]);
            K_global.col_indices.push_back(j);
            
            M_global.values.push_back(dense_M[i][j]);
            M_global.col_indices.push_back(j);
            nz_count++;
        }
    }
    K_global.row_ptr[num_nodes] = nz_count;
    M_global.row_ptr[num_nodes] = nz_count;
}

std::vector<double> FEMSolver::solveCG(const SparseMatrixCSR& A, const std::vector<double>& b) const {
    int n = b.size();
    std::vector<double> x(n, 0.0); 
    std::vector<double> r = b;     
    std::vector<double> p = r;     
    std::vector<double> Ap(n);
    
    double rsold = 0.0;
    for (double val : r) rsold += val * val;
    if (rsold < 1e-10) return x;

    for (int iter = 0; iter < 200; ++iter) {
        A.multiply(p, Ap);
        double p_Ap = 0.0;
        for (int i = 0; i < n; ++i) p_Ap += p[i] * Ap[i];
        
        double alpha = rsold / (p_Ap + 1e-15);
        for (int i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
        }

        double rsnew = 0.0;
        for (double val : r) rsnew += val * val;
        if (std::sqrt(rsnew) < 1e-6) break; 

        double beta = rsnew / rsold;
        for (int i = 0; i < n; ++i) p[i] = r[i] + beta * p[i];
        rsold = rsnew;
    }
    return x;
}