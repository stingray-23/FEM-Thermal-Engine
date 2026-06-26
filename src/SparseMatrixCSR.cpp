#include "SparseMatrixCSR.hpp"
#include <iostream>

SparseMatrixCSR::SparseMatrixCSR(int rows) : num_rows(rows) {
    row_ptr.resize(rows + 1, 0);
}

void SparseMatrixCSR::multiply(const std::vector<double>& x, std::vector<double>& y) const {
    y.assign(num_rows, 0.0);

    // This loop parses rows sequentially from the contiguous memory arrays
    for (int i = 0; i < num_rows; ++i) {
        double sum = 0.0;
        int row_start = row_ptr[i];
        int row_end = row_ptr[i + 1];
        
        for (int j = row_start; j < row_end; ++j) {
            sum += values[j] * x[col_indices[j]];
        }
        y[i] = sum;
    }
}

void SparseMatrixCSR::printStats() const {
    std::cout << "\n===============================" << std::endl;
    std::cout << "     LINEAR ALGEBRA ENGINE     " << std::endl;
    std::cout << "===============================" << std::endl;
    std::cout << "Matrix Rows:         " << num_rows << std::endl;
    std::cout << "Non-Zero Storage Elements: " << values.size() << std::endl;
    std::cout << "===============================\n" << std::endl;
}