#ifndef SPARSE_MATRIX_CSR_HPP
#define SPARSE_MATRIX_CSR_HPP

#include <vector>

class SparseMatrixCSR {
public:
    std::vector<double> values;       // Stores only the non-zero entries
    std::vector<int> col_indices;     // Stores the column index of each non-zero entry
    std::vector<int> row_ptr;         // Stores the index markers for where each row begins/ends
    int num_rows;

    SparseMatrixCSR(int rows);
    SparseMatrixCSR() = default;

    // Fast sparse matrix-vector multiplication routine: y = A * x
    void multiply(const std::vector<double>& x, std::vector<double>& y) const;
    
    // Safety verification check to print data layout sizes
    void printStats() const;
};

#endif // SPARSE_MATRIX_CSR_HPP