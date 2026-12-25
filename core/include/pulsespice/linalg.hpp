#pragma once

#include <complex>
#include <utility>
#include <vector>

namespace pulsespice {

struct LinearSolveInfo {
    bool ok = false;
    bool used_sparse = false;
    int dim = 0;
    int input_nnz = 0;
    int factor_nnz = 0;
    double residual_inf = 0.0;
};

// High-performance dense linear solver with partial pivoting + iterative refinement
class DenseSystem {
public:
    explicit DenseSystem(int n = 0);
    void resize(int n);
    void clear();
    int size() const { return n_; }

    inline void add(int r, int c, double val) {
        if (r >= 0 && c >= 0 && r < n_ && c < n_) {
            A_[static_cast<size_t>(r) * n_ + c] += val;
        }
    }
    inline void addRhs(int r, double val) {
        if (r >= 0 && r < n_) b_[r] += val;
    }
    inline double get(int r, int c) const {
        return A_[static_cast<size_t>(r) * n_ + c];
    }
    const std::vector<double>& rhs() const { return b_; }

    int countNonZeros(double eps = 0.0) const;
    bool solve(std::vector<double>& x, LinearSolveInfo* info = nullptr) const;

private:
    int n_;
    std::vector<double> A_;
    std::vector<double> b_;
};

// Row-wise sparse linear system with Sparse Gaussian Elimination + Partial Pivoting
// Exploits circuit sparsity (O(N) to O(N^1.3) on ladders/meshes vs O(N^3) dense)
class SparseSystem {
public:
    explicit SparseSystem(int n = 0);
    void resize(int n);
    void clear();
    int size() const { return n_; }

    void add(int r, int c, double val);
    void addRhs(int r, double val);
    int countNonZeros() const;

    bool solve(std::vector<double>& x, LinearSolveInfo* info = nullptr) const;

private:
    int n_;
    // Row-major sparse entries (col, val), merged/sorted on solve
    std::vector<std::vector<std::pair<int, double>>> rows_;
    std::vector<double> b_;
};

// Unified real MNA assembler that dispatches to Dense (small N) or Sparse LU (large N)
class RealMnaSystem {
public:
    RealMnaSystem(int n, bool use_sparse);
    void clear();
    int size() const { return n_; }
    bool isSparse() const { return use_sparse_; }

    void add(int r, int c, double val);
    void addRhs(int r, double val);
    bool solve(std::vector<double>& x, LinearSolveInfo* info = nullptr) const;

private:
    int n_;
    bool use_sparse_;
    DenseSystem dense_;
    SparseSystem sparse_;
};

// Complex MNA system for AC Small-Signal Phasor Analysis (both Dense and Sparse)
class ComplexMnaSystem {
public:
    using cdouble = std::complex<double>;

    ComplexMnaSystem(int n, bool use_sparse);
    void clear();
    int size() const { return n_; }

    void add(int r, int c, cdouble val);
    void addRhs(int r, cdouble val);
    bool solve(std::vector<cdouble>& x, LinearSolveInfo* info = nullptr) const;

private:
    int n_;
    bool use_sparse_;
    std::vector<cdouble> A_dense_;
    std::vector<std::vector<std::pair<int, cdouble>>> rows_sparse_;
    std::vector<cdouble> b_;

    bool solveDense(std::vector<cdouble>& x, LinearSolveInfo* info) const;
    bool solveSparse(std::vector<cdouble>& x, LinearSolveInfo* info) const;
};

struct BenchmarkPoint {
    int nodes = 0;
    int mna_dim = 0;
    int nnz = 0;
    int sparse_factor_nnz = 0;
    double dense_ms = 0.0;
    double sparse_ms = 0.0;
    double speedup = 1.0;
    double max_diff = 0.0;
};

// Runs live Dense vs Sparse MNA benchmark on N-stage RC ladder networks
std::vector<BenchmarkPoint> runSparseVsDenseBenchmark(const std::vector<int>& node_counts);

} // namespace pulsespice
