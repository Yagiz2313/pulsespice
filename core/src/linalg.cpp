#include "pulsespice/linalg.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>

namespace pulsespice {

namespace {

inline double absVal(double v) { return std::fabs(v); }
inline double absVal(const std::complex<double>& v) { return std::abs(v); }

// Compact and sort a sparse row in-place by column index
template <typename T>
void compressRow(std::vector<std::pair<int, T>>& row, double drop_tol = 0.0) {
    if (row.empty()) return;
    std::sort(row.begin(), row.end(),
              [](const std::pair<int, T>& a, const std::pair<int, T>& b) {
                  return a.first < b.first;
              });
    size_t write = 0;
    for (size_t read = 0; read < row.size(); ++read) {
        if (write > 0 && row[write - 1].first == row[read].first) {
            row[write - 1].second += row[read].second;
        } else {
            row[write++] = row[read];
        }
    }
    row.resize(write);
    if (drop_tol >= 0.0) {
        size_t keep = 0;
        for (size_t i = 0; i < row.size(); ++i) {
            if (absVal(row[i].second) > drop_tol) {
                row[keep++] = row[i];
            }
        }
        row.resize(keep);
    }
}

// Generic sparse LU with partial pivoting (row-oriented sparse Gaussian elimination)
// Uses dense scatter workspace per active row for O(nnz_row) updates without hash overhead.
template <typename T>
bool solveSparseGeneric(int n,
                        const std::vector<std::vector<std::pair<int, T>>>& input_rows,
                        const std::vector<T>& b_in,
                        std::vector<T>& x_out,
                        LinearSolveInfo* info) {
    if (n <= 0) {
        x_out.clear();
        if (info) {
            info->ok = true;
            info->used_sparse = true;
            info->dim = 0;
        }
        return true;
    }

    // Build compressed working rows and column-to-row adjacency for fast pivot lookup
    std::vector<std::vector<std::pair<int, T>>> rows = input_rows;
    std::vector<T> rhs = b_in;
    int input_nnz = 0;
    for (int i = 0; i < n; ++i) {
        compressRow(rows[i], 0.0);
        input_nnz += static_cast<int>(rows[i].size());
    }

    // Column index -> list of active rows >= k that have an entry in that column
    // Maintained dynamically during elimination.
    std::vector<std::vector<int>> col_rows(n);
    std::vector<int> col_row_mark(n, -1);
    for (int r = 0; r < n; ++r) {
        for (const auto& kv : rows[r]) {
            col_rows[kv.first].push_back(r);
        }
    }

    // Row permutation: order[k] is the physical row index used at step k
    std::vector<int> perm(n);
    std::iota(perm.begin(), perm.end(), 0);
    std::vector<int> inv_perm(n);
    std::iota(inv_perm.begin(), inv_perm.end(), 0);
    std::vector<char> eliminated(n, 0);

    // Dense scatter workspace reused across every row update
    std::vector<T> work(n, T(0));
    std::vector<int> work_mark(n, -1);
    std::vector<int> touched_cols;
    touched_cols.reserve(64);
    int stamp = 1;

    // Columns < k are dropped after elimination, so column k stays at the front of each row.
    auto getColK = [](const std::vector<std::pair<int, T>>& row, int k) -> T {
        if (!row.empty() && row[0].first == k) return row[0].second;
        for (const auto& kv : row) {
            if (kv.first == k) return kv.second;
            if (kv.first > k) break;
        }
        return T(0);
    };

    int factor_nnz = 0;
    const double pivot_eps = 1e-18;

    for (int k = 0; k < n; ++k) {
        // Find pivot among uneliminated rows containing column k
        int best_phys_row = -1;
        double best_abs = 0.0;
        size_t best_deg = std::numeric_limits<size_t>::max();

        // Deduplicate col_rows[k] on the fly
        std::vector<int> active_candidates;
        active_candidates.reserve(col_rows[k].size());
        ++stamp;
        for (int phys_r : col_rows[k]) {
            if (eliminated[phys_r]) continue;
            if (col_row_mark[phys_r] == stamp) continue;
            col_row_mark[phys_r] = stamp;
            T v = getColK(rows[phys_r], k);
            double av = absVal(v);
            if (av > 0.0) {
                active_candidates.push_back(phys_r);
                if (av > best_abs) {
                    best_abs = av;
                    best_phys_row = phys_r;
                }
            }
        }

        if (best_phys_row < 0 || best_abs < pivot_eps) {
            if (info) {
                info->ok = false;
                info->used_sparse = true;
                info->dim = n;
                info->input_nnz = input_nnz;
            }
            return false;
        }

        // Threshold Markowitz tie-breaking: among candidates within 0.1 * max_pivot,
        // pick the sparsest row to minimize fill-in.
        double thresh = 0.1 * best_abs;
        for (int phys_r : active_candidates) {
            T v = getColK(rows[phys_r], k);
            if (absVal(v) >= thresh) {
                size_t deg = rows[phys_r].size();
                if (deg < best_deg) {
                    best_deg = deg;
                    best_phys_row = phys_r;
                }
            }
        }

        // Swap best_phys_row into position k in perm
        int pos = inv_perm[best_phys_row];
        if (pos != k) {
            int other_phys = perm[k];
            std::swap(perm[k], perm[pos]);
            inv_perm[best_phys_row] = k;
            inv_perm[other_phys] = pos;
        }

        eliminated[best_phys_row] = 1;
        const auto& piv_row = rows[best_phys_row];
        T piv_val = getColK(piv_row, k);
        factor_nnz += static_cast<int>(piv_row.size());

        // Eliminate column k from all remaining candidate rows
        for (int phys_r : active_candidates) {
            if (phys_r == best_phys_row) continue;
            T a_rk = getColK(rows[phys_r], k);
            if (absVal(a_rk) == 0.0) continue;

            T mult = a_rk / piv_val;
            ++factor_nnz; // L entry

            // Scatter rows[phys_r] into work[]
            ++stamp;
            touched_cols.clear();
            for (const auto& kv : rows[phys_r]) {
                if (kv.first <= k) continue; // drop eliminated column k and left
                work[kv.first] = kv.second;
                work_mark[kv.first] = stamp;
                touched_cols.push_back(kv.first);
            }

            // Subtract mult * piv_row[j] for j > k
            for (const auto& kv : piv_row) {
                if (kv.first <= k) continue;
                int c = kv.first;
                if (work_mark[c] != stamp) {
                    work_mark[c] = stamp;
                    work[c] = -mult * kv.second;
                    touched_cols.push_back(c);
                    col_rows[c].push_back(phys_r); // register fill-in
                } else {
                    work[c] -= mult * kv.second;
                }
            }

            // Update RHS
            rhs[phys_r] -= mult * rhs[best_phys_row];

            // Gather back into sorted sparse row
            std::sort(touched_cols.begin(), touched_cols.end());
            auto& dst = rows[phys_r];
            dst.clear();
            dst.reserve(touched_cols.size());
            for (int c : touched_cols) {
                if (absVal(work[c]) > 1e-30) {
                    dst.push_back(std::make_pair(c, work[c]));
                }
            }
        }
    }

    // Back substitution on upper triangular rows[perm[k]]
    x_out.assign(n, T(0));
    for (int k = n - 1; k >= 0; --k) {
        int phys_r = perm[k];
        T sum = rhs[phys_r];
        T diag = T(0);
        for (const auto& kv : rows[phys_r]) {
            if (kv.first == k) {
                diag = kv.second;
            } else if (kv.first > k) {
                sum -= kv.second * x_out[kv.first];
            }
        }
        if (absVal(diag) < pivot_eps) {
            if (info) {
                info->ok = false;
                info->used_sparse = true;
                info->dim = n;
            }
            return false;
        }
        x_out[k] = sum / diag;
    }

    // Compute infinity-norm residual ||Ax - b||_inf
    double max_res = 0.0;
    for (int r = 0; r < n; ++r) {
        T ax = T(0);
        for (const auto& kv : input_rows[r]) {
            ax += kv.second * x_out[kv.first];
        }
        double err = absVal(ax - b_in[r]);
        if (err > max_res) max_res = err;
    }

    if (info) {
        info->ok = true;
        info->used_sparse = true;
        info->dim = n;
        info->input_nnz = input_nnz;
        info->factor_nnz = factor_nnz;
        info->residual_inf = max_res;
    }
    return true;
}

} // namespace

// ---------------- DenseSystem ----------------

DenseSystem::DenseSystem(int n) : n_(n), A_(static_cast<size_t>(n) * n, 0.0), b_(n, 0.0) {}

void DenseSystem::resize(int n) {
    n_ = n;
    A_.assign(static_cast<size_t>(n) * n, 0.0);
    b_.assign(n, 0.0);
}

void DenseSystem::clear() {
    std::fill(A_.begin(), A_.end(), 0.0);
    std::fill(b_.begin(), b_.end(), 0.0);
}

int DenseSystem::countNonZeros(double eps) const {
    int cnt = 0;
    for (double v : A_) {
        if (std::fabs(v) > eps) ++cnt;
    }
    return cnt;
}

bool DenseSystem::solve(std::vector<double>& x, LinearSolveInfo* info) const {
    if (n_ <= 0) {
        x.clear();
        if (info) {
            info->ok = true;
            info->used_sparse = false;
            info->dim = 0;
        }
        return true;
    }

    std::vector<double> LU = A_;
    std::vector<int> piv(n_);
    std::iota(piv.begin(), piv.end(), 0);

    const double eps = 1e-18;

    // LU factorization with partial pivoting
    for (int k = 0; k < n_; ++k) {
        int best = k;
        double best_abs = std::fabs(LU[static_cast<size_t>(k) * n_ + k]);
        for (int i = k + 1; i < n_; ++i) {
            double v = std::fabs(LU[static_cast<size_t>(i) * n_ + k]);
            if (v > best_abs) {
                best_abs = v;
                best = i;
            }
        }
        if (best_abs < eps) {
            if (info) {
                info->ok = false;
                info->used_sparse = false;
                info->dim = n_;
            }
            return false;
        }
        if (best != k) {
            std::swap(piv[k], piv[best]);
            for (int j = 0; j < n_; ++j) {
                std::swap(LU[static_cast<size_t>(k) * n_ + j],
                          LU[static_cast<size_t>(best) * n_ + j]);
            }
        }

        double inv_diag = 1.0 / LU[static_cast<size_t>(k) * n_ + k];
        for (int i = k + 1; i < n_; ++i) {
            double mult = LU[static_cast<size_t>(i) * n_ + k] * inv_diag;
            LU[static_cast<size_t>(i) * n_ + k] = mult;
            if (mult != 0.0) {
                double* row_i = &LU[static_cast<size_t>(i) * n_];
                const double* row_k = &LU[static_cast<size_t>(k) * n_];
                for (int j = k + 1; j < n_; ++j) {
                    row_i[j] -= mult * row_k[j];
                }
            }
        }
    }

    auto solveWithLU = [&](const std::vector<double>& rhs, std::vector<double>& sol) {
        sol.resize(n_);
        for (int i = 0; i < n_; ++i) {
            double s = rhs[piv[i]];
            const double* row_i = &LU[static_cast<size_t>(i) * n_];
            for (int j = 0; j < i; ++j) s -= row_i[j] * sol[j];
            sol[i] = s;
        }
        for (int i = n_ - 1; i >= 0; --i) {
            double s = sol[i];
            const double* row_i = &LU[static_cast<size_t>(i) * n_];
            for (int j = i + 1; j < n_; ++j) s -= row_i[j] * sol[j];
            sol[i] = s / row_i[i];
        }
    };

    solveWithLU(b_, x);

    // One step of iterative refinement for machine-precision accuracy
    std::vector<double> r(n_, 0.0);
    double max_res = 0.0;
    for (int i = 0; i < n_; ++i) {
        long double ax = 0.0;
        const double* row_i = &A_[static_cast<size_t>(i) * n_];
        for (int j = 0; j < n_; ++j) ax += static_cast<long double>(row_i[j]) * x[j];
        r[i] = static_cast<double>(static_cast<long double>(b_[i]) - ax);
        max_res = std::max(max_res, std::fabs(r[i]));
    }
    if (max_res > 1e-14) {
        std::vector<double> dx;
        solveWithLU(r, dx);
        for (int i = 0; i < n_; ++i) x[i] += dx[i];
        max_res = 0.0;
        for (int i = 0; i < n_; ++i) {
            double ax = 0.0;
            const double* row_i = &A_[static_cast<size_t>(i) * n_];
            for (int j = 0; j < n_; ++j) ax += row_i[j] * x[j];
            max_res = std::max(max_res, std::fabs(ax - b_[i]));
        }
    }

    if (info) {
        info->ok = true;
        info->used_sparse = false;
        info->dim = n_;
        info->input_nnz = countNonZeros(0.0);
        info->factor_nnz = n_ * n_;
        info->residual_inf = max_res;
    }
    return true;
}

// ---------------- SparseSystem ----------------

SparseSystem::SparseSystem(int n) : n_(n), rows_(n), b_(n, 0.0) {}

void SparseSystem::resize(int n) {
    n_ = n;
    rows_.assign(n, {});
    b_.assign(n, 0.0);
}

void SparseSystem::clear() {
    for (auto& r : rows_) r.clear();
    std::fill(b_.begin(), b_.end(), 0.0);
}

void SparseSystem::add(int r, int c, double val) {
    if (r >= 0 && c >= 0 && r < n_ && c < n_ && val != 0.0) {
        rows_[r].push_back(std::make_pair(c, val));
    }
}

void SparseSystem::addRhs(int r, double val) {
    if (r >= 0 && r < n_) b_[r] += val;
}

int SparseSystem::countNonZeros() const {
    int nnz = 0;
    for (const auto& r : rows_) nnz += static_cast<int>(r.size());
    return nnz;
}

bool SparseSystem::solve(std::vector<double>& x, LinearSolveInfo* info) const {
    return solveSparseGeneric<double>(n_, rows_, b_, x, info);
}

// ---------------- RealMnaSystem ----------------

RealMnaSystem::RealMnaSystem(int n, bool use_sparse)
    : n_(n), use_sparse_(use_sparse), dense_(use_sparse ? 0 : n), sparse_(use_sparse ? n : 0) {}

void RealMnaSystem::clear() {
    if (use_sparse_) sparse_.clear();
    else dense_.clear();
}

void RealMnaSystem::add(int r, int c, double val) {
    if (use_sparse_) sparse_.add(r, c, val);
    else dense_.add(r, c, val);
}

void RealMnaSystem::addRhs(int r, double val) {
    if (use_sparse_) sparse_.addRhs(r, val);
    else dense_.addRhs(r, val);
}

bool RealMnaSystem::solve(std::vector<double>& x, LinearSolveInfo* info) const {
    if (use_sparse_) return sparse_.solve(x, info);
    return dense_.solve(x, info);
}

// ---------------- ComplexMnaSystem ----------------

ComplexMnaSystem::ComplexMnaSystem(int n, bool use_sparse)
    : n_(n),
      use_sparse_(use_sparse),
      A_dense_(use_sparse ? 0 : static_cast<size_t>(n) * n, cdouble(0.0, 0.0)),
      rows_sparse_(use_sparse ? n : 0),
      b_(n, cdouble(0.0, 0.0)) {}

void ComplexMnaSystem::clear() {
    if (use_sparse_) {
        for (auto& r : rows_sparse_) r.clear();
    } else {
        std::fill(A_dense_.begin(), A_dense_.end(), cdouble(0.0, 0.0));
    }
    std::fill(b_.begin(), b_.end(), cdouble(0.0, 0.0));
}

void ComplexMnaSystem::add(int r, int c, cdouble val) {
    if (r < 0 || c < 0 || r >= n_ || c >= n_) return;
    if (use_sparse_) {
        if (std::abs(val) > 0.0) rows_sparse_[r].push_back(std::make_pair(c, val));
    } else {
        A_dense_[static_cast<size_t>(r) * n_ + c] += val;
    }
}

void ComplexMnaSystem::addRhs(int r, cdouble val) {
    if (r >= 0 && r < n_) b_[r] += val;
}

bool ComplexMnaSystem::solve(std::vector<cdouble>& x, LinearSolveInfo* info) const {
    if (use_sparse_) return solveSparse(x, info);
    return solveDense(x, info);
}

bool ComplexMnaSystem::solveDense(std::vector<cdouble>& x, LinearSolveInfo* info) const {
    if (n_ <= 0) {
        x.clear();
        return true;
    }
    std::vector<cdouble> A = A_dense_;
    std::vector<cdouble> rhs = b_;
    const double eps = 1e-18;

    for (int k = 0; k < n_; ++k) {
        int best = k;
        double best_abs = std::abs(A[static_cast<size_t>(k) * n_ + k]);
        for (int i = k + 1; i < n_; ++i) {
            double v = std::abs(A[static_cast<size_t>(i) * n_ + k]);
            if (v > best_abs) {
                best_abs = v;
                best = i;
            }
        }
        if (best_abs < eps) {
            if (info) info->ok = false;
            return false;
        }
        if (best != k) {
            for (int j = k; j < n_; ++j) {
                std::swap(A[static_cast<size_t>(k) * n_ + j],
                          A[static_cast<size_t>(best) * n_ + j]);
            }
            std::swap(rhs[k], rhs[best]);
        }

        cdouble piv = A[static_cast<size_t>(k) * n_ + k];
        for (int i = k + 1; i < n_; ++i) {
            cdouble mult = A[static_cast<size_t>(i) * n_ + k] / piv;
            if (std::abs(mult) == 0.0) continue;
            cdouble* row_i = &A[static_cast<size_t>(i) * n_];
            const cdouble* row_k = &A[static_cast<size_t>(k) * n_];
            for (int j = k + 1; j < n_; ++j) {
                row_i[j] -= mult * row_k[j];
            }
            rhs[i] -= mult * rhs[k];
        }
    }

    x.assign(n_, cdouble(0.0, 0.0));
    for (int i = n_ - 1; i >= 0; --i) {
        cdouble s = rhs[i];
        const cdouble* row_i = &A[static_cast<size_t>(i) * n_];
        for (int j = i + 1; j < n_; ++j) s -= row_i[j] * x[j];
        x[i] = s / row_i[i];
    }

    if (info) {
        info->ok = true;
        info->used_sparse = false;
        info->dim = n_;
    }
    return true;
}

bool ComplexMnaSystem::solveSparse(std::vector<cdouble>& x, LinearSolveInfo* info) const {
    return solveSparseGeneric<cdouble>(n_, rows_sparse_, b_, x, info);
}

// ---------------- Sparse vs Dense Scaling Benchmark ----------------

std::vector<BenchmarkPoint> runSparseVsDenseBenchmark(const std::vector<int>& node_counts) {
    std::vector<BenchmarkPoint> out;
    for (int N : node_counts) {
        if (N < 4) continue;
        // Build an N-node 2D resistive-capacitive interconnect mesh + voltage source (MNA dim = N + 1)
        int dim = N + 1;
        DenseSystem dense(dim);
        SparseSystem sparse(dim);

        const double g_series = 1.0 / 100.0;
        const double g_shunt = 1.0 / 10000.0;
        int stride = static_cast<int>(std::sqrt(static_cast<double>(N)));
        if (stride < 2) stride = 2;

        auto stampBoth = [&](int r, int c, double v) {
            dense.add(r, c, v);
            sparse.add(r, c, v);
        };
        auto stampRes = [&](int a, int b, double g) {
            if (a >= 0) stampBoth(a, a, g);
            if (b >= 0) stampBoth(b, b, g);
            if (a >= 0 && b >= 0) {
                stampBoth(a, b, -g);
                stampBoth(b, a, -g);
            }
        };

        for (int i = 0; i < N; ++i) {
            // Shunt to ground
            stampRes(i, -1, g_shunt);
            // Series to next node
            if (i + 1 < N) stampRes(i, i + 1, g_series);
            // Cross-mesh coupling for realistic 2D fill-in
            if (i + stride < N && (i % 3 == 0)) stampRes(i, i + stride, g_series * 0.25);
        }
        // Voltage source at node 0: V(0) = 5.0 V (branch row N)
        stampBoth(0, N, 1.0);
        stampBoth(N, 0, 1.0);
        dense.addRhs(N, 5.0);
        sparse.addRhs(N, 5.0);

        // Adaptive repetition count so even tiny circuits measure with microsecond precision
        std::vector<double> xd, xs;
        LinearSolveInfo id, is;

        auto measureMs = [](auto fn) -> double {
            int reps = 1;
            double total_ms = 0.0;
            while (true) {
                auto t0 = std::chrono::steady_clock::now();
                for (int r = 0; r < reps; ++r) fn();
                auto t1 = std::chrono::steady_clock::now();
                total_ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
                if (total_ms >= 20.0 || reps >= 4096) break;
                reps *= 4;
            }
            return total_ms / static_cast<double>(reps);
        };

        double dense_ms = measureMs([&]() { dense.solve(xd, &id); });
        double sparse_ms = measureMs([&]() { sparse.solve(xs, &is); });

        double max_diff = 0.0;
        if (xd.size() == xs.size()) {
            for (size_t i = 0; i < xd.size(); ++i) {
                max_diff = std::max(max_diff, std::fabs(xd[i] - xs[i]));
            }
        }

        BenchmarkPoint bp;
        bp.nodes = N;
        bp.mna_dim = dim;
        bp.nnz = is.input_nnz;
        bp.sparse_factor_nnz = is.factor_nnz;
        bp.dense_ms = dense_ms;
        bp.sparse_ms = sparse_ms;
        bp.speedup = (sparse_ms > 0.0) ? (dense_ms / sparse_ms) : 1.0;
        bp.max_diff = max_diff;
        out.push_back(bp);
    }
    return out;
}

} // namespace pulsespice
