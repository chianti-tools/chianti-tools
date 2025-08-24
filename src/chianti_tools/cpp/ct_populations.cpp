// Optional chianti-tools C++ population-solver backend.
//
// This library solves the statistical-equilibrium linear system from a
// zero-based rate matrix R where R[i,j] is the rate from level i to level j.
// The Python layer still reads CHIANTI files and constructs radiative and
// collisional rates; this backend accelerates the dense linear solve and
// population normalization step.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

extern "C" {

// Return codes:
//   0  success
//   1  invalid input
//   2  singular/ill-conditioned matrix
//   3  non-positive population sum
int ct_solve_populations_from_rates(int nlevel, const double* rates, double* populations) {
    if (nlevel <= 0 || rates == nullptr || populations == nullptr) {
        return 1;
    }
    const int n = nlevel;
    std::vector<double> a(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    std::vector<double> b(static_cast<std::size_t>(n), 0.0);

    // Build M p = b.  For levels i=0..n-2:
    //   -sum_j R[i,j] p_i + sum_{j != i} R[j,i] p_j = 0
    // Last row enforces sum_i p_i = 1.
    for (int i = 0; i < n; ++i) {
        double out_sum = 0.0;
        for (int j = 0; j < n; ++j) {
            out_sum += rates[static_cast<std::size_t>(i) * n + j];
        }
        a[static_cast<std::size_t>(i) * n + i] = -out_sum;
        for (int j = 0; j < n; ++j) {
            if (j != i) {
                a[static_cast<std::size_t>(i) * n + j] = rates[static_cast<std::size_t>(j) * n + i];
            }
        }
    }
    for (int j = 0; j < n; ++j) {
        a[static_cast<std::size_t>(n - 1) * n + j] = 1.0;
    }
    b[static_cast<std::size_t>(n - 1)] = 1.0;

    // Gaussian elimination with partial pivoting.
    for (int k = 0; k < n; ++k) {
        int pivot = k;
        double max_abs = std::fabs(a[static_cast<std::size_t>(k) * n + k]);
        for (int i = k + 1; i < n; ++i) {
            double val = std::fabs(a[static_cast<std::size_t>(i) * n + k]);
            if (val > max_abs) {
                max_abs = val;
                pivot = i;
            }
        }
        if (!std::isfinite(max_abs) || max_abs < 1.0e-300) {
            return 2;
        }
        if (pivot != k) {
            for (int j = k; j < n; ++j) {
                std::swap(a[static_cast<std::size_t>(k) * n + j], a[static_cast<std::size_t>(pivot) * n + j]);
            }
            std::swap(b[static_cast<std::size_t>(k)], b[static_cast<std::size_t>(pivot)]);
        }
        const double diag = a[static_cast<std::size_t>(k) * n + k];
        for (int i = k + 1; i < n; ++i) {
            const double factor = a[static_cast<std::size_t>(i) * n + k] / diag;
            if (factor == 0.0) {
                continue;
            }
            a[static_cast<std::size_t>(i) * n + k] = 0.0;
            for (int j = k + 1; j < n; ++j) {
                a[static_cast<std::size_t>(i) * n + j] -= factor * a[static_cast<std::size_t>(k) * n + j];
            }
            b[static_cast<std::size_t>(i)] -= factor * b[static_cast<std::size_t>(k)];
        }
    }

    // Back substitution.
    std::vector<double> x(static_cast<std::size_t>(n), 0.0);
    for (int i = n - 1; i >= 0; --i) {
        double rhs = b[static_cast<std::size_t>(i)];
        for (int j = i + 1; j < n; ++j) {
            rhs -= a[static_cast<std::size_t>(i) * n + j] * x[static_cast<std::size_t>(j)];
        }
        const double diag = a[static_cast<std::size_t>(i) * n + i];
        if (!std::isfinite(diag) || std::fabs(diag) < 1.0e-300) {
            return 2;
        }
        x[static_cast<std::size_t>(i)] = rhs / diag;
    }

    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        double val = std::isfinite(x[static_cast<std::size_t>(i)]) ? x[static_cast<std::size_t>(i)] : 0.0;
        if (val < 0.0 && val > -1.0e-14) {
            val = 0.0;
        }
        if (val < 0.0) {
            val = 0.0;
        }
        populations[static_cast<std::size_t>(i)] = val;
        sum += val;
    }
    if (!(sum > 0.0) || !std::isfinite(sum)) {
        return 3;
    }
    for (int i = 0; i < n; ++i) {
        populations[static_cast<std::size_t>(i)] /= sum;
    }
    return 0;
}

} // extern "C"
