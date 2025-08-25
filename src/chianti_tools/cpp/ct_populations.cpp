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
#include <limits>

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


static double ct_eval_density_ratio(
    int n,
    const double* radiative_rates,
    const double* collisional_rates_per_density,
    const double* numerator_coeff,
    const double* denominator_coeff,
    double density,
    int* status_out
) {
    std::vector<double> rates(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    std::vector<double> pop(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n * n; ++i) {
        rates[static_cast<std::size_t>(i)] = radiative_rates[static_cast<std::size_t>(i)]
                                      + density * collisional_rates_per_density[static_cast<std::size_t>(i)];
    }
    const int status = ct_solve_populations_from_rates(n, rates.data(), pop.data());
    if (status_out != nullptr) {
        *status_out = status;
    }
    if (status != 0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    double num = 0.0;
    double den = 0.0;
    for (int i = 0; i < n; ++i) {
        num += pop[static_cast<std::size_t>(i)] * numerator_coeff[static_cast<std::size_t>(i)];
        den += pop[static_cast<std::size_t>(i)] * denominator_coeff[static_cast<std::size_t>(i)];
    }
    if (!(den > 0.0) || !std::isfinite(num) || !std::isfinite(den)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return num / den;
}

// Fast density diagnostic solve for fixed temperature.
// radiative_rates[i,j] is the density-independent radiative transition rate.
// collisional_rates_per_density[i,j] is the collisional transition rate at ne=1.
// numerator_coeff/denominator_coeff are per-upper-level line-emissivity weights;
// the ratio is dot(pop, numerator_coeff) / dot(pop, denominator_coeff).
int ct_solve_density_equib(
    int nlevel,
    const double* radiative_rates,
    const double* collisional_rates_per_density,
    const double* numerator_coeff,
    const double* denominator_coeff,
    double target_ratio,
    double density_min,
    double density_max,
    double density_guess,
    int n_sample,
    int n_iter,
    double* out_density,
    double* out_ratio
) {
    if (nlevel <= 0 || radiative_rates == nullptr || collisional_rates_per_density == nullptr ||
        numerator_coeff == nullptr || denominator_coeff == nullptr || out_density == nullptr || out_ratio == nullptr ||
        !(density_min > 0.0) || !(density_max > density_min) || !(target_ratio > 0.0)) {
        return 1;
    }
    const int n = nlevel;
    const int ns = std::max(3, n_sample);
    const int nit = std::max(1, n_iter);

    struct Interval { double a; double b; };
    std::vector<Interval> intervals;
    intervals.push_back({density_min, density_max});
    std::vector<double> roots;
    double best_x = std::numeric_limits<double>::quiet_NaN();
    double best_abs = std::numeric_limits<double>::infinity();

    for (int it = 0; it < nit; ++it) {
        std::vector<Interval> new_intervals;
        for (const auto& interval : intervals) {
            std::vector<double> xs(static_cast<std::size_t>(ns));
            std::vector<double> ys(static_cast<std::size_t>(ns));
            const double loga = std::log10(interval.a);
            const double logb = std::log10(interval.b);
            for (int k = 0; k < ns; ++k) {
                const double frac = (ns == 1) ? 0.0 : static_cast<double>(k) / static_cast<double>(ns - 1);
                xs[static_cast<std::size_t>(k)] = std::pow(10.0, loga + frac * (logb - loga));
                int status = 0;
                const double ratio = ct_eval_density_ratio(n, radiative_rates, collisional_rates_per_density,
                                                           numerator_coeff, denominator_coeff, xs[static_cast<std::size_t>(k)], &status);
                const double y = ratio - target_ratio;
                ys[static_cast<std::size_t>(k)] = y;
                if (status == 0 && std::isfinite(y)) {
                    const double ay = std::fabs(y);
                    if (ay < best_abs) {
                        best_abs = ay;
                        best_x = xs[static_cast<std::size_t>(k)];
                    }
                }
            }
            for (int k = 0; k < ns - 1; ++k) {
                const double y0 = ys[static_cast<std::size_t>(k)];
                const double y1 = ys[static_cast<std::size_t>(k + 1)];
                if (!(std::isfinite(y0) && std::isfinite(y1))) {
                    continue;
                }
                if (y0 == 0.0) {
                    roots.push_back(xs[static_cast<std::size_t>(k)]);
                } else if (y0 * y1 <= 0.0) {
                    new_intervals.push_back({xs[static_cast<std::size_t>(k)], xs[static_cast<std::size_t>(k + 1)]});
                }
            }
        }
        if (new_intervals.empty()) {
            break;
        }
        intervals.swap(new_intervals);
    }

    for (const auto& interval : intervals) {
        roots.push_back(std::sqrt(interval.a * interval.b));
    }

    double chosen = std::numeric_limits<double>::quiet_NaN();
    if (!roots.empty()) {
        if (density_guess > 0.0 && std::isfinite(density_guess)) {
            const double lg = std::log10(density_guess);
            double best_dist = std::numeric_limits<double>::infinity();
            for (double r : roots) {
                if (!(r > 0.0) || !std::isfinite(r)) continue;
                const double dist = std::fabs(std::log10(r) - lg);
                if (dist < best_dist) {
                    best_dist = dist;
                    chosen = r;
                }
            }
        }
        if (!(chosen > 0.0) || !std::isfinite(chosen)) {
            chosen = roots.front();
        }
    } else {
        chosen = best_x;
    }
    if (!(chosen > 0.0) || !std::isfinite(chosen)) {
        return 2;
    }
    int status = 0;
    const double final_ratio = ct_eval_density_ratio(n, radiative_rates, collisional_rates_per_density,
                                                     numerator_coeff, denominator_coeff, chosen, &status);
    if (status != 0 || !std::isfinite(final_ratio)) {
        return 3;
    }
    *out_density = chosen;
    *out_ratio = final_ratio;
    return 0;
}

} // extern "C"
