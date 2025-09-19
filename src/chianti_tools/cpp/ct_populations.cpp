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


static int ct_solve_populations_from_rates_work(
    int nlevel,
    const double* rates,
    double* populations,
    double* a,
    double* b,
    double* x
) {
    if (nlevel <= 0 || rates == nullptr || populations == nullptr || a == nullptr || b == nullptr || x == nullptr) {
        return 1;
    }
    const int n = nlevel;
    for (int i = 0; i < n * n; ++i) a[static_cast<std::size_t>(i)] = 0.0;
    for (int i = 0; i < n; ++i) {
        b[static_cast<std::size_t>(i)] = 0.0;
        x[static_cast<std::size_t>(i)] = 0.0;
    }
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
    for (int j = 0; j < n; ++j) a[static_cast<std::size_t>(n - 1) * n + j] = 1.0;
    b[static_cast<std::size_t>(n - 1)] = 1.0;

    for (int k = 0; k < n; ++k) {
        int pivot = k;
        double max_abs = std::fabs(a[static_cast<std::size_t>(k) * n + k]);
        for (int i = k + 1; i < n; ++i) {
            double val = std::fabs(a[static_cast<std::size_t>(i) * n + k]);
            if (val > max_abs) { max_abs = val; pivot = i; }
        }
        if (!std::isfinite(max_abs) || max_abs < 1.0e-300) return 2;
        if (pivot != k) {
            for (int j = k; j < n; ++j) {
                std::swap(a[static_cast<std::size_t>(k) * n + j], a[static_cast<std::size_t>(pivot) * n + j]);
            }
            std::swap(b[static_cast<std::size_t>(k)], b[static_cast<std::size_t>(pivot)]);
        }
        const double diag = a[static_cast<std::size_t>(k) * n + k];
        for (int i = k + 1; i < n; ++i) {
            const double factor = a[static_cast<std::size_t>(i) * n + k] / diag;
            if (factor == 0.0) continue;
            a[static_cast<std::size_t>(i) * n + k] = 0.0;
            for (int j = k + 1; j < n; ++j) {
                a[static_cast<std::size_t>(i) * n + j] -= factor * a[static_cast<std::size_t>(k) * n + j];
            }
            b[static_cast<std::size_t>(i)] -= factor * b[static_cast<std::size_t>(k)];
        }
    }
    for (int i = n - 1; i >= 0; --i) {
        double rhs = b[static_cast<std::size_t>(i)];
        for (int j = i + 1; j < n; ++j) rhs -= a[static_cast<std::size_t>(i) * n + j] * x[static_cast<std::size_t>(j)];
        const double diag = a[static_cast<std::size_t>(i) * n + i];
        if (!std::isfinite(diag) || std::fabs(diag) < 1.0e-300) return 2;
        x[static_cast<std::size_t>(i)] = rhs / diag;
    }
    double sum = 0.0;
    for (int i = 0; i < n; ++i) {
        double val = std::isfinite(x[static_cast<std::size_t>(i)]) ? x[static_cast<std::size_t>(i)] : 0.0;
        if (val < 0.0 && val > -1.0e-14) val = 0.0;
        if (val < 0.0) val = 0.0;
        populations[static_cast<std::size_t>(i)] = val;
        sum += val;
    }
    if (!(sum > 0.0) || !std::isfinite(sum)) return 3;
    for (int i = 0; i < n; ++i) populations[static_cast<std::size_t>(i)] /= sum;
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

extern "C" {

// ---- v0.1.97 full temperature-diagnostic loop ----------------------------

static double ct_interp_strength_logt(
    const double* temperatures,
    const double* strengths,
    int n_temp,
    int transition_index,
    double temperature
) {
    if (temperatures == nullptr || strengths == nullptr || n_temp <= 0 || !(temperature > 0.0)) {
        return 0.0;
    }
    const double logT = std::log10(std::max(temperature, 1.0e-300));
    // Find valid finite grid points.  This mirrors numpy.interp over log10(T).
    int first = -1;
    int last = -1;
    for (int i = 0; i < n_temp; ++i) {
        const double t = temperatures[i];
        const double y = strengths[static_cast<std::size_t>(transition_index) * n_temp + i];
        if (t > 0.0 && std::isfinite(t) && std::isfinite(y)) {
            if (first < 0) first = i;
            last = i;
        }
    }
    if (first < 0) return 0.0;
    if (first == last) {
        return strengths[static_cast<std::size_t>(transition_index) * n_temp + first];
    }
    const double xfirst = std::log10(temperatures[first]);
    const double xlast = std::log10(temperatures[last]);
    if (logT <= xfirst) return strengths[static_cast<std::size_t>(transition_index) * n_temp + first];
    if (logT >= xlast) return strengths[static_cast<std::size_t>(transition_index) * n_temp + last];

    int prev = first;
    for (int i = first + 1; i <= last; ++i) {
        const double t = temperatures[i];
        const double y = strengths[static_cast<std::size_t>(transition_index) * n_temp + i];
        if (!(t > 0.0 && std::isfinite(t) && std::isfinite(y))) {
            continue;
        }
        const double x0 = std::log10(temperatures[prev]);
        const double x1 = std::log10(t);
        if (logT <= x1) {
            const double y0 = strengths[static_cast<std::size_t>(transition_index) * n_temp + prev];
            if (x1 == x0) return y0;
            const double frac = (logT - x0) / (x1 - x0);
            return y0 + frac * (y - y0);
        }
        prev = i;
    }
    return strengths[static_cast<std::size_t>(transition_index) * n_temp + last];
}

static double ct_eval_temperature_ratio(
    int n,
    int n_trans,
    int n_temp,
    const double* radiative_rates,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths,
    const double* numerator_coeff,
    const double* denominator_coeff,
    double temperature,
    double density,
    int* status_out
) {
    if (status_out != nullptr) *status_out = 0;
    if (!(temperature > 0.0) || !(density >= 0.0)) {
        if (status_out != nullptr) *status_out = 1;
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double COLL_COEFF_CPP = 8.629e-6;
    const double CM_TO_K_CPP = 1.438776877;
    std::vector<double> rates(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    std::vector<double> pop(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n * n; ++i) {
        rates[static_cast<std::size_t>(i)] = radiative_rates[static_cast<std::size_t>(i)];
    }
    const double sqrtT = std::sqrt(std::max(temperature, 1.0e-300));
    for (int tr = 0; tr < n_trans; ++tr) {
        int lower = level1[tr];
        int upper = level2[tr];
        if (lower == upper) continue;
        if (lower > upper) std::swap(lower, upper);
        if (lower < 1 || upper < 1 || lower > n || upper > n) continue;
        const double ups = ct_interp_strength_logt(temperatures, strengths, n_temp, tr, temperature);
        if (!(ups > 0.0) || !std::isfinite(ups)) continue;
        const int li = lower - 1;
        const int ui = upper - 1;
        const double gl = std::max(level_g[li], 1.0e-300);
        const double gu = std::max(level_g[ui], 1.0e-300);
        const double de_cm = std::max(level_energy_cm[ui] - level_energy_cm[li], 0.0);
        const double de_over_k = CM_TO_K_CPP * de_cm;
        const double boltz = (de_over_k > 0.0) ? std::exp(-de_over_k / temperature) : 1.0;
        const double q_lu = COLL_COEFF_CPP * ups / (gl * sqrtT) * boltz;
        const double q_ul = COLL_COEFF_CPP * ups / (gu * sqrtT);
        rates[static_cast<std::size_t>(li) * n + ui] += density * q_lu;
        rates[static_cast<std::size_t>(ui) * n + li] += density * q_ul;
    }
    const int status = ct_solve_populations_from_rates(n, rates.data(), pop.data());
    if (status_out != nullptr) *status_out = status;
    if (status != 0) return std::numeric_limits<double>::quiet_NaN();
    double num = 0.0;
    double den = 0.0;
    for (int i = 0; i < n; ++i) {
        num += pop[static_cast<std::size_t>(i)] * numerator_coeff[static_cast<std::size_t>(i)];
        den += pop[static_cast<std::size_t>(i)] * denominator_coeff[static_cast<std::size_t>(i)];
    }
    if (!(den > 0.0) || !std::isfinite(num) || !std::isfinite(den)) {
        if (status_out != nullptr) *status_out = 4;
        return std::numeric_limits<double>::quiet_NaN();
    }
    return num / den;
}




struct CtCollisionMeta {
    int tr;
    int li;
    int ui;
    int first;
    int last;
    double inv_gl;
    double inv_gu;
    double de_over_k;
};

struct CtLineCoeffMeta {
    int level;
    double coeff;
};

static std::vector<double> ct_precompute_log_temperatures(const double* temperatures, int n_temp) {
    std::vector<double> logt(static_cast<std::size_t>(std::max(0, n_temp)), std::numeric_limits<double>::quiet_NaN());
    for (int i = 0; i < n_temp; ++i) {
        const double t = temperatures[i];
        if (t > 0.0 && std::isfinite(t)) {
            logt[static_cast<std::size_t>(i)] = std::log10(t);
        }
    }
    return logt;
}

static std::vector<CtCollisionMeta> ct_precompute_collision_meta(
    int n,
    int n_trans,
    int n_temp,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths
) {
    const double CM_TO_K_CPP = 1.438776877;
    std::vector<CtCollisionMeta> meta;
    meta.reserve(static_cast<std::size_t>(std::max(0, n_trans)));
    for (int tr = 0; tr < n_trans; ++tr) {
        int lower = level1[tr];
        int upper = level2[tr];
        if (lower == upper) continue;
        if (lower > upper) std::swap(lower, upper);
        if (lower < 1 || upper < 1 || lower > n || upper > n) continue;
        int first = -1;
        int last = -1;
        for (int it = 0; it < n_temp; ++it) {
            const double t = temperatures[it];
            const double y = strengths[static_cast<std::size_t>(tr) * n_temp + it];
            if (t > 0.0 && std::isfinite(t) && std::isfinite(y)) {
                if (first < 0) first = it;
                last = it;
            }
        }
        if (first < 0) continue;
        const int li = lower - 1;
        const int ui = upper - 1;
        const double gl = std::max(level_g[li], 1.0e-300);
        const double gu = std::max(level_g[ui], 1.0e-300);
        const double de_cm = std::max(level_energy_cm[ui] - level_energy_cm[li], 0.0);
        meta.push_back({tr, li, ui, first, last, 1.0 / gl, 1.0 / gu, CM_TO_K_CPP * de_cm});
    }
    return meta;
}

static std::vector<CtLineCoeffMeta> ct_precompute_line_coeff_meta(int n, const double* line_coeff) {
    std::vector<CtLineCoeffMeta> meta;
    meta.reserve(static_cast<std::size_t>(std::max(0, n)));
    for (int i = 0; i < n; ++i) {
        const double c = line_coeff[i];
        if (c != 0.0 && std::isfinite(c)) {
            meta.push_back({i, c});
        }
    }
    return meta;
}

static double ct_interp_strength_logt_meta(
    const double* strengths,
    const double* log_temperatures,
    int n_temp,
    const CtCollisionMeta& m,
    double logT
) {
    if (strengths == nullptr || log_temperatures == nullptr || n_temp <= 0) return 0.0;
    const int tr = m.tr;
    const int first = m.first;
    const int last = m.last;
    if (first < 0 || last < first) return 0.0;
    if (first == last) return strengths[static_cast<std::size_t>(tr) * n_temp + first];
    const double xfirst = log_temperatures[first];
    const double xlast = log_temperatures[last];
    if (!std::isfinite(xfirst) || !std::isfinite(xlast)) return 0.0;
    if (logT <= xfirst) return strengths[static_cast<std::size_t>(tr) * n_temp + first];
    if (logT >= xlast) return strengths[static_cast<std::size_t>(tr) * n_temp + last];

    int prev = first;
    for (int i = first + 1; i <= last; ++i) {
        const double x1 = log_temperatures[i];
        const double y = strengths[static_cast<std::size_t>(tr) * n_temp + i];
        if (!(std::isfinite(x1) && std::isfinite(y))) continue;
        const double x0 = log_temperatures[prev];
        const double y0 = strengths[static_cast<std::size_t>(tr) * n_temp + prev];
        if (logT <= x1) {
            if (x1 == x0) return y0;
            const double frac = (logT - x0) / (x1 - x0);
            return y0 + frac * (y - y0);
        }
        prev = i;
    }
    return strengths[static_cast<std::size_t>(tr) * n_temp + last];
}

static double ct_eval_temperature_emissivity_work_meta(
    int n,
    int n_temp,
    const double* radiative_rates,
    const double* strengths,
    const std::vector<CtCollisionMeta>& collision_meta,
    const std::vector<CtLineCoeffMeta>& line_meta,
    const std::vector<double>& log_temperatures,
    double temperature,
    double density,
    double* rates,
    double* pop,
    double* ge_a,
    double* ge_b,
    double* ge_x,
    int* status_out
) {
    if (status_out != nullptr) *status_out = 0;
    if (!(temperature > 0.0) || !(density > 0.0)) {
        if (status_out != nullptr) *status_out = 1;
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double COLL_COEFF_CPP = 8.629e-6;
    const int nn = n * n;
    for (int i = 0; i < nn; ++i) rates[static_cast<std::size_t>(i)] = radiative_rates[static_cast<std::size_t>(i)];
    const double safeT = std::max(temperature, 1.0e-300);
    const double sqrtT = std::sqrt(safeT);
    const double inv_sqrtT = 1.0 / sqrtT;
    const double logT = std::log10(safeT);
    for (const auto& m : collision_meta) {
        const double ups = ct_interp_strength_logt_meta(strengths, log_temperatures.data(), n_temp, m, logT);
        if (!(ups > 0.0) || !std::isfinite(ups)) continue;
        const double boltz = (m.de_over_k > 0.0) ? std::exp(-m.de_over_k / temperature) : 1.0;
        const double common = density * COLL_COEFF_CPP * ups * inv_sqrtT;
        rates[static_cast<std::size_t>(m.li) * n + m.ui] += common * m.inv_gl * boltz;
        rates[static_cast<std::size_t>(m.ui) * n + m.li] += common * m.inv_gu;
    }
    const int status = ct_solve_populations_from_rates_work(n, rates, pop, ge_a, ge_b, ge_x);
    if (status_out != nullptr) *status_out = status;
    if (status != 0) return std::numeric_limits<double>::quiet_NaN();
    double line_power = 0.0;
    for (const auto& m : line_meta) line_power += pop[static_cast<std::size_t>(m.level)] * m.coeff;
    if (!(line_power > 0.0) || !std::isfinite(line_power)) {
        if (status_out != nullptr) *status_out = 4;
        return std::numeric_limits<double>::quiet_NaN();
    }
    return line_power / density;
}

static double ct_eval_temperature_emissivity(
    int n,
    int n_trans,
    int n_temp,
    const double* radiative_rates,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths,
    const double* line_coeff,
    double temperature,
    double density,
    int* status_out
) {
    if (status_out != nullptr) *status_out = 0;
    if (!(temperature > 0.0) || !(density > 0.0)) {
        if (status_out != nullptr) *status_out = 1;
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double COLL_COEFF_CPP = 8.629e-6;
    const double CM_TO_K_CPP = 1.438776877;
    std::vector<double> rates(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    std::vector<double> pop(static_cast<std::size_t>(n), 0.0);
    for (int i = 0; i < n * n; ++i) {
        rates[static_cast<std::size_t>(i)] = radiative_rates[static_cast<std::size_t>(i)];
    }
    const double sqrtT = std::sqrt(std::max(temperature, 1.0e-300));
    for (int tr = 0; tr < n_trans; ++tr) {
        int lower = level1[tr];
        int upper = level2[tr];
        if (lower == upper) continue;
        if (lower > upper) std::swap(lower, upper);
        if (lower < 1 || upper < 1 || lower > n || upper > n) continue;
        const double ups = ct_interp_strength_logt(temperatures, strengths, n_temp, tr, temperature);
        if (!(ups > 0.0) || !std::isfinite(ups)) continue;
        const int li = lower - 1;
        const int ui = upper - 1;
        const double gl = std::max(level_g[li], 1.0e-300);
        const double gu = std::max(level_g[ui], 1.0e-300);
        const double de_cm = std::max(level_energy_cm[ui] - level_energy_cm[li], 0.0);
        const double de_over_k = CM_TO_K_CPP * de_cm;
        const double boltz = (de_over_k > 0.0) ? std::exp(-de_over_k / temperature) : 1.0;
        const double q_lu = COLL_COEFF_CPP * ups / (gl * sqrtT) * boltz;
        const double q_ul = COLL_COEFF_CPP * ups / (gu * sqrtT);
        rates[static_cast<std::size_t>(li) * n + ui] += density * q_lu;
        rates[static_cast<std::size_t>(ui) * n + li] += density * q_ul;
    }
    const int status = ct_solve_populations_from_rates(n, rates.data(), pop.data());
    if (status_out != nullptr) *status_out = status;
    if (status != 0) return std::numeric_limits<double>::quiet_NaN();
    double line_power = 0.0;
    for (int i = 0; i < n; ++i) {
        line_power += pop[static_cast<std::size_t>(i)] * line_coeff[static_cast<std::size_t>(i)];
    }
    if (!(line_power > 0.0) || !std::isfinite(line_power)) {
        if (status_out != nullptr) *status_out = 4;
        return std::numeric_limits<double>::quiet_NaN();
    }
    return line_power / density;
}


static double ct_eval_temperature_emissivity_work(
    int n,
    int n_trans,
    int n_temp,
    const double* radiative_rates,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths,
    const double* line_coeff,
    double temperature,
    double density,
    double* rates,
    double* pop,
    double* ge_a,
    double* ge_b,
    double* ge_x,
    int* status_out
) {
    if (status_out != nullptr) *status_out = 0;
    if (!(temperature > 0.0) || !(density > 0.0)) {
        if (status_out != nullptr) *status_out = 1;
        return std::numeric_limits<double>::quiet_NaN();
    }
    const double COLL_COEFF_CPP = 8.629e-6;
    const double CM_TO_K_CPP = 1.438776877;
    const int nn = n * n;
    for (int i = 0; i < nn; ++i) rates[static_cast<std::size_t>(i)] = radiative_rates[static_cast<std::size_t>(i)];
    const double sqrtT = std::sqrt(std::max(temperature, 1.0e-300));
    for (int tr = 0; tr < n_trans; ++tr) {
        int lower = level1[tr];
        int upper = level2[tr];
        if (lower == upper) continue;
        if (lower > upper) std::swap(lower, upper);
        if (lower < 1 || upper < 1 || lower > n || upper > n) continue;
        const double ups = ct_interp_strength_logt(temperatures, strengths, n_temp, tr, temperature);
        if (!(ups > 0.0) || !std::isfinite(ups)) continue;
        const int li = lower - 1;
        const int ui = upper - 1;
        const double gl = std::max(level_g[li], 1.0e-300);
        const double gu = std::max(level_g[ui], 1.0e-300);
        const double de_cm = std::max(level_energy_cm[ui] - level_energy_cm[li], 0.0);
        const double de_over_k = CM_TO_K_CPP * de_cm;
        const double boltz = (de_over_k > 0.0) ? std::exp(-de_over_k / temperature) : 1.0;
        const double q_lu = COLL_COEFF_CPP * ups / (gl * sqrtT) * boltz;
        const double q_ul = COLL_COEFF_CPP * ups / (gu * sqrtT);
        rates[static_cast<std::size_t>(li) * n + ui] += density * q_lu;
        rates[static_cast<std::size_t>(ui) * n + li] += density * q_ul;
    }
    const int status = ct_solve_populations_from_rates_work(n, rates, pop, ge_a, ge_b, ge_x);
    if (status_out != nullptr) *status_out = status;
    if (status != 0) return std::numeric_limits<double>::quiet_NaN();
    double line_power = 0.0;
    for (int i = 0; i < n; ++i) line_power += pop[static_cast<std::size_t>(i)] * line_coeff[static_cast<std::size_t>(i)];
    if (!(line_power > 0.0) || !std::isfinite(line_power)) {
        if (status_out != nullptr) *status_out = 4;
        return std::numeric_limits<double>::quiet_NaN();
    }
    return line_power / density;
}

int ct_solve_abundance(
    int nlevel,
    int n_trans,
    int n_temp,
    const double* radiative_rates,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths,
    const double* line_coeff,
    double temperature,
    double density,
    double line_hbeta_ratio,
    double hbeta_emissivity,
    double* out_abundance,
    double* out_line_emissivity
) {
    if (nlevel <= 0 || n_trans < 0 || n_temp <= 0 || radiative_rates == nullptr ||
        level_g == nullptr || level_energy_cm == nullptr || level1 == nullptr || level2 == nullptr ||
        temperatures == nullptr || strengths == nullptr || line_coeff == nullptr ||
        out_abundance == nullptr || out_line_emissivity == nullptr ||
        !(temperature > 0.0) || !(density > 0.0) || !(hbeta_emissivity > 0.0) ||
        !std::isfinite(line_hbeta_ratio) || !std::isfinite(hbeta_emissivity)) {
        return 1;
    }
    int status = 0;
    const double j_line = ct_eval_temperature_emissivity(
        nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm,
        level1, level2, temperatures, strengths, line_coeff, temperature, density, &status
    );
    if (status != 0 || !(j_line > 0.0) || !std::isfinite(j_line)) {
        return 2;
    }
    *out_line_emissivity = j_line;
    *out_abundance = line_hbeta_ratio * hbeta_emissivity / j_line;
    if (!std::isfinite(*out_abundance)) {
        return 3;
    }
    return 0;
}



int ct_solve_abundance_mc(
    int nlevel,
    int n_trans,
    int n_temp,
    const double* radiative_rates,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths,
    const double* line_coeff,
    const double* temperature_samples,
    const double* density_samples,
    const double* line_flux_samples,
    const double* hbeta_flux_samples,
    const double* hbeta_emissivity_samples,
    int nsample,
    double* out_abundance_samples,
    double* out_line_emissivity_samples,
    int* out_failures
) {
    if (out_failures != nullptr) *out_failures = 0;
    if (nlevel <= 0 || n_trans < 0 || n_temp <= 0 || nsample < 0 ||
        radiative_rates == nullptr || level_g == nullptr || level_energy_cm == nullptr ||
        level1 == nullptr || level2 == nullptr || temperatures == nullptr || strengths == nullptr ||
        line_coeff == nullptr || temperature_samples == nullptr || density_samples == nullptr ||
        line_flux_samples == nullptr || hbeta_flux_samples == nullptr || hbeta_emissivity_samples == nullptr ||
        out_abundance_samples == nullptr || out_line_emissivity_samples == nullptr) {
        return 1;
    }
    int failures = 0;
    const int n = nlevel;
    std::vector<double> rates(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    std::vector<double> pop(static_cast<std::size_t>(n), 0.0);
    std::vector<double> ge_a(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    std::vector<double> ge_b(static_cast<std::size_t>(n), 0.0);
    std::vector<double> ge_x(static_cast<std::size_t>(n), 0.0);
    const std::vector<double> log_temperatures = ct_precompute_log_temperatures(temperatures, n_temp);
    const std::vector<CtCollisionMeta> collision_meta = ct_precompute_collision_meta(
        nlevel, n_trans, n_temp, level_g, level_energy_cm, level1, level2, temperatures, strengths);
    const std::vector<CtLineCoeffMeta> line_meta = ct_precompute_line_coeff_meta(nlevel, line_coeff);
    for (int i = 0; i < nsample; ++i) {
        const double t = temperature_samples[i];
        const double ne = density_samples[i];
        const double lf = line_flux_samples[i];
        const double hb = hbeta_flux_samples[i];
        const double jhb = hbeta_emissivity_samples[i];
        out_abundance_samples[i] = std::numeric_limits<double>::quiet_NaN();
        out_line_emissivity_samples[i] = std::numeric_limits<double>::quiet_NaN();
        if (!(t > 0.0) || !(ne > 0.0) || !(hb > 0.0) || !(jhb > 0.0) ||
            !std::isfinite(t) || !std::isfinite(ne) || !std::isfinite(lf) ||
            !std::isfinite(hb) || !std::isfinite(jhb)) {
            ++failures;
            continue;
        }
        int status = 0;
        const double j_line = ct_eval_temperature_emissivity_work_meta(
            nlevel, n_temp, radiative_rates, strengths, collision_meta, line_meta, log_temperatures,
            t, ne, rates.data(), pop.data(), ge_a.data(), ge_b.data(), ge_x.data(), &status
        );
        if (status != 0 || !(j_line > 0.0) || !std::isfinite(j_line)) {
            ++failures;
            continue;
        }
        const double abundance = (lf / hb) * jhb / j_line;
        if (!std::isfinite(abundance)) {
            ++failures;
            continue;
        }
        out_line_emissivity_samples[i] = j_line;
        out_abundance_samples[i] = abundance;
    }
    if (out_failures != nullptr) *out_failures = failures;
    return 0;
}


static double ct_percentile_sorted(const std::vector<double>& v, double pct) {
    if (v.empty()) return std::numeric_limits<double>::quiet_NaN();
    if (pct <= 0.0) return v.front();
    if (pct >= 100.0) return v.back();
    const double pos = (pct / 100.0) * static_cast<double>(v.size() - 1);
    const std::size_t lo = static_cast<std::size_t>(std::floor(pos));
    const std::size_t hi = static_cast<std::size_t>(std::ceil(pos));
    if (lo == hi) return v[lo];
    const double frac = pos - static_cast<double>(lo);
    return (1.0 - frac) * v[lo] + frac * v[hi];
}

int ct_solve_abundance_mc_summary(
    int nlevel,
    int n_trans,
    int n_temp,
    const double* radiative_rates,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths,
    const double* line_coeff,
    const double* temperature_samples,
    const double* density_samples,
    const double* line_flux_samples,
    const double* hbeta_flux_samples,
    const double* hbeta_emissivity_samples,
    int nsample,
    double p_lo,
    double p_mid,
    double p_hi,
    double* out_value,
    double* out_err_minus,
    double* out_err_plus,
    int* out_valid,
    int* out_failures
) {
    if (out_failures != nullptr) *out_failures = 0;
    if (out_valid != nullptr) *out_valid = 0;
    if (nlevel <= 0 || n_trans < 0 || n_temp <= 0 || nsample < 0 ||
        radiative_rates == nullptr || level_g == nullptr || level_energy_cm == nullptr ||
        level1 == nullptr || level2 == nullptr || temperatures == nullptr || strengths == nullptr ||
        line_coeff == nullptr || temperature_samples == nullptr || density_samples == nullptr ||
        line_flux_samples == nullptr || hbeta_flux_samples == nullptr || hbeta_emissivity_samples == nullptr ||
        out_value == nullptr || out_err_minus == nullptr || out_err_plus == nullptr) {
        return 1;
    }
    const int n = nlevel;
    std::vector<double> rates(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    std::vector<double> pop(static_cast<std::size_t>(n), 0.0);
    std::vector<double> ge_a(static_cast<std::size_t>(n) * static_cast<std::size_t>(n), 0.0);
    std::vector<double> ge_b(static_cast<std::size_t>(n), 0.0);
    std::vector<double> ge_x(static_cast<std::size_t>(n), 0.0);
    const std::vector<double> log_temperatures = ct_precompute_log_temperatures(temperatures, n_temp);
    const std::vector<CtCollisionMeta> collision_meta = ct_precompute_collision_meta(
        nlevel, n_trans, n_temp, level_g, level_energy_cm, level1, level2, temperatures, strengths);
    const std::vector<CtLineCoeffMeta> line_meta = ct_precompute_line_coeff_meta(nlevel, line_coeff);
    std::vector<double> values;
    values.reserve(static_cast<std::size_t>(nsample));
    int failures = 0;
    for (int i = 0; i < nsample; ++i) {
        const double t = temperature_samples[i];
        const double ne = density_samples[i];
        const double lf = line_flux_samples[i];
        const double hb = hbeta_flux_samples[i];
        const double jhb = hbeta_emissivity_samples[i];
        if (!(t > 0.0) || !(ne > 0.0) || !(hb > 0.0) || !(jhb > 0.0) ||
            !std::isfinite(t) || !std::isfinite(ne) || !std::isfinite(lf) ||
            !std::isfinite(hb) || !std::isfinite(jhb)) {
            ++failures;
            continue;
        }
        int status = 0;
        const double j_line = ct_eval_temperature_emissivity_work_meta(
            nlevel, n_temp, radiative_rates, strengths, collision_meta, line_meta, log_temperatures,
            t, ne, rates.data(), pop.data(), ge_a.data(), ge_b.data(), ge_x.data(), &status
        );
        if (status != 0 || !(j_line > 0.0) || !std::isfinite(j_line)) { ++failures; continue; }
        const double abundance = (lf / hb) * jhb / j_line;
        if (!std::isfinite(abundance)) { ++failures; continue; }
        values.push_back(abundance);
    }
    if (out_failures != nullptr) *out_failures = failures;
    if (out_valid != nullptr) *out_valid = static_cast<int>(values.size());
    if (values.empty()) {
        *out_value = std::numeric_limits<double>::quiet_NaN();
        *out_err_minus = std::numeric_limits<double>::quiet_NaN();
        *out_err_plus = std::numeric_limits<double>::quiet_NaN();
        return 0;
    }
    std::sort(values.begin(), values.end());
    const double vlo = ct_percentile_sorted(values, p_lo);
    const double vmid = ct_percentile_sorted(values, p_mid);
    const double vhi = ct_percentile_sorted(values, p_hi);
    *out_value = vmid;
    *out_err_minus = vmid - vlo;
    *out_err_plus = vhi - vmid;
    return 0;
}

int ct_solve_temperature_equib(
    int nlevel,
    int n_trans,
    int n_temp,
    const double* radiative_rates,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths,
    const double* numerator_coeff,
    const double* denominator_coeff,
    double target_ratio,
    double density,
    double temp_min,
    double temp_max,
    double temp_guess,
    int n_sample,
    int n_iter,
    double* out_temperature,
    double* out_ratio
) {
    if (nlevel <= 0 || n_trans < 0 || n_temp <= 0 || radiative_rates == nullptr ||
        level_g == nullptr || level_energy_cm == nullptr || level1 == nullptr || level2 == nullptr ||
        temperatures == nullptr || strengths == nullptr || numerator_coeff == nullptr || denominator_coeff == nullptr ||
        out_temperature == nullptr || out_ratio == nullptr || !(target_ratio > 0.0) || !(density >= 0.0) ||
        !(temp_min > 0.0) || !(temp_max > temp_min)) {
        return 1;
    }
    const int n = nlevel;
    const int ns = std::max(3, n_sample);
    const int nit = std::max(1, n_iter);
    struct Interval { double a; double b; };
    std::vector<Interval> intervals;
    intervals.push_back({temp_min, temp_max});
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
                const double frac = static_cast<double>(k) / static_cast<double>(ns - 1);
                xs[static_cast<std::size_t>(k)] = std::pow(10.0, loga + frac * (logb - loga));
                int status = 0;
                const double ratio = ct_eval_temperature_ratio(
                    n, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2,
                    temperatures, strengths, numerator_coeff, denominator_coeff, xs[static_cast<std::size_t>(k)], density, &status);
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
                if (!(std::isfinite(y0) && std::isfinite(y1))) continue;
                if (y0 == 0.0) {
                    roots.push_back(xs[static_cast<std::size_t>(k)]);
                } else if (y0 * y1 <= 0.0) {
                    new_intervals.push_back({xs[static_cast<std::size_t>(k)], xs[static_cast<std::size_t>(k + 1)]});
                }
            }
        }
        if (new_intervals.empty()) break;
        intervals = new_intervals;
    }

    for (const auto& interval : intervals) {
        roots.push_back(std::sqrt(interval.a * interval.b));
    }
    double result = best_x;
    if (!roots.empty()) {
        result = roots[0];
        if (temp_guess > 0.0 && std::isfinite(temp_guess)) {
            const double lg = std::log10(temp_guess);
            double bestdist = std::fabs(std::log10(result) - lg);
            for (double r : roots) {
                const double d = std::fabs(std::log10(r) - lg);
                if (d < bestdist) {
                    bestdist = d;
                    result = r;
                }
            }
        }
    }
    if (!(result > 0.0) || !std::isfinite(result)) return 5;
    int status = 0;
    const double ratio = ct_eval_temperature_ratio(
        n, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2,
        temperatures, strengths, numerator_coeff, denominator_coeff, result, density, &status);
    if (status != 0 || !std::isfinite(ratio)) return 6;
    *out_temperature = result;
    *out_ratio = ratio;
    return 0;
}

} // extern "C"


extern "C" {

// Monte Carlo/batch temperature diagnostic solve.  Each sample provides its
// own target ratio and density; all atomic data are shared.  Failures are
// recorded as NaN values in the output arrays so one bad sample does not abort
// the full Monte Carlo run.
int ct_solve_temperature_mc(
    int nlevel,
    int n_trans,
    int n_temp,
    const double* radiative_rates,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths,
    const double* numerator_coeff,
    const double* denominator_coeff,
    const double* target_ratios,
    const double* densities,
    int nsample,
    double temp_min,
    double temp_max,
    double temp_guess,
    int n_sample,
    int n_iter,
    double* out_temperatures,
    double* out_ratios
) {
    if (nlevel <= 0 || n_trans < 0 || n_temp <= 0 || nsample < 0 ||
        radiative_rates == nullptr || level_g == nullptr || level_energy_cm == nullptr ||
        level1 == nullptr || level2 == nullptr || temperatures == nullptr || strengths == nullptr ||
        numerator_coeff == nullptr || denominator_coeff == nullptr || target_ratios == nullptr ||
        densities == nullptr || out_temperatures == nullptr || out_ratios == nullptr ||
        !(temp_min > 0.0) || !(temp_max > temp_min)) {
        return 1;
    }
    const double nan = std::numeric_limits<double>::quiet_NaN();
    int failures = 0;
    for (int i = 0; i < nsample; ++i) {
        double t_out = nan;
        double r_out = nan;
        const double ratio = target_ratios[i];
        const double dens = densities[i];
        int status = 1;
        if (ratio > 0.0 && dens >= 0.0 && std::isfinite(ratio) && std::isfinite(dens)) {
            status = ct_solve_temperature_equib(
                nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm,
                level1, level2, temperatures, strengths, numerator_coeff, denominator_coeff,
                ratio, dens, temp_min, temp_max, temp_guess, n_sample, n_iter,
                &t_out, &r_out);
        }
        if (status != 0) {
            ++failures;
            t_out = nan;
            r_out = nan;
        }
        out_temperatures[i] = t_out;
        out_ratios[i] = r_out;
    }
    return failures;
}

static int ct_solve_density_equib_temperature_grid(
    int nlevel,
    int n_trans,
    int n_temp,
    const double* radiative_rates,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths,
    const double* numerator_coeff,
    const double* denominator_coeff,
    double target_ratio,
    double temperature,
    double density_min,
    double density_max,
    double density_guess,
    int n_sample,
    int n_iter,
    double* out_density,
    double* out_ratio
) {
    if (nlevel <= 0 || n_trans < 0 || n_temp <= 0 || radiative_rates == nullptr ||
        level_g == nullptr || level_energy_cm == nullptr || level1 == nullptr || level2 == nullptr ||
        temperatures == nullptr || strengths == nullptr || numerator_coeff == nullptr || denominator_coeff == nullptr ||
        out_density == nullptr || out_ratio == nullptr || !(target_ratio > 0.0) || !(temperature > 0.0) ||
        !(density_min > 0.0) || !(density_max > density_min)) {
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
                const double frac = static_cast<double>(k) / static_cast<double>(ns - 1);
                xs[static_cast<std::size_t>(k)] = std::pow(10.0, loga + frac * (logb - loga));
                int status = 0;
                const double ratio = ct_eval_temperature_ratio(
                    n, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2,
                    temperatures, strengths, numerator_coeff, denominator_coeff, temperature, xs[static_cast<std::size_t>(k)], &status);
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
                if (!(std::isfinite(y0) && std::isfinite(y1))) continue;
                if (y0 == 0.0) {
                    roots.push_back(xs[static_cast<std::size_t>(k)]);
                } else if (y0 * y1 <= 0.0) {
                    new_intervals.push_back({xs[static_cast<std::size_t>(k)], xs[static_cast<std::size_t>(k + 1)]});
                }
            }
        }
        if (new_intervals.empty()) break;
        intervals = new_intervals;
    }
    for (const auto& interval : intervals) roots.push_back(std::sqrt(interval.a * interval.b));
    double result = best_x;
    if (!roots.empty()) {
        result = roots[0];
        if (density_guess > 0.0 && std::isfinite(density_guess)) {
            const double lg = std::log10(density_guess);
            double bestdist = std::fabs(std::log10(result) - lg);
            for (double r : roots) {
                if (!(r > 0.0) || !std::isfinite(r)) continue;
                const double d = std::fabs(std::log10(r) - lg);
                if (d < bestdist) {
                    bestdist = d;
                    result = r;
                }
            }
        }
    }
    if (!(result > 0.0) || !std::isfinite(result)) return 5;
    int status = 0;
    const double ratio = ct_eval_temperature_ratio(
        n, n_trans, n_temp, radiative_rates, level_g, level_energy_cm, level1, level2,
        temperatures, strengths, numerator_coeff, denominator_coeff, temperature, result, &status);
    if (status != 0 || !std::isfinite(ratio)) return 6;
    *out_density = result;
    *out_ratio = ratio;
    return 0;
}

// Monte Carlo/batch density diagnostic solve.  Each sample provides its own
// target ratio and temperature; all atomic data are shared.
int ct_solve_density_mc(
    int nlevel,
    int n_trans,
    int n_temp,
    const double* radiative_rates,
    const double* level_g,
    const double* level_energy_cm,
    const int* level1,
    const int* level2,
    const double* temperatures,
    const double* strengths,
    const double* numerator_coeff,
    const double* denominator_coeff,
    const double* target_ratios,
    const double* sample_temperatures,
    int nsample,
    double density_min,
    double density_max,
    double density_guess,
    int n_sample,
    int n_iter,
    double* out_densities,
    double* out_ratios
) {
    if (nlevel <= 0 || n_trans < 0 || n_temp <= 0 || nsample < 0 ||
        radiative_rates == nullptr || level_g == nullptr || level_energy_cm == nullptr ||
        level1 == nullptr || level2 == nullptr || temperatures == nullptr || strengths == nullptr ||
        numerator_coeff == nullptr || denominator_coeff == nullptr || target_ratios == nullptr ||
        sample_temperatures == nullptr || out_densities == nullptr || out_ratios == nullptr ||
        !(density_min > 0.0) || !(density_max > density_min)) {
        return 1;
    }
    const double nan = std::numeric_limits<double>::quiet_NaN();
    int failures = 0;
    for (int i = 0; i < nsample; ++i) {
        double d_out = nan;
        double r_out = nan;
        const double ratio = target_ratios[i];
        const double temp = sample_temperatures[i];
        int status = 1;
        if (ratio > 0.0 && temp > 0.0 && std::isfinite(ratio) && std::isfinite(temp)) {
            status = ct_solve_density_equib_temperature_grid(
                nlevel, n_trans, n_temp, radiative_rates, level_g, level_energy_cm,
                level1, level2, temperatures, strengths, numerator_coeff, denominator_coeff,
                ratio, temp, density_min, density_max, density_guess, n_sample, n_iter,
                &d_out, &r_out);
        }
        if (status != 0) {
            ++failures;
            d_out = nan;
            r_out = nan;
        }
        out_densities[i] = d_out;
        out_ratios[i] = r_out;
    }
    return failures;
}


// Monte Carlo coupled cross temperature-density diagnostic solve.  Each sample
// provides a temperature-sensitive ratio and a density-sensitive ratio.  The
// coupled Te--ne iteration is performed entirely inside this C++ call.
int ct_solve_cross_temden_mc(
    int temp_nlevel,
    int temp_n_trans,
    int temp_n_temp,
    const double* temp_radiative_rates,
    const double* temp_level_g,
    const double* temp_level_energy_cm,
    const int* temp_level1,
    const int* temp_level2,
    const double* temp_temperatures,
    const double* temp_strengths,
    const double* temp_numerator_coeff,
    const double* temp_denominator_coeff,
    int dens_nlevel,
    int dens_n_trans,
    int dens_n_temp,
    const double* dens_radiative_rates,
    const double* dens_level_g,
    const double* dens_level_energy_cm,
    const int* dens_level1,
    const int* dens_level2,
    const double* dens_temperatures,
    const double* dens_strengths,
    const double* dens_numerator_coeff,
    const double* dens_denominator_coeff,
    const double* temp_target_ratios,
    const double* dens_target_ratios,
    int nsample,
    double temp_min,
    double temp_max,
    double temp_guess,
    double dens_min,
    double dens_max,
    double dens_guess,
    int max_cross_iter,
    double tol,
    int n_sample,
    int n_iter,
    double* out_temperatures,
    double* out_densities,
    double* out_temp_ratios,
    double* out_dens_ratios
) {
    if (temp_nlevel <= 0 || dens_nlevel <= 0 || temp_n_trans < 0 || dens_n_trans < 0 ||
        temp_n_temp <= 0 || dens_n_temp <= 0 || nsample < 0 ||
        temp_radiative_rates == nullptr || temp_level_g == nullptr || temp_level_energy_cm == nullptr ||
        temp_level1 == nullptr || temp_level2 == nullptr || temp_temperatures == nullptr || temp_strengths == nullptr ||
        temp_numerator_coeff == nullptr || temp_denominator_coeff == nullptr ||
        dens_radiative_rates == nullptr || dens_level_g == nullptr || dens_level_energy_cm == nullptr ||
        dens_level1 == nullptr || dens_level2 == nullptr || dens_temperatures == nullptr || dens_strengths == nullptr ||
        dens_numerator_coeff == nullptr || dens_denominator_coeff == nullptr ||
        temp_target_ratios == nullptr || dens_target_ratios == nullptr ||
        out_temperatures == nullptr || out_densities == nullptr || out_temp_ratios == nullptr || out_dens_ratios == nullptr ||
        !(temp_min > 0.0) || !(temp_max > temp_min) || !(dens_min > 0.0) || !(dens_max > dens_min)) {
        return -1;
    }
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const int maxit = std::max(1, max_cross_iter);
    const double reltol = (tol > 0.0 && std::isfinite(tol)) ? tol : 1.0e-3;
    int failures = 0;

    for (int i = 0; i < nsample; ++i) {
        const double tr = temp_target_ratios[i];
        const double dr = dens_target_ratios[i];
        double T = (temp_guess > 0.0 && std::isfinite(temp_guess)) ? temp_guess : 10000.0;
        double ne = (dens_guess > 0.0 && std::isfinite(dens_guess)) ? dens_guess : 1000.0;
        double solved_tr = nan;
        double solved_dr = nan;
        int status = 0;
        if (!(tr > 0.0) || !(dr > 0.0) || !std::isfinite(tr) || !std::isfinite(dr)) {
            status = 1;
        }
        for (int it = 0; status == 0 && it < maxit; ++it) {
            double new_T = nan;
            double new_ne = nan;
            double out_tr = nan;
            double out_dr = nan;
            status = ct_solve_temperature_equib(
                temp_nlevel, temp_n_trans, temp_n_temp, temp_radiative_rates, temp_level_g, temp_level_energy_cm,
                temp_level1, temp_level2, temp_temperatures, temp_strengths, temp_numerator_coeff, temp_denominator_coeff,
                tr, ne, temp_min, temp_max, T, n_sample, n_iter, &new_T, &out_tr);
            if (status != 0 || !(new_T > 0.0) || !std::isfinite(new_T)) break;
            status = ct_solve_density_equib_temperature_grid(
                dens_nlevel, dens_n_trans, dens_n_temp, dens_radiative_rates, dens_level_g, dens_level_energy_cm,
                dens_level1, dens_level2, dens_temperatures, dens_strengths, dens_numerator_coeff, dens_denominator_coeff,
                dr, new_T, dens_min, dens_max, ne, n_sample, n_iter, &new_ne, &out_dr);
            if (status != 0 || !(new_ne > 0.0) || !std::isfinite(new_ne)) break;
            const double dT = std::fabs(new_T - T) / std::max(std::fabs(T), 1.0);
            const double dne = std::fabs(new_ne - ne) / std::max(std::fabs(ne), 1.0);
            T = new_T;
            ne = new_ne;
            solved_tr = out_tr;
            solved_dr = out_dr;
            if (std::max(dT, dne) <= reltol) break;
        }
        if (status != 0 || !(T > 0.0) || !(ne > 0.0) || !std::isfinite(T) || !std::isfinite(ne)) {
            ++failures;
            T = nan;
            ne = nan;
            solved_tr = nan;
            solved_dr = nan;
        }
        out_temperatures[i] = T;
        out_densities[i] = ne;
        out_temp_ratios[i] = solved_tr;
        out_dens_ratios[i] = solved_dr;
    }
    return failures;
}

} // extern "C"
