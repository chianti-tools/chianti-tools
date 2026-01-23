//========================================================================================
// C++ backend for pie.py / pie_icf_from_oxygen CLI wrappers
//========================================================================================
//
// This shared library contains only the small, numerically stable kernels that
// are worth moving out of Python:
//
//   1. adjacent ion-chain normalization:
//        q_N = f(N-1)/f(N)  ->  normalized f(N)
//   2. batched adjacent-chain evaluation over many ionization parameters
//   3. O/He two-zone family scan over precomputed H/He/O fraction grids
//
// Python intentionally keeps ownership of atomic-data parsing, SED handling,
// heavy-element ICF selection, validity-domain fallbacks, Monte Carlo
// orchestration, CSV/JSON output, and package-facing public APIs.
//
// Atomic data used upstream by Python
// ----------------------------------
// The C++ routines below do not read atomic files directly.  The Python layer
// computes the adjacent-stage rate ratios from the atomic data and passes
// compact arrays to this library.  The rates are based on the same references
// documented in pie.py:
//
//   - Voronov (1997), ADNDT, 65, 1: electron-impact ionization.
//   - Badnell (2006), ApJS, 167, 334: radiative recombination.
//   - Aldrovandi & Pequignot (1973), Shull & van Steenberg (1982), and
//     Arnaud & Rothenflug (1985): high-temperature dielectronic recombination
//     compilations distributed through Verner atomic-data tables.
//   - Nussbaumer & Storey (1983, 1986, 1987): low-temperature dielectronic
//     recombination.
//   - Verner & Yakovlev (1995) and Verner et al. (1996): photoionization
//     cross-section fits.
//   - Optional MAPPINGS V / Kingdon & Ferland style charge-transfer rates,
//     included only when Python has added them to the passed rate arrays.
//
// Indexing convention
// -------------------
// Ion fractions are indexed by bound-electron number N=0..Z:
//   N=Z is neutral; N=Z-1 is singly ionized; N=0 is fully stripped.
// For helium, He++ is N=0 and He+ is N=1.  For oxygen, O++ is N=6 and
// O+ is N=7.
//========================================================================================

#include <cmath>
#include <algorithm>
#include <vector>
#include <limits>

// Normalize one adjacent ionization chain.
//
// Inputs are arrays indexed by bound-electron number N:
//   gamma_per_u[N] : photoionization rate coefficient per unit U for N -> N-1
//   ion_base[N]    : U-independent ionization loss rate for N -> N-1
//                    (collisional ionization plus optional charge exchange)
//   rec_total[N]   : total recombination gain into N from N-1
//
// For each adjacent pair, q_N = f(N-1)/f(N) is constructed as
//
//   q_N = (ion_base[N] + U * gamma_per_u[N]) / rec_total[N].
//
// The chain is accumulated in log space to avoid underflow/overflow, then
// normalized so sum_N f(N)=1.  The output array uses the same N=0..Z indexing.
extern "C" int pieicf_solve_adjacent_chain(
    int Z,
    double u_eff,
    const double* gamma_per_u,
    const double* ion_base,
    const double* rec_total,
    double* out_fractions
) {
    if (Z <= 0 || Z > 128 || !gamma_per_u || !ion_base || !rec_total || !out_fractions) return 1;
    if (!(u_eff >= 0.0) || !std::isfinite(u_eff)) return 2;
    std::vector<double> logf(Z + 1, -std::numeric_limits<double>::infinity());
    logf[Z] = 0.0;
    for (int N = Z; N >= 1; --N) {
        double denom = rec_total[N];
        double q = 0.0;
        if (denom > 0.0 && std::isfinite(denom)) {
            double numer = ion_base[N] + u_eff * gamma_per_u[N];
            if (numer > 0.0 && std::isfinite(numer)) q = numer / denom;
        }
        if (q > 0.0 && std::isfinite(q) && std::isfinite(logf[N])) logf[N - 1] = logf[N] + std::log(q);
    }
    double maxlog = -std::numeric_limits<double>::infinity();
    for (int i = 0; i <= Z; ++i) if (std::isfinite(logf[i]) && logf[i] > maxlog) maxlog = logf[i];
    if (!std::isfinite(maxlog)) return 3;
    double total = 0.0;
    for (int i = 0; i <= Z; ++i) {
        double val = 0.0;
        if (std::isfinite(logf[i])) val = std::exp(logf[i] - maxlog);
        out_fractions[i] = val;
        total += val;
    }
    if (!(total > 0.0) || !std::isfinite(total)) return 4;
    for (int i = 0; i <= Z; ++i) out_fractions[i] /= total;
    return 0;
}

// Batched version of pieicf_solve_adjacent_chain.
//
// The output is flattened as out_fractions_flat[j * (Z+1) + N], where j is the
// ionization-parameter index and N is the bound-electron index.
extern "C" int pieicf_solve_adjacent_chain_many(
    int Z,
    int n_u,
    const double* u_eff_array,
    const double* gamma_per_u,
    const double* ion_base,
    const double* rec_total,
    double* out_fractions_flat
) {
    if (Z <= 0 || Z > 128 || n_u <= 0 || !u_eff_array || !gamma_per_u || !ion_base || !rec_total || !out_fractions_flat) return 1;
    std::vector<double> tmp(Z + 1, 0.0);
    for (int j = 0; j < n_u; ++j) {
        int ierr = pieicf_solve_adjacent_chain(Z, u_eff_array[j], gamma_per_u, ion_base, rec_total, tmp.data());
        if (ierr != 0) return 1000 + ierr;
        for (int i = 0; i <= Z; ++i) out_fractions_flat[j * (Z + 1) + i] = tmp[i];
    }
    return 0;
}

static inline double clamp01(double x) {
    if (x < 0.0) return 0.0;
    if (x > 1.0) return 1.0;
    return x;
}

// Linearly interpolate one row of a precomputed fraction grid.
//
// The grid is assumed to be uniformly spaced in logU.  Because linear
// interpolation of several ion stages can introduce tiny normalization errors,
// the interpolated vector is renormalized to sum to unity.
static void interp_grid_vec(
    double x, double xmin, double xmax, int ngrid,
    const double* flat, int stride, double* out
) {
    if (ngrid <= 1 || xmax == xmin) {
        for (int i = 0; i < stride; ++i) out[i] = flat[i];
        return;
    }
    if (x <= xmin) {
        for (int i = 0; i < stride; ++i) out[i] = flat[i];
        return;
    }
    if (x >= xmax) {
        const double* row = flat + (ngrid - 1) * stride;
        for (int i = 0; i < stride; ++i) out[i] = row[i];
        return;
    }
    double pos = (x - xmin) * (double)(ngrid - 1) / (xmax - xmin);
    int j = (int)std::floor(pos);
    if (j < 0) j = 0;
    if (j >= ngrid - 1) j = ngrid - 2;
    double t = pos - (double)j;
    const double* a = flat + j * stride;
    const double* b = flat + (j + 1) * stride;
    double total = 0.0;
    for (int i = 0; i < stride; ++i) {
        double v = (1.0 - t) * a[i] + t * b[i];
        if (v < 0.0 || !std::isfinite(v)) v = 0.0;
        out[i] = v;
        total += v;
    }
    if (total > 0.0 && std::isfinite(total)) {
        for (int i = 0; i < stride; ++i) out[i] /= total;
    }
}

struct StateOut {
    bool valid;
    double logu_low;
    double weight;
    double weight_unclamped;
    double o_ratio;
    double he_ratio;
    double o_icf;
    double objective;
};

// Evaluate one low/high-zone mixture.
//
// For a fixed high-zone state and trial logU_low, interpolate low-zone O/He
// fractions, solve weight_high from the helium constraint, then report the
// mixed O++/O+ ratio and oxygen ICF.  The root finder uses this state object to
// locate logU_low values that also satisfy the oxygen constraint.
static StateOut family_state(
    double logu_low,
    const double* o_high, const double* he_high,
    double grid_min, double grid_max, int ngrid,
    const double* o_grid, const double* he_grid,
    double obs_o_ratio, double obs_he_ratio
) {
    StateOut s;
    s.valid = false;
    s.logu_low = logu_low;
    s.weight = std::numeric_limits<double>::quiet_NaN();
    s.weight_unclamped = std::numeric_limits<double>::quiet_NaN();
    s.o_ratio = std::numeric_limits<double>::quiet_NaN();
    s.he_ratio = std::numeric_limits<double>::quiet_NaN();
    s.o_icf = std::numeric_limits<double>::quiet_NaN();
    s.objective = std::numeric_limits<double>::quiet_NaN();
    double o_low[9];
    double he_low[3];
    interp_grid_vec(logu_low, grid_min, grid_max, ngrid, o_grid, 9, o_low);
    interp_grid_vec(logu_low, grid_min, grid_max, ngrid, he_grid, 3, he_low);
    // He: charge +2 -> N=0; charge +1 -> N=1.
    double a = he_low[0];
    double b = he_high[0];
    double c = he_low[1];
    double d = he_high[1];
    double denom = (b - a) - obs_he_ratio * (d - c);
    if (std::fabs(denom) <= 1.0e-30 || !std::isfinite(denom)) return s;
    double w_unc = (obs_he_ratio * c - a) / denom;
    if (!std::isfinite(w_unc)) return s;
    if (w_unc < -1.0e-10 || w_unc > 1.0 + 1.0e-10) {
        s.weight_unclamped = w_unc;
        return s;
    }
    double w = clamp01(w_unc);
    // Oxygen: O+ charge +1 -> N=7; O++ charge +2 -> N=6.
    double op = (1.0 - w) * o_low[7] + w * o_high[7];
    double opp = (1.0 - w) * o_low[6] + w * o_high[6];
    double hep = (1.0 - w) * he_low[1] + w * he_high[1];
    double hepp = (1.0 - w) * he_low[0] + w * he_high[0];
    if (!(op > 0.0) || !(opp > 0.0) || !(hep > 0.0) || hepp < 0.0) return s;
    double o_ratio = opp / op;
    if (!(o_ratio > 0.0) || !std::isfinite(o_ratio)) return s;
    s.valid = true;
    s.weight = w;
    s.weight_unclamped = w_unc;
    s.o_ratio = o_ratio;
    s.he_ratio = hepp / hep;
    s.o_icf = 1.0 / (op + opp);
    s.objective = std::log10(o_ratio) - std::log10(obs_o_ratio);
    return s;
}

// Solve the O/He two-zone family on precomputed fraction grids.
//
// Python passes H/He/O fraction grids in logU.  This kernel scans a set of
// high-zone logU values, finds low-zone roots that satisfy the oxygen-ratio
// constraint after solving the helium-derived mixing weight, and writes all
// valid records into caller-owned output arrays.
//
// The kernel does not choose astrophysical fallbacks or preferred ICFs.  It
// only returns mathematically valid O/He two-zone records for Python to inspect.
// Return code 0 means the call completed; out_n_valid may still be zero if no
// valid two-zone solutions were found.
extern "C" int pieicf_solve_ohe_family_grid(
    int ngrid,
    double grid_logu_min,
    double grid_logu_max,
    const double* o_grid_flat,
    const double* he_grid_flat,
    double observed_o_ratio,
    double observed_he_ratio,
    double logu_low_min,
    double logu_low_max,
    double logu_high_min,
    double logu_high_max,
    int n_high,
    int nsamp,
    double tol,
    int max_records,
    int* out_n_valid,
    double* out_logu_low,
    double* out_logu_high,
    double* out_weight_high,
    double* out_weight_high_unclamped,
    double* out_oxygen_ratio,
    double* out_helium_ratio,
    double* out_oxygen_icf
) {
    if (out_n_valid) *out_n_valid = 0;
    if (ngrid < 2 || n_high < 2 || nsamp < 4 || max_records <= 0 || !o_grid_flat || !he_grid_flat || !out_n_valid ||
        !out_logu_low || !out_logu_high || !out_weight_high || !out_weight_high_unclamped || !out_oxygen_ratio || !out_helium_ratio || !out_oxygen_icf) return 1;
    if (!(observed_o_ratio > 0.0) || !(observed_he_ratio >= 0.0) || !std::isfinite(observed_o_ratio) || !std::isfinite(observed_he_ratio)) return 2;
    int n_valid = 0;
    for (int ih = 0; ih < n_high; ++ih) {
        double logu_high = logu_high_min + (logu_high_max - logu_high_min) * (double)ih / (double)(n_high - 1);
        double hi_low_bound = std::min(logu_high - 1.0e-4, logu_low_max);
        if (hi_low_bound <= logu_low_min) continue;
        double o_high[9];
        double he_high[3];
        interp_grid_vec(logu_high, grid_logu_min, grid_logu_max, ngrid, o_grid_flat, 9, o_high);
        interp_grid_vec(logu_high, grid_logu_min, grid_logu_max, ngrid, he_grid_flat, 3, he_high);
        bool have_prev = false;
        double prev_x = 0.0, prev_y = 0.0;
        bool found = false;
        double br0 = 0.0, br1 = 0.0;
        for (int i = 0; i <= nsamp; ++i) {
            double x = logu_low_min + (hi_low_bound - logu_low_min) * (double)i / (double)nsamp;
            StateOut s = family_state(x, o_high, he_high, grid_logu_min, grid_logu_max, ngrid, o_grid_flat, he_grid_flat, observed_o_ratio, observed_he_ratio);
            if (!s.valid || !std::isfinite(s.objective)) continue;
            double y = s.objective;
            if (have_prev) {
                if (prev_y == 0.0) { br0 = prev_x; br1 = prev_x; found = true; break; }
                if (prev_y * y <= 0.0) { br0 = prev_x; br1 = x; found = true; break; }
            }
            have_prev = true;
            prev_x = x;
            prev_y = y;
        }
        if (!found) continue;
        double root = br0;
        if (br0 != br1) {
            double a = br0, b = br1;
            StateOut sa = family_state(a, o_high, he_high, grid_logu_min, grid_logu_max, ngrid, o_grid_flat, he_grid_flat, observed_o_ratio, observed_he_ratio);
            for (int iter = 0; iter < 100; ++iter) {
                double m = 0.5 * (a + b);
                StateOut sm = family_state(m, o_high, he_high, grid_logu_min, grid_logu_max, ngrid, o_grid_flat, he_grid_flat, observed_o_ratio, observed_he_ratio);
                if (!sm.valid || !std::isfinite(sm.objective)) break;
                if (std::fabs(b - a) <= tol) { root = m; break; }
                if (sa.valid && sa.objective * sm.objective <= 0.0) {
                    b = m;
                } else {
                    a = m;
                    sa = sm;
                }
                root = 0.5 * (a + b);
            }
        }
        StateOut sr = family_state(root, o_high, he_high, grid_logu_min, grid_logu_max, ngrid, o_grid_flat, he_grid_flat, observed_o_ratio, observed_he_ratio);
        if (!sr.valid) continue;
        if (n_valid < max_records) {
            out_logu_low[n_valid] = root;
            out_logu_high[n_valid] = logu_high;
            out_weight_high[n_valid] = sr.weight;
            out_weight_high_unclamped[n_valid] = sr.weight_unclamped;
            out_oxygen_ratio[n_valid] = sr.o_ratio;
            out_helium_ratio[n_valid] = sr.he_ratio;
            out_oxygen_icf[n_valid] = sr.o_icf;
            ++n_valid;
        }
    }
    *out_n_valid = n_valid;
    return 0;
}




// Batched O/He Teff-grid adjacent-chain evaluation.
//
// This is the first backend routine that covers the actual Teff-grid ion
// fraction kernel used by the flux-proxy Teff solver.  Python still owns
// atomic-data parsing and the blackbody photoionization integrals, but passes
// one gamma_per_u row per Teff to C++.  C++ then solves the O and He adjacent
// ion chains for the full Teff grid in one call and returns the two proxy ion
// fractions needed by the benchmark: O++ (oxygen bound-electron index 6) and
// He++ (helium bound-electron index 0).
extern "C" int ctpie_eval_ohe_teff_grid_many(
    int n_teff,
    double u_eff,
    int z_o,
    int idx_o2,
    const double* gamma_o_flat,
    const double* ion_o,
    const double* rec_o,
    int z_he,
    int idx_he2,
    const double* gamma_he_flat,
    const double* ion_he,
    const double* rec_he,
    double* out_f_o2,
    double* out_f_he2
) {
    if (n_teff <= 0 || !(u_eff >= 0.0) || !std::isfinite(u_eff)) return 1;
    if (z_o <= 0 || z_o > 128 || z_he <= 0 || z_he > 128) return 2;
    if (idx_o2 < 0 || idx_o2 > z_o || idx_he2 < 0 || idx_he2 > z_he) return 3;
    if (!gamma_o_flat || !ion_o || !rec_o || !gamma_he_flat || !ion_he || !rec_he || !out_f_o2 || !out_f_he2) return 4;

    std::vector<double> tmp_o(z_o + 1, 0.0);
    std::vector<double> tmp_he(z_he + 1, 0.0);
    for (int j = 0; j < n_teff; ++j) {
        const double* go = gamma_o_flat + j * (z_o + 1);
        const double* gh = gamma_he_flat + j * (z_he + 1);
        int ierr_o = pieicf_solve_adjacent_chain(z_o, u_eff, go, ion_o, rec_o, tmp_o.data());
        int ierr_h = pieicf_solve_adjacent_chain(z_he, u_eff, gh, ion_he, rec_he, tmp_he.data());
        if (ierr_o != 0) return 1000 + ierr_o;
        if (ierr_h != 0) return 2000 + ierr_h;
        out_f_o2[j] = tmp_o[idx_o2];
        out_f_he2[j] = tmp_he[idx_he2];
    }
    return 0;
}

// Apply calibrated proxy scales to batched O++ and He++ fractions.
//
// This tiny backend helper is intentionally independent of atomic data.  The
// Python layer still owns atomic-data loading and PIE ion-fraction evaluation.
// This function lets the Teff proxy solver offload the vector arithmetic used
// after batched fraction evaluation when solver="cpp" is requested.
extern "C" int ctpie_eval_teff_logu_proxy_many(
    int n,
    const double* f_o2,
    const double* f_he2,
    double scale_o3,
    double scale_he2,
    double* out_oiii,
    double* out_heii
) {
    if (n <= 0 || !f_o2 || !f_he2 || !out_oiii || !out_heii) return 1;
    if (!(scale_o3 >= 0.0) || !(scale_he2 >= 0.0) || !std::isfinite(scale_o3) || !std::isfinite(scale_he2)) return 2;
    for (int i = 0; i < n; ++i) {
        double fo = f_o2[i];
        double fh = f_he2[i];
        out_oiii[i] = (std::isfinite(fo) && fo >= 0.0) ? scale_o3 * fo : std::numeric_limits<double>::quiet_NaN();
        out_heii[i] = (std::isfinite(fh) && fh >= 0.0) ? scale_he2 * fh : std::numeric_limits<double>::quiet_NaN();
    }
    return 0;
}
