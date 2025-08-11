"""Classical PN ionization-correction-factor example.

This example starts from already-derived ionic abundances relative to H+.
Use chianti_tools CEL/RL abundance functions to derive those ionic abundances
from spectra, then use chianti_tools.icf to estimate total elemental abundances.

The formulas shown here are classical Kingsburgh-Barlow-style prescriptions,
not the newer Delgado-Inglada et al. (2014) model-grid ICFs.
"""

import chianti_tools as ct
from chianti_tools import icf


# Example ionic abundances relative to H+.
# Replace these numbers with ionic abundances derived from your spectrum.
ions = {
    "He+": 0.105,
    "He++": 0.004,
    "O+": 1.2e-5,
    "O++": 3.5e-4,
    "N+": 2.4e-6,
    "Ne++": 7.0e-5,
    "S+": 1.5e-7,
    "S++": 4.5e-6,
    "Ar++": 8.0e-7,
    "Ar3+": 2.0e-7,
    "Cl++": 1.0e-8,
    "C++": 2.2e-4,
}

print("Available ICF schemes:", icf.list_icf_schemes())
print()

print("Classical elemental abundances")
for element in ["He", "O", "N", "Ne", "S", "Ar", "Cl", "C"]:
    try:
        result = icf.calc_element_abundance(element, ions)
    except Exception as exc:
        print(f"{element:>2s}: skipped ({exc})")
        continue
    print(
        f"{element:>2s}/H = {result.value:.4e}  "
        f"ICF={result.icf:.4g}  observed={result.observed:.4e}"
    )
    print(f"      {result.formula}")
    if result.note:
        print(f"      note: {result.note}")

print()
print("Classical abundance ratios")
print(f"N/O  = {icf.calc_n_over_o(ions=ions).value:.4e}")
print(f"Ne/O = {icf.calc_ne_over_o(ions=ions).value:.4e}")
print(f"C/O  = {icf.calc_c_over_o(ions=ions).value:.4e}")

print()
print("ADF helper")
cel_o2 = 3.5e-4
orl_o2 = 7.0e-4
print(f"ADF(O++) = ORL/CEL = {ct.calc_adf(orl_o2, cel_o2):.3f}")
print(f"log10 ADF(O++) = {ct.calc_log_adf(orl_o2, cel_o2):.3f}")
