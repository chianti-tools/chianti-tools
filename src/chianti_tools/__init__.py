"""CHIANTI atomic-data, emissivity, and diagnostic toolkit.

`chianti_tools` reads CHIANTI atomic-data folders directly and provides
starter n-level atom, emissivity, diagnostic, X-ray, conversion, and
recombination-data utilities.

The project is independent of ChiantiPy. ChiantiPy remains the official CHIANTI
spectral-modeling interface; `chianti_tools` is intended for lightweight direct
data access and custom post-processing workflows across CHIANTI 6--11 and
Cloudy-converted CHIANTI 9-style data.
"""

from . import atom, cel, cie, convert, cpp_backend, f90_backend, diagnostics, emissivity, ext, icf, io, obs, pie, rc, solver, xray
from .data import CHIANTI_DATABASE_URLS, CHIANTI_VERSION_ALIASES, resolve_chianti_version
from .backend_status import compiled_backend_status

from .io import (
    available_ions,
    bundled_chianti_path,
    clean_chianti_folder,
    download_chianti,
    update_chianti,
    get_root,
    get_wavelengths,
    get_energies,
    available_wavelengths,
    available_energies,
    prompt_download_chianti_if_missing,
    read_aij,
    read_elj,
    read_omij,
    read_omij_atomneb,
    set_root,
)

from .solver import calc_populations, calc_crit_density
from .emissivity import calc_emissivity, calc_emissivity_grid, calc_ratio_grid, print_transition, match_wavelength, match_wavelengths, match_wave_ratio
from .diagnostics import DiagnosticResult, calc_ec, calc_teff, calc_teff_ec, calc_temperature, recombination_auroral_contribution, calc_density, calc_temperature_diagnostic, calc_density_diagnostic, calc_cross_temden, calc_abundance, print_ionic
from .cie import (
    IoneqTable,
    AtomicFitData,
    read_ioneq,
    read_atomic_fit_data,
    get_ion_fraction_grid,
    calc_ion_fraction,
    calc_cie_fraction,
    calc_fit_fraction_grid_for_z,
    ion_to_z_stage,
)
from .rc import download_rc, download_rc_oii, build_o_ii_ssb17_orl_b_cache, bundled_rc_path, get_rc_root, set_rc_root, prompt_download_rc_if_missing, read_h_i_aeff, read_he_i_aeff, read_he_i_wavelengths, he_i_wavelength_to_linenum
from .rc import get_h_i_wavelengths, available_h_i_wavelengths, get_h_i_energies, available_h_i_energies, h_i_wavelength_to_transition, calc_emiss_h_i_rl, calc_emiss_h_beta, calc_emiss_h_alpha
from .rc import get_he_i_wavelengths, available_he_i_wavelengths, get_he_i_energies, available_he_i_energies, get_he_ii_wavelengths, available_he_ii_wavelengths, get_he_ii_energies, available_he_ii_energies, he_ii_wavelength_to_transition, read_he_ii_line_data
from .rc import read_c_ii_rc_data, read_c_iii_rc_data, read_n_ii_rc_data, read_n_ii_fsl13_data, read_aeff_n_ii_fsl13, read_n_iii_rc_data, read_o_ii_rc_data, read_o_ii_ssb17_data, read_aeff_o_ii_ssb17, read_ne_ii_rc_data
from .rc import calc_emiss_he_i_rl, calc_abund_he_i_rl, calc_emiss_he_i_ppb91_rl, calc_emiss_he_ii_rl, calc_abund_he_ii_rl
from .rc import calc_emiss_c_ii_rl, calc_abund_c_ii_rl, calc_emiss_c_iii_rl, calc_abund_c_iii_rl
from .rc import calc_emiss_n_ii_rl, calc_abund_n_ii_rl, calc_emiss_n_iii_rl, calc_abund_n_iii_rl
from .rc import calc_emiss_o_ii_rl, calc_abund_o_ii_rl, calc_emiss_ne_ii_rl, calc_abund_ne_ii_rl
from .rc import calc_emiss_rl, calc_abund_rl, calc_orl_plasma_diagnostic, calc_orl_temperature_diagnostic, RLPlasmaDiagnosticResult, he_i_temperature_ratio, calc_he_i_temperature, available_rl_sources, list_rl_sources, get_rl_wavelengths, get_rel_wavelengths, available_rl_wavelengths, get_rl_energies, available_rl_energies
from .cel import list_diagnostics, get_diagnostic, list_lines, get_line, get_line_label, print_line_list
from .icf import (
    ICFResult,
    ICFMCResult,
    list_icf_schemes,
    calc_adf,
    calc_adf_mc,
    calc_log_adf,
    calc_log_adf_mc,
    calc_adf_log10,
    calc_adf_log10_mc,
    calc_icfs,
    calc_element_abundance,
    calc_dms14_abundance,
    calc_element_abundance_mc,
    calc_total_abundances,
    calc_total_abundances_mc,
    calc_he_abundance,
    calc_o_abundance,
    calc_n_abundance,
    calc_ne_abundance,
    calc_s_abundance,
    calc_ar_abundance,
    calc_cl_abundance,
    calc_c_abundance,
    calc_fe_abundance,
    calc_c_orl_abundance,
    calc_n_orl_abundance,
    calc_o_orl_abundance,
    list_classical_icf_formulas,
    calc_n_over_o,
    calc_ne_over_o,
    calc_c_over_o,
)
from .ext import redlaw, redlaw_x, redlaw_ccm, redlaw_gal, redlaw_gal2, redlaw_jbk, redlaw_fm, redlaw_smc, redlaw_lmc, list_ext_laws, deredden_flux, deredden_relflux, h_i_balmer_emissivity, h_i_balmer_intrinsic_ratio, c_hbeta_from_balmer_multi, iterate_balmer_extinction_conditions, deredden_line_table, balmer_lines_from_table, IterativeExtinctionResult

from .pie import (
    calc_icfs as calc_pie_icfs,
    calc_ion_fractions as calc_pie_ion_fractions,
    solve_teff_logu_from_o_he as solve_pie_teff_logu_from_o_he,
    solve_teff_logu_from_o3_he2_lines as solve_pie_teff_logu_from_o3_he2_lines,
    solve_teff_logu_twozone_from_o_he as solve_pie_teff_logu_twozone_from_o_he,
)
from .obs import LineTable, read_line_table, read_cds_line_table, select_object, parse_line_label, make_line_label, classify_line, get_line_intensity, calc_line_ratio_from_table, calc_cel_ionic_abundance_from_table, calc_cel_ionic_abundances_from_table

__version__ = "0.3.81"

# Offer data downloads only in interactive sessions.  These calls never prompt
# during non-interactive scripts/tests and can be disabled with
# CHIANTI_TOOLS_NO_PROMPT=1.
prompt_download_chianti_if_missing()
prompt_download_rc_if_missing()

__all__ = [
    "__version__",
    "atom",
    "convert",
    "cpp_backend",
    "backend_status",
    "f90_backend",
    "cel",
    "diagnostics",
    "emissivity",
    "io",
    "obs",
    "pie",
    "rc",
    "solver",
    "xray",
    "icf",
    "CHIANTI_DATABASE_URLS",
    "CHIANTI_VERSION_ALIASES",
    "resolve_chianti_version",
    "compiled_backend_status",
    "available_ions",
    "bundled_chianti_path",
    "clean_chianti_folder",
    "download_chianti",
    "update_chianti",
    "get_root",
    "get_wavelengths",
    "get_energies",
    "available_wavelengths",
    "available_energies",
    "prompt_download_chianti_if_missing",
    "read_aij",
    "read_elj",
    "read_omij",
    "read_omij_atomneb",
    "set_root",
    "calc_populations",
    "calc_crit_density",
    "calc_emissivity",
    "calc_emissivity_grid",
    "calc_ratio_grid",
    "print_transition",
    "match_wavelength",
    "match_wavelengths",
    "match_wave_ratio",
    "DiagnosticResult",
    "he_i_temperature_ratio",
    "calc_he_i_temperature",
    "calc_temperature",
    "recombination_auroral_contribution",
    "calc_density",
    "calc_temperature_diagnostic",
    "calc_density_diagnostic",
    "calc_cross_temden",
    "calc_abundance",
    "print_ionic",
    "list_diagnostics",
    "get_diagnostic",
    "list_lines",
    "get_line",
    "get_line_label",
    "print_line_list",
    "ICFResult",
    "ICFMCResult",
    "list_icf_schemes",
    "calc_adf",
    "calc_adf_mc",
    "calc_log_adf",
    "calc_log_adf_mc",
    "calc_adf_log10",
    "calc_adf_log10_mc",
    "calc_icfs",
    "calc_element_abundance",
    "calc_dms14_abundance",
    "calc_element_abundance_mc",
    "calc_total_abundances",
    "calc_total_abundances_mc",
    "calc_he_abundance",
    "calc_o_abundance",
    "calc_n_abundance",
    "calc_ne_abundance",
    "calc_s_abundance",
    "calc_ar_abundance",
    "calc_cl_abundance",
    "calc_c_abundance",
    "calc_fe_abundance",
    "calc_n_over_o",
    "calc_ne_over_o",
    "calc_c_over_o",
    "calc_pie_icfs",
    "calc_pie_ion_fractions",
    "solve_pie_teff_logu_from_o_he",
    "solve_pie_teff_logu_from_o3_he2_lines",
    "solve_pie_teff_logu_twozone_from_o_he",
    "download_rc",
    "download_rc_oii",
    "build_o_ii_ssb17_orl_b_cache",
    "calc_emiss_h_i_rl",
    "calc_emiss_h_beta",
    "calc_emiss_h_alpha",
    "calc_emiss_he_i_rl",
    "calc_abund_he_i_rl",
    "calc_emiss_he_i_ppb91_rl",
    "calc_emiss_he_ii_rl",
    "calc_abund_he_ii_rl",
    "calc_emiss_c_ii_rl",
    "calc_abund_c_ii_rl",
    "calc_emiss_c_iii_rl",
    "calc_abund_c_iii_rl",
    "calc_emiss_n_ii_rl",
    "calc_abund_n_ii_rl",
    "calc_emiss_n_iii_rl",
    "calc_abund_n_iii_rl",
    "calc_emiss_o_ii_rl",
    "calc_abund_o_ii_rl",
    "calc_emiss_ne_ii_rl",
    "calc_abund_ne_ii_rl",
    "bundled_rc_path",
    "get_rc_root",
    "set_rc_root",
    "prompt_download_rc_if_missing",
    "read_h_i_aeff",
    "read_he_i_aeff",
    "read_he_i_wavelengths",
    "he_i_wavelength_to_linenum",
    "get_h_i_wavelengths",
    "available_h_i_wavelengths",
    "get_h_i_energies",
    "available_h_i_energies",
    "h_i_wavelength_to_transition",
    "get_he_i_wavelengths",
    "available_he_i_wavelengths",
    "get_he_i_energies",
    "available_he_i_energies",
    "get_he_ii_wavelengths",
    "available_he_ii_wavelengths",
    "get_he_ii_energies",
    "available_he_ii_energies",
    "he_ii_wavelength_to_transition",
    "read_he_ii_line_data",
    "read_c_ii_rc_data",
    "read_c_iii_rc_data",
    "read_n_ii_rc_data",
    "read_n_ii_fsl13_data",
    "read_aeff_n_ii_fsl13",
    "read_n_iii_rc_data",
    "read_o_ii_rc_data",
    "read_o_ii_ssb17_data",
    "read_aeff_o_ii_ssb17",
    "read_ne_ii_rc_data",
    "ext",
    "calc_emiss_rl",
    "calc_abund_rl",
    "available_rl_sources",
    "list_rl_sources",
    "get_rl_wavelengths",
    "get_rel_wavelengths",
    "available_rl_wavelengths",
    "get_rl_energies",
    "available_rl_energies",
    "redlaw",
    "redlaw_x",
    "redlaw_ccm",
    "redlaw_gal",
    "redlaw_gal2",
    "redlaw_jbk",
    "redlaw_fm",
    "redlaw_smc",
    "redlaw_lmc",
    "list_ext_laws",
    "deredden_flux",
    "deredden_relflux",
    "h_i_balmer_emissivity",
    "h_i_balmer_intrinsic_ratio",
    "c_hbeta_from_balmer_multi",
    "IterativeExtinctionResult",
    "balmer_lines_from_table",
    "deredden_line_table",
    "iterate_balmer_extinction_conditions",
    "LineTable",
    "read_line_table",
    "read_cds_line_table",
    "select_object",
    "parse_line_label",
    "make_line_label",
    "classify_line",
    "get_line_intensity",
    "calc_line_ratio_from_table",
    "calc_cel_ionic_abundance_from_table",
    "calc_cel_ionic_abundances_from_table",
]

# Announce bundled CHIANTI data when available and no explicit root has been set.
try:
    _bundled = bundled_chianti_path()
    if _bundled.exists() and _bundled.is_dir() and get_root() == _bundled:
        from .io import _announce_chianti_root as _chianti_tools_announce_root
        _chianti_tools_announce_root(_bundled)
except Exception:
    pass

