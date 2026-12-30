chianti-tool api reference
==========================

This page is generated from public classes and functions defined in ``src/chianti_tools``.
Objects are grouped by module so the HTML reference remains easy to browse.

.. contents:: Module groups
   :local:
   :depth: 2

chianti_tools
-------------

.. automodule:: chianti_tools
   :no-members:

Top-level convenience imports are available from ``chianti_tools``.
The implementation objects are documented in the module-specific sections below.

chianti_tools.supplemental_data
-------------------------------

.. automodule:: chianti_tools.supplemental_data
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.supplemental_data.DataArchive
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.supplemental_data.sha256

.. autofunction:: chianti_tools.supplemental_data.stage_archive

.. autofunction:: chianti_tools.supplemental_data.install_tree

.. autofunction:: chianti_tools.supplemental_data.download_hydrogenic_data

.. autofunction:: chianti_tools.supplemental_data.download_heliumlike_data

.. autofunction:: chianti_tools.supplemental_data.get_hydrogenic_root

.. autofunction:: chianti_tools.supplemental_data.get_heliumlike_root

.. autofunction:: chianti_tools.supplemental_data.set_hydrogenic_root

.. autofunction:: chianti_tools.supplemental_data.set_heliumlike_root

.. autofunction:: chianti_tools.supplemental_data.hydrogenic_data_path

.. autofunction:: chianti_tools.supplemental_data.heliumlike_data_path

.. autofunction:: chianti_tools.supplemental_data.prompt_download_hydrogenic_if_missing

chianti_tools.cel
-----------------

.. automodule:: chianti_tools.cel
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.cel.list_diagnostics

.. autofunction:: chianti_tools.cel.get_diagnostic

.. autofunction:: chianti_tools.cel.list_lines

.. autofunction:: chianti_tools.cel.get_line

.. autofunction:: chianti_tools.cel.get_line_label

.. autofunction:: chianti_tools.cel.print_line_list

chianti_tools.rc
----------------

.. automodule:: chianti_tools.rc
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rc.AtomNebLikeDict
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rc.DiagnosticResult
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rc.RLPlasmaDiagnosticResult
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rc.bundled_rc_path

.. autofunction:: chianti_tools.rc.datapath_file

.. autofunction:: chianti_tools.rc.prompt_download_rc_if_missing

.. autofunction:: chianti_tools.rc.download_rc

.. autofunction:: chianti_tools.rc.download_rc_oii

.. autofunction:: chianti_tools.rc.set_rc_root

.. autofunction:: chianti_tools.rc.get_rc_root

.. autofunction:: chianti_tools.rc.rc_path

.. autofunction:: chianti_tools.rc.available_rc_files

.. autofunction:: chianti_tools.rc.read_numeric_table

.. autofunction:: chianti_tools.rc.read_sh95_file

.. autofunction:: chianti_tools.rc.read_h_i_aeff

.. autofunction:: chianti_tools.rc.read_he_i_wavelengths

.. autofunction:: chianti_tools.rc.he_i_wavelength_to_linenum

.. autofunction:: chianti_tools.rc.read_he_i_aeff

.. autofunction:: chianti_tools.rc.read_he_ii_aeff

.. autofunction:: chianti_tools.rc.read_c_ii_rc_data

.. autofunction:: chianti_tools.rc.read_ne_ii_rc_data

.. autofunction:: chianti_tools.rc.read_n_ii_rc_data

.. autofunction:: chianti_tools.rc.read_o_ii_rc_data

.. autofunction:: chianti_tools.rc.read_c_iii_rc_data

.. autofunction:: chianti_tools.rc.read_n_iii_rc_data

.. autofunction:: chianti_tools.rc.read_collection_file

.. autofunction:: chianti_tools.rc.read_ppb91_file

.. autofunction:: chianti_tools.rc.read_pfsd12_file

.. autofunction:: chianti_tools.rc.read_fsl13_file

.. autofunction:: chianti_tools.rc.build_o_ii_ssb17_orl_b_cache

.. autofunction:: chianti_tools.rc.find_ssb17_oii_lines

.. autofunction:: chianti_tools.rc.read_ssb17_oii_lines

.. autofunction:: chianti_tools.rc.read_n_ii_fsl13_data

.. autofunction:: chianti_tools.rc.read_o_ii_ssb17_data

.. autofunction:: chianti_tools.rc.read_aeff_o_ii_ssb17

.. autofunction:: chianti_tools.rc.read_aeff_n_ii_fsl13

.. autofunction:: chianti_tools.rc.find_aeff_sh95_column

.. autofunction:: chianti_tools.rc.calc_emiss_he_i_ppb91_rl

.. autofunction:: chianti_tools.rc.calc_emiss_he_i_rl

.. autofunction:: chianti_tools.rc.calc_abund_he_i_rl

.. autofunction:: chianti_tools.rc.read_he_ii_line_data

.. autofunction:: chianti_tools.rc.calc_emiss_he_ii_rl

.. autofunction:: chianti_tools.rc.calc_abund_he_ii_rl

.. autofunction:: chianti_tools.rc.calc_emiss_c_ii_rl

.. autofunction:: chianti_tools.rc.calc_abund_c_ii_rl

.. autofunction:: chianti_tools.rc.calc_emiss_c_iii_rl

.. autofunction:: chianti_tools.rc.calc_abund_c_iii_rl

.. autofunction:: chianti_tools.rc.calc_emiss_n_iii_rl

.. autofunction:: chianti_tools.rc.calc_abund_n_iii_rl

.. autofunction:: chianti_tools.rc.calc_emiss_ne_ii_rl

.. autofunction:: chianti_tools.rc.calc_abund_ne_ii_rl

.. autofunction:: chianti_tools.rc.calc_emiss_n_ii_rl

.. autofunction:: chianti_tools.rc.calc_abund_n_ii_rl

.. autofunction:: chianti_tools.rc.calc_emiss_o_ii_rl

.. autofunction:: chianti_tools.rc.calc_abund_o_ii_rl

.. autofunction:: chianti_tools.rc.get_he_i_wavelengths

.. autofunction:: chianti_tools.rc.get_he_ii_wavelengths

.. autofunction:: chianti_tools.rc.he_ii_wavelength_to_transition

.. autofunction:: chianti_tools.rc.recombination_auroral_contribution

.. autofunction:: chianti_tools.rc.he_i_temperature_ratio

.. autofunction:: chianti_tools.rc.calc_he_i_temperature

.. autofunction:: chianti_tools.rc.calc_orl_plasma_diagnostic

.. autofunction:: chianti_tools.rc.calc_orl_temperature_diagnostic

.. autofunction:: chianti_tools.rc.calc_emiss_rl

.. autofunction:: chianti_tools.rc.calc_abund_rl

.. autofunction:: chianti_tools.rc.get_rl_wavelengths

.. autofunction:: chianti_tools.rc.get_h_i_wavelengths

.. autofunction:: chianti_tools.rc.h_i_wavelength_to_transition

.. autofunction:: chianti_tools.rc.calc_emiss_h_i_rl

.. autofunction:: chianti_tools.rc.calc_emiss_h_beta

.. autofunction:: chianti_tools.rc.calc_emiss_h_alpha

.. autofunction:: chianti_tools.rc.get_h_i_energies

.. autofunction:: chianti_tools.rc.get_he_i_energies

.. autofunction:: chianti_tools.rc.get_he_ii_energies

.. autofunction:: chianti_tools.rc.get_rl_energies

.. autofunction:: chianti_tools.rc.available_rl_sources

chianti_tools.cloudy_data
-------------------------

.. automodule:: chianti_tools.cloudy_data
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.cloudy_data.CloudyArchive
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.cloudy_data.resolve_cloudy_archive

.. autofunction:: chianti_tools.cloudy_data.bundled_cloudy_path

.. autofunction:: chianti_tools.cloudy_data.verify_cloudy_data

.. autofunction:: chianti_tools.cloudy_data.get_cloudy_root

.. autofunction:: chianti_tools.cloudy_data.set_cloudy_root

.. autofunction:: chianti_tools.cloudy_data.cloudy_data_path

.. autofunction:: chianti_tools.cloudy_data.download_cloudy_data

.. autofunction:: chianti_tools.cloudy_data.prompt_download_cloudy_if_missing

chianti_tools.ext
-----------------

.. automodule:: chianti_tools.ext
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.ext.ExtinctionResult
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.ext.IterativeExtinctionResult
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.ext.redlaw_ccm

.. autofunction:: chianti_tools.ext.redlaw_gal

.. autofunction:: chianti_tools.ext.redlaw_gal2

.. autofunction:: chianti_tools.ext.redlaw_jbk

.. autofunction:: chianti_tools.ext.redlaw_fm

.. autofunction:: chianti_tools.ext.redlaw_smc

.. autofunction:: chianti_tools.ext.redlaw_lmc

.. autofunction:: chianti_tools.ext.list_ext_laws

.. autofunction:: chianti_tools.ext.redlaw_iraf_gal

.. autofunction:: chianti_tools.ext.redlaw_iraf_gal2

.. autofunction:: chianti_tools.ext.redlaw_iraf_gal3

.. autofunction:: chianti_tools.ext.redlaw_iraf_jbk

.. autofunction:: chianti_tools.ext.redlaw_iraf_smc

.. autofunction:: chianti_tools.ext.redlaw_iraf_lmc

.. autofunction:: chianti_tools.ext.redlaw

.. autofunction:: chianti_tools.ext.redlaw_x

.. autofunction:: chianti_tools.ext.deredden_flux

.. autofunction:: chianti_tools.ext.deredden_relflux

.. autofunction:: chianti_tools.ext.apply_extinction_correction

.. autofunction:: chianti_tools.ext.deredden_intensity

.. autofunction:: chianti_tools.ext.balmer_line_list

.. autofunction:: chianti_tools.ext.filter_balmer_lines

.. autofunction:: chianti_tools.ext.h_i_balmer_emissivity

.. autofunction:: chianti_tools.ext.h_i_balmer_intrinsic_ratio

.. autofunction:: chianti_tools.ext.c_hbeta_from_balmer_multi

.. autofunction:: chianti_tools.ext.c_hbeta_from_balmer

.. autofunction:: chianti_tools.ext.balmer_lines_from_table

.. autofunction:: chianti_tools.ext.deredden_line_table

.. autofunction:: chianti_tools.ext.iterate_balmer_extinction_conditions

.. autofunction:: chianti_tools.ext.c_hbeta_from_radio_hbeta

.. autofunction:: chianti_tools.ext.c_hbeta_from_radio

.. autofunction:: chianti_tools.ext.ebv_from_c_hbeta

.. autofunction:: chianti_tools.ext.c_hbeta_from_ebv

chianti_tools.cie
-----------------

.. automodule:: chianti_tools.cie
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.cie.IoneqTable
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.cie.ColFit
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.cie.RRFit
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.cie.HDRFit
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.cie.LDRFit
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.cie.AtomicFitData
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.cie.default_atomic_path

.. autofunction:: chianti_tools.cie.read_atomic_fit_data

.. autofunction:: chianti_tools.cie.calc_fit_fraction_grid_for_z

.. autofunction:: chianti_tools.cie.calc_fit_ion_fraction

.. autofunction:: chianti_tools.cie.ioneq_path

.. autofunction:: chianti_tools.cie.read_ioneq

.. autofunction:: chianti_tools.cie.clear_cache

.. autofunction:: chianti_tools.cie.ion_to_z_stage

.. autofunction:: chianti_tools.cie.available_ions

.. autofunction:: chianti_tools.cie.get_ion_fraction_grid

.. autofunction:: chianti_tools.cie.calc_ion_fraction

chianti_tools.diagnostics
-------------------------

.. automodule:: chianti_tools.diagnostics
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.diagnostics.DiagnosticResult
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.diagnostics.calc_ec

.. autofunction:: chianti_tools.diagnostics.calc_teff

.. autofunction:: chianti_tools.diagnostics.calc_teff_ec

.. autofunction:: chianti_tools.diagnostics.recombination_auroral_contribution

.. autofunction:: chianti_tools.diagnostics.he_i_temperature_ratio

.. autofunction:: chianti_tools.diagnostics.calc_he_i_temperature

.. autofunction:: chianti_tools.diagnostics.calc_temperature

.. autofunction:: chianti_tools.diagnostics.calc_density

.. autofunction:: chianti_tools.diagnostics.calc_temperature_diagnostic

.. autofunction:: chianti_tools.diagnostics.calc_density_diagnostic

.. autofunction:: chianti_tools.diagnostics.calc_cross_temden

.. autofunction:: chianti_tools.diagnostics.hbeta_emissivity_from_sh95

.. autofunction:: chianti_tools.diagnostics.calc_abundance

.. autofunction:: chianti_tools.diagnostics.print_ionic

chianti_tools.icf
-----------------

.. automodule:: chianti_tools.icf
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.icf.ICFResult
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.icf.ICFMCResult
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.icf.list_icf_schemes

.. autofunction:: chianti_tools.icf.calc_dms14_abundance

.. autofunction:: chianti_tools.icf.calc_ec

.. autofunction:: chianti_tools.icf.calc_teff

.. autofunction:: chianti_tools.icf.calc_teff_ec

.. autofunction:: chianti_tools.icf.calc_adf

.. autofunction:: chianti_tools.icf.calc_log_adf

.. autofunction:: chianti_tools.icf.calc_adf_log10

.. autofunction:: chianti_tools.icf.calc_o_abundance

.. autofunction:: chianti_tools.icf.calc_he_abundance

.. autofunction:: chianti_tools.icf.calc_n_over_o

.. autofunction:: chianti_tools.icf.calc_ne_over_o

.. autofunction:: chianti_tools.icf.calc_c_over_o

.. autofunction:: chianti_tools.icf.calc_n_abundance

.. autofunction:: chianti_tools.icf.calc_ne_abundance

.. autofunction:: chianti_tools.icf.calc_s_abundance

.. autofunction:: chianti_tools.icf.calc_ar_abundance

.. autofunction:: chianti_tools.icf.calc_cl_abundance

.. autofunction:: chianti_tools.icf.calc_fe_abundance

.. autofunction:: chianti_tools.icf.calc_c_abundance

.. autofunction:: chianti_tools.icf.calc_c_orl_abundance

.. autofunction:: chianti_tools.icf.calc_n_orl_abundance

.. autofunction:: chianti_tools.icf.calc_o_orl_abundance

.. autofunction:: chianti_tools.icf.list_classical_icf_formulas

.. autofunction:: chianti_tools.icf.calc_element_abundance

.. autofunction:: chianti_tools.icf.calc_total_abundances

.. autofunction:: chianti_tools.icf.calc_icfs

.. autofunction:: chianti_tools.icf.calc_adf_mc

.. autofunction:: chianti_tools.icf.calc_log_adf_mc

.. autofunction:: chianti_tools.icf.calc_adf_log10_mc

.. autofunction:: chianti_tools.icf.calc_element_abundance_mc

.. autofunction:: chianti_tools.icf.calc_total_abundances_mc

chianti_tools.xray
------------------

.. automodule:: chianti_tools.xray
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.xray.XrayLineWindow
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.xray.wavelength_to_energy_keV

.. autofunction:: chianti_tools.xray.energy_keV_to_wavelength_A

.. autofunction:: chianti_tools.xray.xray_band_label

.. autofunction:: chianti_tools.xray.parse_band

.. autofunction:: chianti_tools.xray.parse_xray_band_list

.. autofunction:: chianti_tools.xray.xray_band_preset_list

.. autofunction:: chianti_tools.xray.merge_xray_band_strings

.. autofunction:: chianti_tools.xray.in_energy_band

.. autofunction:: chianti_tools.xray.energy_mask

.. autofunction:: chianti_tools.xray.wavelength_window_to_energy_range

.. autofunction:: chianti_tools.xray.line_window_mask

.. autofunction:: chianti_tools.xray.band_sum

.. autofunction:: chianti_tools.xray.integrate_energy_spectrum

.. autofunction:: chianti_tools.xray.photon_spectrum_to_energy_spectrum

.. autofunction:: chianti_tools.xray.atomdb_linelist_mask

.. autofunction:: chianti_tools.xray.atomdb_linelist_energy_coeff

.. autofunction:: chianti_tools.xray.summarize_atomdb_linelist

.. autofunction:: chianti_tools.xray.spectrum_band_coefficients

.. autofunction:: chianti_tools.xray.line_volume_emissivity

.. autofunction:: chianti_tools.xray.atomdb_volume_emissivity

.. autofunction:: chianti_tools.xray.match_transition_by_wavelength

.. autofunction:: chianti_tools.xray.direct_excitation_line_coeff

.. autofunction:: chianti_tools.xray.chianti_coeff_for_pairs_with_coronal_fallback

.. autofunction:: chianti_tools.xray.chianti_line_coeff_with_coronal_fallback

.. autofunction:: chianti_tools.xray.levels_string_from_pairs

.. autofunction:: chianti_tools.xray.sum_lines_by_band

chianti_tools.io
----------------

.. automodule:: chianti_tools.io
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.io.Level
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.io.RadiativeTransition
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.io.CollisionTransition
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.io.package_root

.. autofunction:: chianti_tools.io.bundled_chianti_path

.. autofunction:: chianti_tools.io.datapath_file

.. autofunction:: chianti_tools.io.prompt_download_chianti_if_missing

.. autofunction:: chianti_tools.io.clean_chianti_folder

.. autofunction:: chianti_tools.io.download_chianti

.. autofunction:: chianti_tools.io.update_chianti

.. autofunction:: chianti_tools.io.set_root

.. autofunction:: chianti_tools.io.get_root

.. autofunction:: chianti_tools.io.parse_ion_name

.. autofunction:: chianti_tools.io.roman_to_int

.. autofunction:: chianti_tools.io.int_to_roman

.. autofunction:: chianti_tools.io.ion_path

.. autofunction:: chianti_tools.io.ion_basename

.. autofunction:: chianti_tools.io.clean_reference_line

.. autofunction:: chianti_tools.io.extract_references

.. autofunction:: chianti_tools.io.read_levels_raw

.. autofunction:: chianti_tools.io.read_elj

.. autofunction:: chianti_tools.io.read_aij_raw

.. autofunction:: chianti_tools.io.read_aij

.. autofunction:: chianti_tools.io.get_wavelengths

.. autofunction:: chianti_tools.io.get_energies

.. autofunction:: chianti_tools.io.read_scups_raw

.. autofunction:: chianti_tools.io.read_splups_raw

.. autofunction:: chianti_tools.io.find_collision_file

.. autofunction:: chianti_tools.io.read_collisions_raw

.. autofunction:: chianti_tools.io.read_omij

.. autofunction:: chianti_tools.io.read_omij_atomneb

.. autofunction:: chianti_tools.io.read_ion

.. autofunction:: chianti_tools.io.available_ions

chianti_tools.atom
------------------

.. automodule:: chianti_tools.atom
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.atom.IonAtomData
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.atom.read_atom_data

.. autofunction:: chianti_tools.atom.levels_to_pairs

chianti_tools.solver
--------------------

.. automodule:: chianti_tools.solver
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.solver.collisional_rate_matrix

.. autofunction:: chianti_tools.solver.calc_populations

.. autofunction:: chianti_tools.solver.calc_crit_density

chianti_tools.emissivity
------------------------

.. automodule:: chianti_tools.emissivity
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.emissivity.wavelength_for_pair

.. autofunction:: chianti_tools.emissivity.pairs_for_wavelengths

.. autofunction:: chianti_tools.emissivity.match_wavelengths_in_aij

.. autofunction:: chianti_tools.emissivity.format_wavelength_matches

.. autofunction:: chianti_tools.emissivity.levels_from_wavelengths

.. autofunction:: chianti_tools.emissivity.split_wavelength_ratio_expression

.. autofunction:: chianti_tools.emissivity.level_strings_from_wave_ratio

.. autofunction:: chianti_tools.emissivity.wavelength_ratio_match_report

.. autofunction:: chianti_tools.emissivity.line_ratio

.. autofunction:: chianti_tools.emissivity.match_wavelength

.. autofunction:: chianti_tools.emissivity.match_wavelengths

.. autofunction:: chianti_tools.emissivity.match_wave_ratio

.. autofunction:: chianti_tools.emissivity.print_transition

.. autofunction:: chianti_tools.emissivity.calc_emissivity_grid

.. autofunction:: chianti_tools.emissivity.calc_ratio_grid

.. autofunction:: chianti_tools.emissivity.calc_emissivity

chianti_tools.convert
---------------------

.. automodule:: chianti_tools.convert
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.convert.run_converter

.. autofunction:: chianti_tools.convert.run_chianti2atomneb

.. autofunction:: chianti_tools.convert.run_rc2atomneb

chianti_tools.rt.sed
--------------------

.. automodule:: chianti_tools.rt.sed
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.sed.SED
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.sed.SEDHistory
   :members:
   :show-inheritance:

chianti_tools.rt.energy
-----------------------

.. automodule:: chianti_tools.rt.energy
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.energy.EnergyGrid
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.energy.GroupedSED
   :members:
   :show-inheritance:

chianti_tools.rt.sources
------------------------

.. automodule:: chianti_tools.rt.sources
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.sources.PointSource
   :members:
   :show-inheritance:

chianti_tools.rt.state
----------------------

.. automodule:: chianti_tools.rt.state
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.state.IonLayout
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.state.PlasmaState
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.state.RadiationField
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.state.charge_from_bound_electrons

.. autofunction:: chianti_tools.rt.state.bound_electrons_from_charge

chianti_tools.rt.atomic
-----------------------

.. automodule:: chianti_tools.rt.atomic
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.atomic.audit_atomic_coverage

chianti_tools.rt.native
-----------------------

.. automodule:: chianti_tools.rt.native
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.native.native_rt_status

.. autofunction:: chianti_tools.rt.native.electron_density

chianti_tools.rt.spectral
-------------------------

.. automodule:: chianti_tools.rt.spectral
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.spectral.PhotoCrossSections
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.spectral.SpectralKernels
   :members:
   :show-inheritance:

chianti_tools.rt.chianti_rates
------------------------------

.. automodule:: chianti_tools.rt.chianti_rates
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.chianti_rates.inventory_chianti_rates

.. autofunction:: chianti_tools.rt.chianti_rates.restore_chianti_rates

chianti_tools.rt.electron_rates
-------------------------------

.. automodule:: chianti_tools.rt.electron_rates
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.electron_rates.ElectronRateTable
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.electron_rates.ChiantiElectronRates
   :members:
   :show-inheritance:

chianti_tools.rt.legacy_rates
-----------------------------

.. automodule:: chianti_tools.rt.legacy_rates
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.legacy_rates.LegacyElectronRates
   :members:
   :show-inheritance:

chianti_tools.rt.equilibrium
----------------------------

.. automodule:: chianti_tools.rt.equilibrium
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.equilibrium.EquilibriumResult
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.equilibrium.solve_equilibrium

.. autofunction:: chianti_tools.rt.equilibrium.equilibrium_from_radiation

chianti_tools.rt.auger
----------------------

.. automodule:: chianti_tools.rt.auger
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.auger.AugerRecord
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.auger.AugerProbabilities
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.auger.PhotoTransitionKernels
   :members:
   :show-inheritance:

chianti_tools.rt.fluorescence
-----------------------------

.. automodule:: chianti_tools.rt.fluorescence
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.fluorescence.FluorescenceRecord
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.fluorescence.FluorescenceYields
   :members:
   :show-inheritance:

chianti_tools.rt.fluorescence_lines
-----------------------------------

.. automodule:: chianti_tools.rt.fluorescence_lines
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.fluorescence_lines.FluorescenceSpectrum
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.fluorescence_lines.FluorescenceLineRates
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.fluorescence_lines.FluorescenceLineKernels
   :members:
   :show-inheritance:

chianti_tools.rt.relaxation
---------------------------

.. automodule:: chianti_tools.rt.relaxation
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.relaxation.IonizationPotentials
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.relaxation.VacancyEnergy
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.relaxation.RelaxationEnergyRates
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.relaxation.RelaxationEnergyKernels
   :members:
   :show-inheritance:

chianti_tools.rt.auger_energy
-----------------------------

.. automodule:: chianti_tools.rt.auger_energy
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.auger_energy.AugerEnergyChoice
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.auger_energy.AugerEnergyRates
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.auger_energy.AugerEnergyKernels
   :members:
   :show-inheritance:

chianti_tools.rt.auger_deposition
---------------------------------

.. automodule:: chianti_tools.rt.auger_deposition
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.auger_deposition.FS10AugerPreparedRates
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.auger_deposition.AugerDepositionLedger
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.auger_deposition.FS10AugerKernels
   :members:
   :show-inheritance:

chianti_tools.rt.charge_exchange
--------------------------------

.. automodule:: chianti_tools.rt.charge_exchange
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.charge_exchange.ChargeExchangeFits
   :members:
   :show-inheritance:

chianti_tools.rt.secondary
--------------------------

.. automodule:: chianti_tools.rt.secondary
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.secondary.secondary_energy_partition

chianti_tools.rt.coupled
------------------------

.. automodule:: chianti_tools.rt.coupled
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.coupled.PrimaryElectronBands
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.coupled.HighEnergySecondary
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.coupled.SecondaryDepositionTable
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.coupled.SecondaryFeedback
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.coupled.CoupledEquilibriumResult
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.coupled.primary_electron_thresholds

.. autofunction:: chianti_tools.rt.coupled.secondary_feedback

.. autofunction:: chianti_tools.rt.coupled.reaction_residual

.. autofunction:: chianti_tools.rt.coupled.solve_coupled_equilibrium

.. autofunction:: chianti_tools.rt.coupled.audit_auger_coverage

chianti_tools.rt.fs10
---------------------

.. automodule:: chianti_tools.rt.fs10
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.fs10.FS10Deposition
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.fs10.FS10PreparedRates
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.fs10.FS10PrimaryKernels
   :members:
   :show-inheritance:

chianti_tools.rt.cx_root
------------------------

.. automodule:: chianti_tools.rt.cx_root
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.cx_root.reduced_cx_equilibrium

chianti_tools.rt.cooling
------------------------

.. automodule:: chianti_tools.rt.cooling
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.cooling.IonCoolingRates
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.cooling.IonCoolingTable
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.cooling.GnatFerlandCooling
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.cooling.inventory_thermal_data

chianti_tools.rt.thermal
------------------------

.. automodule:: chianti_tools.rt.thermal
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.thermal.ThermalDiagnostics
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.thermal.fixed_temperature_diagnostics

chianti_tools.rt.compton
------------------------

.. automodule:: chianti_tools.rt.compton
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.compton.ComptonRadiation
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.compton.XstarComptonKernel
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.compton.ComptonRates
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.compton.ComptonThermalDiagnostics
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.compton.compton_rates

.. autofunction:: chianti_tools.rt.compton.compton_thermal_diagnostics

chianti_tools.rt.thermal_equilibrium
------------------------------------

.. automodule:: chianti_tools.rt.thermal_equilibrium
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.thermal_equilibrium.ThermalTrial
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.thermal_equilibrium.ThermalEquilibriumResult
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.thermal_equilibrium.solve_thermal_equilibrium

chianti_tools.rt.thermal_scan
-----------------------------

.. automodule:: chianti_tools.rt.thermal_scan
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.thermal_scan.ThermalRoot
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.thermal_scan.ThermalScanResult
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.thermal_scan.scan_thermal_equilibrium

chianti_tools.rt.chianti_cooling
--------------------------------

.. automodule:: chianti_tools.rt.chianti_cooling
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.chianti_cooling.ChiantiCoolingRates
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.chianti_cooling.ChiantiCoolingTable
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.chianti_cooling.ChiantiCooling
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.chianti_cooling.inventory_chianti_cooling

chianti_tools.rt.cooling_compat
-------------------------------

.. automodule:: chianti_tools.rt.cooling_compat
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.cooling_compat.CompatibleChiantiCoolingRates
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.cooling_compat.CompatibleChiantiCoolingTable
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.cooling_compat.CompatibleChiantiCooling
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.cooling_compat.prepare_bound_cooling_model

chianti_tools.rt.cooling_stationary
-----------------------------------

.. automodule:: chianti_tools.rt.cooling_stationary
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.cooling_stationary.MetastableCoolingModel
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.cooling_stationary.RobustChiantiCooling
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.cooling_stationary.stationary_level_populations

.. autofunction:: chianti_tools.rt.cooling_stationary.robust_level_cooling

chianti_tools.rt.cooling_table
------------------------------

.. automodule:: chianti_tools.rt.cooling_table
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.cooling_table.ModernCoolingNodes
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.cooling_table.assemble_modern_cooling_nodes

.. autofunction:: chianti_tools.rt.cooling_table.prepare_modern_cooling_nodes

chianti_tools.rt.cooling_interpolation
--------------------------------------

.. automodule:: chianti_tools.rt.cooling_interpolation
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.cooling_interpolation.ModernCoolingInterpolation
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.cooling_interpolation.merge_modern_cooling_nodes

.. autofunction:: chianti_tools.rt.cooling_interpolation.modern_cooling_guard_temperatures

.. autofunction:: chianti_tools.rt.cooling_interpolation.interpolate_modern_cooling_nodes

chianti_tools.rt.cooling_cache
------------------------------

.. automodule:: chianti_tools.rt.cooling_cache
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.cooling_cache.verify_modern_cooling_atomic_sources

.. autofunction:: chianti_tools.rt.cooling_cache.import_modern_cooling_evidence

.. autofunction:: chianti_tools.rt.cooling_cache.save_modern_cooling_cache

.. autofunction:: chianti_tools.rt.cooling_cache.load_modern_cooling_cache

chianti_tools.rt.cooling_evaluation
-----------------------------------

.. automodule:: chianti_tools.rt.cooling_evaluation
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.cooling_evaluation.ModernCoolingEvaluation
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.cooling_evaluation.evaluate_modern_cooling_table

chianti_tools.rt.cooling_native
-------------------------------

.. automodule:: chianti_tools.rt.cooling_native
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.cooling_native.native_modern_cooling_coefficients

chianti_tools.rt.cooling_total
------------------------------

.. automodule:: chianti_tools.rt.cooling_total
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.cooling_total.ModernCoolingTotal
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.cooling_total.PreparedModernCoolingTable
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.cooling_total.prepare_modern_cooling_total

.. autofunction:: chianti_tools.rt.cooling_total.evaluate_modern_cooling_total

chianti_tools.rt.observer_transfer
----------------------------------

.. automodule:: chianti_tools.rt.observer_transfer
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.observer_transfer.ObserverSources
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.observer_transfer.ObserverExtinction
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.observer_transfer.observer_ray

.. autofunction:: chianti_tools.rt.observer_transfer.observer_map

.. autofunction:: chianti_tools.rt.observer_transfer.bound_free_samples

.. autofunction:: chianti_tools.rt.observer_transfer.static_bb_samples

.. autofunction:: chianti_tools.rt.observer_transfer.intrinsic_observer_sources

chianti_tools.rt.observer_spectrum
----------------------------------

.. automodule:: chianti_tools.rt.observer_spectrum
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.observer_spectrum.SpectralSources
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.rt.observer_spectrum.SpectralExtinction
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.observer_spectrum.spectral_sources

.. autofunction:: chianti_tools.rt.observer_spectrum.bin_names

.. autofunction:: chianti_tools.rt.observer_spectrum.free_free_groups

.. autofunction:: chianti_tools.rt.observer_spectrum.refine_bb_grid

.. autofunction:: chianti_tools.rt.observer_spectrum.moving_bb_samples

.. autofunction:: chianti_tools.rt.observer_spectrum.spectral_observer_ray

.. autofunction:: chianti_tools.rt.observer_spectrum.spectral_observer_map

.. autofunction:: chianti_tools.rt.observer_spectrum.finite_window_ew

chianti_tools.rt.observer_products
----------------------------------

.. automodule:: chianti_tools.rt.observer_products
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.observer_products.grouped_moments

.. autofunction:: chianti_tools.rt.observer_products.line_ppv

.. autofunction:: chianti_tools.rt.observer_products.field_spectrum

.. autofunction:: chianti_tools.rt.observer_products.intrinsic_moment_maps

.. autofunction:: chianti_tools.rt.observer_products.conservative_rebin

.. autofunction:: chianti_tools.rt.observer_products.aperture_spectrum

.. autofunction:: chianti_tools.rt.observer_products.instrument_response

.. autofunction:: chianti_tools.rt.observer_products.orthographic_frame

.. autofunction:: chianti_tools.rt.observer_products.sampled_spectral_map

.. autofunction:: chianti_tools.rt.observer_products.angular_diagnostics

.. autofunction:: chianti_tools.rt.observer_products.axial_directions

chianti_tools.rt.diffuse_source
-------------------------------

.. automodule:: chianti_tools.rt.diffuse_source
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.rt.diffuse_source.AxialDiffuseOperator
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.rt.diffuse_source.bounded_diffuse_source

chianti_tools.synth.regions
---------------------------

.. automodule:: chianti_tools.synth.regions
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.regions.Region
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.regions.RegionSelection
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.regions.box

.. autofunction:: chianti_tools.synth.regions.sphere

.. autofunction:: chianti_tools.synth.regions.shell

.. autofunction:: chianti_tools.synth.regions.cylinder

.. autofunction:: chianti_tools.synth.regions.slab

.. autofunction:: chianti_tools.synth.regions.cone

.. autofunction:: chianti_tools.synth.regions.bicone

.. autofunction:: chianti_tools.synth.regions.select_region

chianti_tools.synth.leaf
------------------------

.. automodule:: chianti_tools.synth.leaf
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.leaf.validate_leaf_geometry

chianti_tools.synth.filters
---------------------------

.. automodule:: chianti_tools.synth.filters
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.filters.PhysicalFilter
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.filters.FilterSelection
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.filters.field_range

.. autofunction:: chianti_tools.synth.filters.filter_cells

.. autofunction:: chianti_tools.synth.filters.filter_plasma

chianti_tools.synth.phases
--------------------------

.. automodule:: chianti_tools.synth.phases
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.phases.SelectedEmission
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.phases.MultiphaseCIE
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.phases.phase_indices

.. autofunction:: chianti_tools.synth.phases.phase_filter

.. autofunction:: chianti_tools.synth.phases.audit_phases

chianti_tools.synth.multiline
-----------------------------

.. automodule:: chianti_tools.synth.multiline
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.multiline.LineSpec
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.multiline.MultiLineCIE
   :members:
   :show-inheritance:

chianti_tools.synth.multiline_store
-----------------------------------

.. automodule:: chianti_tools.synth.multiline_store
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.multiline_store.write_multiline_store

.. autofunction:: chianti_tools.synth.multiline_store.multiline_store_metadata

.. autofunction:: chianti_tools.synth.multiline_store.iter_multiline_store

.. autofunction:: chianti_tools.synth.multiline_store.iter_multiline_contribution

chianti_tools.synth.multiline_products
--------------------------------------

.. automodule:: chianti_tools.synth.multiline_products
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.multiline_products.MultiLineMaps
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.multiline_products.project_multiline

.. autofunction:: chianti_tools.synth.multiline_products.write_phase_audit_npz

.. autofunction:: chianti_tools.synth.multiline_products.write_multiline_maps_npz

chianti_tools.synth.native
--------------------------

.. automodule:: chianti_tools.synth.native
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.native.native_synth_status

chianti_tools.synth.plotting
----------------------------

.. automodule:: chianti_tools.synth.plotting
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.plotting.pretty_line_label

.. autofunction:: chianti_tools.synth.plotting.positive_peak

.. autofunction:: chianti_tools.synth.plotting.log_layer

.. autofunction:: chianti_tools.synth.plotting.masked_moments

.. autofunction:: chianti_tools.synth.plotting.save_publication

.. autofunction:: chianti_tools.synth.plotting.plot_ppv_arrays

chianti_tools.synth.kinematics
------------------------------

.. automodule:: chianti_tools.synth.kinematics
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.kinematics.PhaseKinematics
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.kinematics.phase_kinematics

.. autofunction:: chianti_tools.synth.kinematics.write_kinematics_npz

chianti_tools.synth.kinematics_plot
-----------------------------------

.. automodule:: chianti_tools.synth.kinematics_plot
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.kinematics_plot.plot_kinematics

chianti_tools.synth.model
-------------------------

.. automodule:: chianti_tools.synth.model
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.model.Composition
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.model.PlasmaState
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.model.plasma_state

chianti_tools.synth.emission
----------------------------

.. automodule:: chianti_tools.synth.emission
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.emission.LineEmission
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.emission.CIEModel
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.emission.cie_model

chianti_tools.synth.projection
------------------------------

.. automodule:: chianti_tools.synth.projection
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.projection.EmissionMap
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.projection.luminosity

.. autofunction:: chianti_tools.synth.projection.project

chianti_tools.synth.multiresolution
-----------------------------------

.. automodule:: chianti_tools.synth.multiresolution
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.multiresolution.MultiresolutionMap
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.multiresolution.project_amr

chianti_tools.synth.amr_spectra
-------------------------------

.. automodule:: chianti_tools.synth.amr_spectra
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.amr_spectra.AMRPPVCube
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.amr_spectra.load_amr_ppv

.. autofunction:: chianti_tools.synth.amr_spectra.ppv_amr

chianti_tools.synth.stream
--------------------------

.. automodule:: chianti_tools.synth.stream
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.stream.iter_cell_chunks

.. autofunction:: chianti_tools.synth.stream.iter_snapshot

.. autofunction:: chianti_tools.synth.stream.iter_emissivity

chianti_tools.synth.emission_store
----------------------------------

.. automodule:: chianti_tools.synth.emission_store
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.emission_store.write_emission_store

.. autofunction:: chianti_tools.synth.emission_store.emission_store_metadata

.. autofunction:: chianti_tools.synth.emission_store.iter_emission_store

.. autofunction:: chianti_tools.synth.emission_store.iter_selected_emission_store

chianti_tools.synth.spectra
---------------------------

.. automodule:: chianti_tools.synth.spectra
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.spectra.LineProfile
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.spectra.PositionVelocity
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.spectra.PPVCube
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.spectra.ppv

.. autofunction:: chianti_tools.synth.spectra.line_profile

.. autofunction:: chianti_tools.synth.spectra.pv

chianti_tools.synth.geometry
----------------------------

.. automodule:: chianti_tools.synth.geometry
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.geometry.ViewingGeometry
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.geometry.ViewedPPVCube
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.geometry.ChannelMap
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.geometry.MomentMaps
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.geometry.SlitPV
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.geometry.view_ppv

.. autofunction:: chianti_tools.synth.geometry.channel_map

.. autofunction:: chianti_tools.synth.geometry.moment_maps

.. autofunction:: chianti_tools.synth.geometry.slit_pv

chianti_tools.synth.instrument
------------------------------

.. automodule:: chianti_tools.synth.instrument
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.instrument.InstrumentObservation
   :members:
   :show-inheritance:

.. autoclass:: chianti_tools.synth.instrument.DetectorCounts
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.instrument.observe

.. autofunction:: chianti_tools.synth.instrument.detector_counts

chianti_tools.synth.outputs
---------------------------

.. automodule:: chianti_tools.synth.outputs
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.outputs.write_fits

.. autofunction:: chianti_tools.synth.outputs.read_fits_provenance

.. autofunction:: chianti_tools.synth.outputs.write_profile_fits

.. autofunction:: chianti_tools.synth.outputs.write_pv_fits

.. autofunction:: chianti_tools.synth.outputs.write_map_fits

.. autofunction:: chianti_tools.synth.outputs.write_channel_fits

.. autofunction:: chianti_tools.synth.outputs.write_emissivity_fits

chianti_tools.synth.readers
---------------------------

.. automodule:: chianti_tools.synth.readers
   :no-members:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.readers.read_snapshot

chianti_tools.synth.readers.blackholeweather
--------------------------------------------

.. automodule:: chianti_tools.synth.readers.blackholeweather
   :no-members:

Classes
~~~~~~~

.. autoclass:: chianti_tools.synth.readers.blackholeweather.BlackHoleWeatherCells
   :members:
   :show-inheritance:

Functions
~~~~~~~~~

.. autofunction:: chianti_tools.synth.readers.blackholeweather.blackholeweather_metadata

.. autofunction:: chianti_tools.synth.readers.blackholeweather.iter_blackholeweather

.. autofunction:: chianti_tools.synth.readers.blackholeweather.read_blackholeweather
