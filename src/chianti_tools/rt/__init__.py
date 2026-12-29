"""M12 radiation-source and standalone radiation/plasma interfaces and atomic-data audit.

Local plasma models, qualified radial RT, and scoped Cartesian AMR geometry fixtures.
"""
from .state import IonLayout, PlasmaState, RadiationField, charge_from_bound_electrons, bound_electrons_from_charge
from .native import native_rt_status, electron_density
from .atomic import audit_atomic_coverage

__all__ = ['IonLayout','PlasmaState','RadiationField','charge_from_bound_electrons',
           'bound_electrons_from_charge','native_rt_status','electron_density','audit_atomic_coverage']

from .sed import SED, SEDHistory
from .energy import EnergyGrid, GroupedSED
from .sources import PointSource
__all__ += ['SED','SEDHistory','EnergyGrid','GroupedSED','PointSource']
from .spectral import PhotoCrossSections, SpectralKernels
__all__ += ['PhotoCrossSections','SpectralKernels']
from .chianti_rates import inventory_chianti_rates, restore_chianti_rates
__all__ += ['inventory_chianti_rates','restore_chianti_rates']
from .equilibrium import EquilibriumResult, solve_equilibrium, equilibrium_from_radiation
__all__ += ['EquilibriumResult','solve_equilibrium','equilibrium_from_radiation']
from .electron_rates import ElectronRateTable, ChiantiElectronRates
__all__ += ['ElectronRateTable','ChiantiElectronRates']
from .auger import AugerProbabilities, AugerRecord, PhotoTransitionKernels
__all__ += ['AugerProbabilities','AugerRecord','PhotoTransitionKernels']
from .charge_exchange import ChargeExchangeFits
from .secondary import secondary_energy_partition
__all__ += ['ChargeExchangeFits','secondary_energy_partition']
from .legacy_rates import LegacyElectronRates
__all__ += ['LegacyElectronRates']
from .coupled import (PrimaryElectronBands, primary_electron_thresholds,
                      HighEnergySecondary, SecondaryDepositionTable,
                      SecondaryFeedback, secondary_feedback, CoupledEquilibriumResult,
                      solve_coupled_equilibrium, audit_auger_coverage)
__all__ += ['PrimaryElectronBands','primary_electron_thresholds','HighEnergySecondary',
            'SecondaryDepositionTable','SecondaryFeedback','secondary_feedback',
            'CoupledEquilibriumResult','solve_coupled_equilibrium','audit_auger_coverage']

from .fs10 import FS10Deposition, FS10PrimaryKernels
__all__ += ["FS10Deposition", "FS10PrimaryKernels"]

from .fluorescence import FluorescenceRecord, FluorescenceYields
__all__ += ['FluorescenceRecord', 'FluorescenceYields']

from .relaxation import IonizationPotentials, VacancyEnergy, RelaxationEnergyKernels, RelaxationEnergyRates
__all__ += ['IonizationPotentials','VacancyEnergy','RelaxationEnergyKernels','RelaxationEnergyRates']

from .auger_energy import AugerEnergyChoice, AugerEnergyKernels, AugerEnergyRates
__all__ += ['AugerEnergyChoice','AugerEnergyKernels','AugerEnergyRates']

from .auger_deposition import FS10AugerKernels, FS10AugerPreparedRates, AugerDepositionLedger
__all__ += ["FS10AugerKernels", "FS10AugerPreparedRates", "AugerDepositionLedger"]

from .fluorescence_lines import FluorescenceLineKernels, FluorescenceLineRates, FluorescenceSpectrum
__all__ += ['FluorescenceLineKernels','FluorescenceLineRates','FluorescenceSpectrum']

from .cooling import GnatFerlandCooling, IonCoolingTable, IonCoolingRates, inventory_thermal_data
__all__ += ['GnatFerlandCooling','IonCoolingTable','IonCoolingRates','inventory_thermal_data']

from .thermal import ThermalDiagnostics, fixed_temperature_diagnostics
__all__ += ['ThermalDiagnostics', 'fixed_temperature_diagnostics']

from .compton import (ComptonRadiation, XstarComptonKernel, ComptonRates, compton_rates,
                      ComptonThermalDiagnostics, compton_thermal_diagnostics)
__all__ += ['ComptonRadiation','XstarComptonKernel','ComptonRates','compton_rates',
            'ComptonThermalDiagnostics','compton_thermal_diagnostics']
from .thermal_equilibrium import ThermalTrial, ThermalEquilibriumResult, solve_thermal_equilibrium
__all__ += ['ThermalTrial', 'ThermalEquilibriumResult', 'solve_thermal_equilibrium']
from .thermal_scan import ThermalRoot, ThermalScanResult, scan_thermal_equilibrium
__all__ += ['ThermalRoot','ThermalScanResult','scan_thermal_equilibrium']

from .chianti_cooling import ChiantiCooling, ChiantiCoolingTable, ChiantiCoolingRates, inventory_chianti_cooling
__all__ += ['ChiantiCooling','ChiantiCoolingTable','ChiantiCoolingRates','inventory_chianti_cooling']
from .cooling_compat import (CompatibleChiantiCooling, CompatibleChiantiCoolingTable,
                             CompatibleChiantiCoolingRates, prepare_bound_cooling_model)
__all__ += ['CompatibleChiantiCooling','CompatibleChiantiCoolingTable',
            'CompatibleChiantiCoolingRates','prepare_bound_cooling_model']

from .cooling_stationary import (stationary_level_populations, robust_level_cooling,
                                MetastableCoolingModel, RobustChiantiCooling)
__all__ += ['stationary_level_populations','robust_level_cooling','MetastableCoolingModel','RobustChiantiCooling']

from .thermal_losses import (RecombinationThermalLosses, RecombinationThermalCoefficients,
    rr_kinetic_moment, dr_kinetic_moment, free_free_coefficients,
    charge_exchange_energy_rates, ChargeExchangeEnergyRates, modern_thermal_losses, ModernThermalLossRates)
__all__ += ['RecombinationThermalLosses','RecombinationThermalCoefficients','rr_kinetic_moment',
    'dr_kinetic_moment','free_free_coefficients','charge_exchange_energy_rates','ChargeExchangeEnergyRates',
    'modern_thermal_losses','ModernThermalLossRates']
from .continuum_losses import ChiantiContinuumLosses
__all__ += ['ChiantiContinuumLosses']

from .cold_cooling import (ColdAtomicCooling, ColdCoolingNodes, ColdThermalDiagnostic,
                           cold_thermal_losses, COLD_NODES)
__all__ += ['ColdAtomicCooling','ColdCoolingNodes','ColdThermalDiagnostic','cold_thermal_losses','COLD_NODES']

from .cooling_comparison import compare_cooling, read_superwind_abundance, superwind_cie_fractions
__all__ += ['compare_cooling','read_superwind_abundance','superwind_cie_fractions']

from .pie_cooling_comparison import prescribed_pie_field, compare_pie_cooling
__all__ += ['prescribed_pie_field','compare_pie_cooling']

from .superwind_state import SuperwindState, read_superwind_state, reconstruct_superwind_state
__all__ += ['SuperwindState','read_superwind_state','reconstruct_superwind_state']

from .superwind_cooling import (radial_temperature_selection, integrate_radial_power,
    historical_radial_cooling, compare_superwind_cooling)
__all__ += ['radial_temperature_selection','integrate_radial_power','historical_radial_cooling','compare_superwind_cooling']

from .cooling_table import ModernCoolingNodes, prepare_modern_cooling_nodes, assemble_modern_cooling_nodes
__all__ += ['ModernCoolingNodes', 'prepare_modern_cooling_nodes', 'assemble_modern_cooling_nodes']

from .cooling_interpolation import (ModernCoolingInterpolation,
    interpolate_modern_cooling_nodes, modern_cooling_guard_temperatures, merge_modern_cooling_nodes)
__all__ += ['ModernCoolingInterpolation', 'interpolate_modern_cooling_nodes',
            'modern_cooling_guard_temperatures', 'merge_modern_cooling_nodes']

from .cooling_cache import (import_modern_cooling_evidence, save_modern_cooling_cache,
    load_modern_cooling_cache, verify_modern_cooling_atomic_sources)
__all__ += ['import_modern_cooling_evidence', 'save_modern_cooling_cache',
            'load_modern_cooling_cache', 'verify_modern_cooling_atomic_sources']

from .cooling_evaluation import ModernCoolingEvaluation, evaluate_modern_cooling_table
__all__ += ['ModernCoolingEvaluation', 'evaluate_modern_cooling_table']

from .cooling_native import native_modern_cooling_coefficients
__all__ += ["native_modern_cooling_coefficients"]

from .cooling_total import (ModernCoolingTotal, PreparedModernCoolingTable,
    prepare_modern_cooling_total, evaluate_modern_cooling_total)
__all__ += ['ModernCoolingTotal','PreparedModernCoolingTable',
            'prepare_modern_cooling_total','evaluate_modern_cooling_total']

# Optional external atomic data (not a prerequisite for importing RT).
from ..cloudy_data import download_cloudy_data, get_cloudy_root, set_cloudy_root, cloudy_data_path, verify_cloudy_data
__all__ += ["download_cloudy_data", "get_cloudy_root", "set_cloudy_root", "cloudy_data_path", "verify_cloudy_data"]

# M12.9.1 geometry and fixed-coefficient analytic fixtures (no physical 3D spectral solver).
from .amr_geometry import LeafMesh, LeafIndex, OverlapReceipt, select_volume, projected_volume, overlap_receipt
from .amr_rays import Ray, RayPath, trace_ray
from .amr_transfer import CellField, ColumnLedger, TransferLedger, integrate_column, formal_transfer
__all__ += ["LeafMesh","LeafIndex","OverlapReceipt","select_volume","projected_volume","overlap_receipt",
            "Ray","RayPath","trace_ray","CellField","ColumnLedger","TransferLedger","integrate_column","formal_transfer"]

# M12.9.2 direct fixed-state spectral absorption.
from .amr_spectral import (FixedIonicState, AbsorptionTransition, DopplerLine,
    DirectSpectrum, direct_spectrum, source_to_target)
__all__ += ["FixedIonicState","AbsorptionTransition","DopplerLine",
            "DirectSpectrum","direct_spectrum","source_to_target"]

# M12.9.3 direct center-ray coupled PIE, with optional MPI communicator.
from .amr_pie import AMRPIEResult, PIEIteration, PIEConvergenceError, solve_amr_pie
__all__ += ["AMRPIEResult","PIEIteration","PIEConvergenceError","solve_amr_pie"]
from .amr_pie import AngularEscape, audit_angular_escape
__all__ += ["AngularEscape","audit_angular_escape"]

from .amr_emergent import GroupedEmission, LineEmission, emergent_ray, emergent_cube, velocity_products, equivalent_width_eV
__all__ += ['GroupedEmission','LineEmission','emergent_ray','emergent_cube','velocity_products','equivalent_width_eV']
from .amr_emergent import qualified_power_field, free_free_emission
__all__ += ['qualified_power_field','free_free_emission']
from .amr_emergent import observer_spectrum, energy_response
__all__ += ['observer_spectrum','energy_response']

from .amr_scattering import (VoigtLine, AdvancedOpacity, prepare_advanced_opacity,
    direct_beam_force, angular_quadrature, solve_scattering_slab)
__all__ += ['VoigtLine','AdvancedOpacity','prepare_advanced_opacity','direct_beam_force',
    'angular_quadrature','solve_scattering_slab']

# M12.12.1 intrinsic (not observer-transferred) direct source terms.
from .local_emission import LocalState, line_ledger, evaluate_lines, continuum_ledger
__all__ += ["LocalState","line_ledger","evaluate_lines","continuum_ledger"]

from ..supplemental_data import (download_hydrogenic_data, download_heliumlike_data, get_hydrogenic_root, get_heliumlike_root, set_hydrogenic_root, set_heliumlike_root, hydrogenic_data_path, heliumlike_data_path)
__all__ += ["download_hydrogenic_data", "download_heliumlike_data", "get_hydrogenic_root", "get_heliumlike_root", "set_hydrogenic_root", "set_heliumlike_root", "hydrogenic_data_path", "heliumlike_data_path"]

# Scoped M12.12.2 direct, mechanism-resolved observer integration.
from .observer_transfer import (ObserverSources, ObserverExtinction, observer_ray,
    observer_map, bound_free_samples, static_bb_samples)
__all__ += ["ObserverSources", "ObserverExtinction", "observer_ray", "observer_map",
            "bound_free_samples", "static_bb_samples"]
from .observer_transfer import intrinsic_observer_sources
__all__ += ["intrinsic_observer_sources"]

# M12.12.3 common-path direct moving spectra.
from .observer_spectrum import (SpectralSources, SpectralExtinction, spectral_sources, bin_names, free_free_groups,
    refine_bb_grid, moving_bb_samples, spectral_observer_ray, spectral_observer_map, finite_window_ew)
__all__ += ["SpectralSources","SpectralExtinction","spectral_sources","bin_names","free_free_groups","refine_bb_grid",
            "moving_bb_samples","spectral_observer_ray","spectral_observer_map","finite_window_ew"]

# M12.12.4 directional PPV/PV products and conservative idealized response.
from .observer_products import (line_ppv, grouped_moments, field_spectrum, intrinsic_moment_maps,
    conservative_rebin, aperture_spectrum, instrument_response, orthographic_frame,
    sampled_spectral_map, angular_diagnostics, axial_directions)
__all__ += ["line_ppv","grouped_moments","field_spectrum","intrinsic_moment_maps","conservative_rebin",
            "aperture_spectrum","instrument_response","orthographic_frame","sampled_spectral_map",
            "angular_diagnostics","axial_directions"]

# M12.12.5: opt-in bounded manufactured diffuse source operator.
from .diffuse_source import AxialDiffuseOperator, bounded_diffuse_source
__all__ += ["AxialDiffuseOperator","bounded_diffuse_source"]

# M12.12.6 opt-in streamed direct axial observer.
from .observer_stream import stream_observer_map
__all__ += ["stream_observer_map"]

# M12.13.1 opt-in coherent bound-level absorption.
from .absorber_levels import (AbsorberLevels, AbsorberTransition, solve_absorber_network,
    build_absorber_lines, chianti_absorber_model, chianti_absorber_levels, absorber_profile)
__all__ += ["AbsorberLevels","AbsorberTransition","solve_absorber_network",
    "build_absorber_lines","chianti_absorber_model","chianti_absorber_levels","absorber_profile"]

# M12.13.2: bounded static Thomson angular transfer.
from .electron_scattering import electron_scattering_slab, electron_angular_convergence
__all__ += ["electron_scattering_slab","electron_angular_convergence"]

# M12.13.3: isolated static resonant photon redistribution.
from .resonant_scattering import resonance_profile_kernel, resonant_scattering_slab
__all__ += ["resonance_profile_kernel","resonant_scattering_slab"]

# M12.13.4: explicit noncoherent photon/energy ledgers and one-way PIE diagnostics.
from .frequency_redistribution import (RedistributionKernel,frequency_redistribution_slab,
    redistribution_radiation_field,assess_redistribution_pie)
__all__ += ["RedistributionKernel","frequency_redistribution_slab",
    "redistribution_radiation_field","assess_redistribution_pie"]

# M12.13.5: static slab energy moments and process-resolved force diagnostics.
from .radiation_force import electron_slab_force, resonance_slab_force, redistribution_slab_force
__all__ += ["electron_slab_force", "resonance_slab_force", "redistribution_slab_force"]

# M12.13.6 independent static slab batches, compact authenticated restart receipts.
from .slab_batch import SlabColumn, run_slab_columns
__all__ += ["SlabColumn", "run_slab_columns"]
