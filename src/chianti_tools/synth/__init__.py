"""Synthetic plasma emission and observation tools."""
from . import readers
from .readers import (read_snapshot, read_blackholeweather, iter_blackholeweather,
                      blackholeweather_metadata, BlackHoleWeatherCells, HydroCells, MeshInfo, CodeUnits)
from .model import Composition, PlasmaState, plasma_state
from .emission import CIEModel, LineEmission, cie_model
from .projection import EmissionMap, luminosity, project
from .spectra import PPVCube, PositionVelocity, LineProfile, ppv, pv, line_profile
from .geometry import ViewingGeometry, ViewedPPVCube, ChannelMap, MomentMaps, SlitPV, view_ppv, channel_map, moment_maps, slit_pv
from .instrument import InstrumentObservation, DetectorCounts, observe, detector_counts
from .outputs import read_fits_provenance, write_fits, write_pv_fits, write_map_fits, write_channel_fits, write_emissivity_fits, write_profile_fits
from .regions import Region, RegionSelection, box, sphere, shell, cylinder, cone, bicone, slab, select_region
from .filters import PhysicalFilter, FilterSelection, field_range, filter_cells, filter_plasma
from .leaf import validate_leaf_geometry
from .multiresolution import MultiresolutionMap, project_amr
from .stream import iter_snapshot, iter_cell_chunks, iter_emissivity
from .emission_store import write_emission_store, iter_emission_store, emission_store_metadata
from .amr_spectra import AMRPPVCube, ppv_amr, load_amr_ppv
from .phases import MultiphaseCIE, SelectedEmission, audit_phases, phase_indices, phase_filter
from .emission_store import iter_selected_emission_store
from .multiline import LineSpec, MultiLineCIE
from .multiline_store import (write_multiline_store, multiline_store_metadata,
                              iter_multiline_store, iter_multiline_contribution)
from .multiline_products import (MultiLineMaps, project_multiline,
                                 write_multiline_maps_npz, write_phase_audit_npz)

from .native import native_synth_status
from .kinematics import (BHW_PHASE_EDGES, PhaseKinematics, phase_kinematics,
                         write_kinematics_npz)

from .line_labels import LINE_DISPLAY_LABELS, format_line_label, format_line_text
