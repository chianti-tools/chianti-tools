# chianti-tools synth reader integration preview

Integrated in v0.4.0 candidate from the supplied v0.3.137 source. No existing atomic science is modified. This candidate does not implement cie_model. The synth extra declares yt and h5py as optional dependencies.

## Provenance
- Athena++: supplied athenapp.tar.gz, superwind3d/plot_athena_superwind_cartesian3d_radial.py (yt, native primitive fields).
- AthenaK: supplied athernak.tar.gz, plot_athenak_superwind_cartesian3d_radial.py (LegacyVTKReader, structured grid geometry and x-fastest ordering). The parser is extracted from that source; the public adapter rejects mismatched cell counts instead of trimming them.
- AthenaPK: supplied athenapk.tar.gz, superwind/plot_athenapk_superwind_cartesian3d_radial_anim.py (yt with unit overrides and native field discovery). The PHDF adapter uses the primitive names from the supplied XDMF metadata.

## Usage
```python
from chianti_tools import synth
from chianti_tools.synth.readers import CodeUnits

cells = synth.read_snapshot("superwind.out1.00020.athdf")
# or superwind_cart3d.hydro_w.00020.vtk
# or parthenon.vars.final.phdf
# defaults are pc, Myr, Msun for these examples.
# Use CodeUnits(length_cm=..., time_s=..., mass_g=...) for other models.

# Example composition convention, not a self-consistent CIE calculation:
inputs = cells.model_inputs(hydrogen_mass_fraction=0.76,
                            electron_per_hydrogen=1.2)
# Future: synth.cie_model(**inputs, lines=["O VIII 18.97"])
```

All fields are aligned flat cell arrays (no radial averaging). Coordinates and widths in cm, cell volumes in cm³, velocities in cm/s, density in g/cm³, pressure in erg/cm³, T in K, time in Myr. VTK coordinates are in x-fastest order. HDF5 mesh blocks are selected by yt's all_data; native HDF5 execution and AMR conservation remain to be qualified. No automatic Cartesian reshaping or resampling is performed. Cartesian 3D only. Temperature uses the supplied fixed mean molecular weight (default 0.61); electron density and hydrogen density require explicit composition conventions. A self-consistent CIE electron density will be part of the model milestone; the example ratio is appropriate only as an approximation for highly ionized gas. Primitive fields required for HDF5; conserved-only and MHD energy reconstruction intentionally deferred.

## Qualification
- 4 standard-library unit tests PASS: VTK fixture, two mocked yt adapters, unsupported format.
- Real AthenaK final snapshot: 2,097,152 cells, 0.1 Myr; temperature 10005.59 to 3627235.71 K; volume 125000 pc³.
- Against extracted historical AthenaK script: maximum relative density difference 4.78e-10, velocity-x 1.59e-10, temperature 5.59e-4 (different hydrogen/proton mass constants in old scripts; unified MH here). Not a science freeze.
- Athena++ and AthenaPK source field layouts confirmed by XDMF. Actual yt/HDF5 read pending because yt and h5py are absent in the execution environment.
- No full emissivity qualification: the original atomic-data solver is unchanged and synth.cie_model has not yet been implemented.

## M11.2 native mesh extensions (v0.5.1)
- Athena++ and AthenaPK retain yt 4.4.4 geometric indices and Levels;
  local x-fastest IDs are computed from native block geometry. The
  actual-format synthetic fixtures exercise independent raw arrays.
- AthenaK binary v1.1 structure checked against the upstream
  [binary writer](https://github.com/IAS-Astrophysics/athenak/blob/main/src/outputs/binary.cpp)
  and [bin_convert.py](https://github.com/IAS-Astrophysics/athenak/blob/main/vis/python/bin_convert.py).
  The new adapter implements the full active meshblock subset of that
  format; the upstream helper is not bundled, and no dense conversion
  path was copied. Independent comparison to the upstream helper on
  a synthetic binary fixture is recorded in evidence_m11_2.
- Original user-supplied athenapp.tar.gz, athernak.tar.gz and
  athenapk.tar.gz were recovered for the real uniform superwind
  qualification. Simulation data are not included in the release.
