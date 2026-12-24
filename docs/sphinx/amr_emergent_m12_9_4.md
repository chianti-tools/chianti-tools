# M12.9.4 — Direct emergent spectra at fixed state

This observer-side reference consumes the accepted M12.9.3 `AMRPIEResult.fixed_state`
(or a supplied `FixedIonicState`) and qualified emissivities. Neither ionic
fractions nor hydrodynamic temperature is changed. Use a separately prepared
ionic-opacity grid if needed for optical, UV or X-ray observer frequencies.
The source-to-cell PIE illumination grid and observer energy grid need not
coincide. No previous scientific campaign was repeated.

## Formal solution and units

Each group carries integrated energy intensity, not intensity per eV.
Emission inputs are angle-integrated volume powers
(erg s^-1 cm^-3 per group or per line). Isotropic emission has
$j_g = \epsilon_g/(4\pi)$. For each ordered leaf segment:

$$
I_{g,\mathrm{out}}=I_{g,\mathrm{in}}e^{-\tau_g}
+\frac{\epsilon_g\Delta s}{4\pi}
\frac{1-e^{-\tau_g}}{\tau_g},\quad
\tau_g=\alpha_g\Delta s.
$$

The code uses expm1 and a stable small-optical-depth loss formula. At zero
opacity the factor is one; in the thick limit the source is $j_g/\alpha_g$.
Boundary background is a separate spectrum of intensity, not a point-source
luminosity spread over the image. For a pencil-beam point source use the
accepted M12.9.2 `direct_spectrum`, separately; avoid double counting its
luminosity when adding extended emission. Foreground pure absorption applies
after the in-medium transfer, separately to each component. For complete
groups, intrinsic plus incident equals outgoing plus internal and foreground
absorption. This is a directional energy-intensity ledger, not total absorbed
energy or photon deposition in the 3D gas.

`emergent_ray` returns component x energy arrays in erg s^-1 cm^-2 sr^-1.
`emergent_cube` integrates areas over exact axial subrays. It partitions each
sky pixel by intersecting leaf boundaries, retaining attenuation order and
the projected aperture/depth. The arrays are (component, vertical,
horizontal, energy) in erg s^-1 sr^-1, **not pixel-average intensity**.
Divide by pixel area for intensity and by actual group width for spectral
density. Component zero is boundary background; remaining components are
supplied in order. `observer_spectrum` sums the finite field:
$L_{\rm iso}=4\pi\,dL/d\Omega$,
$F=(dL/d\Omega)/D^2$, for distant observers without cosmological effects.
This is isotropic-equivalent power in that direction, not true total escaping
luminosity.

## Emissivity providers and support

- `GroupedEmission`: qualified per-leaf grouped power from continuum or
  other already computed microscopic processes. Exact energy grid required.
- `LineEmission`: integrated power, matched vacuum wavelength, xyz bulk
  velocity in km/s, and 1-D Gaussian dispersion in km/s (not FWHM or Doppler b).
  Supplies exact Gaussian bin energy fractions and lower/upper intrinsic
  finite-window tails. Positive velocity toward the observer blueshifts the
  energy. First-order nonrelativistic line scope is explicitly limited to
  |v|, sigma <= 0.01c; no relativistic transfer is claimed.
- `qualified_power_field`: accepts the existing BHW coefficient power/status
  arrays with verified stable IDs; only status 1 is complete. Status 4
  partial free-free power is conservatively excluded by the adapter, not
  relabeled complete. `free_free_emission` wraps the existing FreeFreeBands
  Gaunt quadrature with exact group edges and records the table checksum.
- CEL can be supplied directly from CollisionalGroup with actual matched
  wavelength and provenance; RR/ORL can be supplied from the accepted
  hydrogenic/SH95 or other qualified coefficient products. Free-bound and
  fluorescence use supplied qualified grouped/line powers; no new automatic
  free-bound spectrum or vacancy-rate/fluorescence solver is implemented.
  Missing processes must be declared by the caller; omitted components do not
  assert total physical spectral coverage.
- Opacity comes either from an explicit nonnegative `CellField` or the
  previously qualified `PreparedIonicOpacity` / `FixedIonicState` and optional
  `DopplerLine` transitions. The existing path-local transition density,
  supported-state and line-resolution checks are retained.

Unknown emission is not an opacity failure; background attenuation stays
available when all its opacities are known. Unknown opacity blocks inference
of the upstream contribution, but subsequent known emission remains a lower
bound for pure absorption. The strict outputs are NaN if any requested
component or opacity is missing; known contributions, missing lengths/volumes,
and support masks accompany them. Unknown foreground opacity likewise marks
the strict outgoing group unavailable. These are not artificial temperature
cuts or a reason to remove gray masks by imputing zero.

## Spectral and kinematic products

`velocity_products(cube,component,wavelength_A)` applies only to an isolated
line component; energy bins are reversed onto the recession velocity axis
$v=c(1-E/E_0)$. It produces an integrated line profile, two full-width PV
diagrams per actual spatial and velocity widths, moment 0, and moment 1/2
computed from velocity-bin centers over the archived finite group window.
No continuum subtraction or out-of-window renormalization. Moments of
unsupported or zero-intensity groups remain unavailable as appropriate.
The old optically thin analytic moments remain the reference for untruncated
thermal profiles. `equivalent_width_eV` requires a specified positive
continuum and returns positive absorption / negative emission EW.

`energy_response` wraps the accepted Gaussian bin-overlap matrix, propagating
support through nonzero response weights and recording escaped tails.
It redistributes **energy**, not photon counts; an effective-area/detector
response and exact emitted photon-number group moments are not part of this
candidate. For broad spectral groups with sharp absorption/emissivity structure,
refine the energy grid; the grouped transfer uses the accepted opacity
quadrature, not intra-group line-profile redistribution.

## Initial usage

```python
from chianti_tools.rt import (LeafIndex, CellField, LineEmission,
                              emergent_cube, observer_spectrum)
# mesh, pie_result, observer_opacity, line_power, velocity, sigma are
# supplied by the caller from the accepted geometry/PIE/emissivity workflow.
line = LineEmission("OIII_5007", matched_vacuum_A,
                    CellField(mesh, line_power, line_supported),
                    velocity, sigma, line_provenance)
cube = emergent_cube(LeafIndex(mesh), observer_opacity.grid,
                     horizontal_edges_cm, vertical_edges_cm,
                     axis=0, sign=1, emissions=[line],
                     state=pie_result.fixed_state, prepared=observer_opacity)
spectrum = observer_spectrum(cube, distance_cm=distance_cm)
```

## Qualification and limitations

Run `qualification/amr/qualify_m12_9_4.py --library LIB --chianti-root CHIANTI
--out-dir NEW_DIRECTORY`. The new 23 tests exercise slab transfer, an
independent optically thin BHW profile reference, native/uniform/adaptive
aperture volume conservation, finite velocity windows, line/continuum opacity
parity, unsupported masks, component ordering, foreground, response and flux.
The qualification produces an NPZ cube, spectra CSV/NPZ, PV/moments and
PNG/PDF plots, hashes and JSON report. Actual database CEL and free-free smoke
is requested by supplying `--chianti-root`; not run in local sandbox.

This is a bounded serial **axial observer reference**, not a production
arbitrary-inclination 20-million-cell AMR renderer. Single arbitrary pencil
rays are supported, but non-axial area quadrature, spatially distributed
observer rays, ray-cache performance, global volume-conservative diffuse
coupling, thermal coupling, polarization, scattering, natural damping,
radiation forces and exact detector spectroscopy remain open. The default
memory and subray limits fail explicitly instead of coarsening or masking.
M12.9.5–7 remain planned. No new atomic-data files or changes to the
M12.8 accepted science baseline.
