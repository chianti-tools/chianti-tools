# Bounded native direct observer integration

The opt-in `chianti_tools.rt.stream_observer_map` operator integrates a fixed
local emissivity and a fixed extinction field along exact Cartesian axial
observer paths. It accepts the existing `ObserverSources` and
`ObserverExtinction` types or direction-matched `SpectralSources` and
`SpectralExtinction`. Build the native C++17/OpenMP RT library before use.
The existing observer interfaces remain unchanged.

Within each pixel, transverse leaf faces subdivide the footprint into
rectangles; a midpoint ray has exact piecewise-constant leaf ordering
throughout its rectangle. Batched native path tracing and the formal
solution accumulate area-weighted directional powers. In each cell, with
total extinction depth `tau`, the boundary/local incoming intensity is
transmitted by `exp(-tau)` and the independent source is multiplied by
`-expm1(-tau)/tau` (unity at zero depth). BF, selected BB and scattering-out
removal are separately accounted; the latter is not thermal deposition.
No source component duplicates the incident continuum.

```python
from chianti_tools.rt import LeafIndex, stream_observer_map

result = stream_observer_map(
    LeafIndex(mesh), sources, extinction, h_edges_cm, v_edges_cm,
    axis=0, sign=1, library="path/to/libctrt.so",
    threads=2, ray_batch=32, max_bytes=128 * 1024**2,
    retain_maps=True,
)
```

The inputs above are constructed using the existing observer interfaces.
Returned known powers, strict support masks and mechanism-resolved ledgers
retain boundary and local source identities separately. For spectral
inputs the map axes are vertical pixel, horizontal pixel, boundary/local,
component and energy group. Pass this map to `line_ppv` or `field_spectrum`
as appropriate. Set `retain_maps=False` for a field-integrated ledger
without a spatial cube. The caller-owned mesh, Python index, source and
opacity fields remain in memory; the budget is an estimate of operator-owned
arrays/index and bounded native ray workspace, not a whole-process RSS limit.
An infeasible budget or unsupported input raises an error rather than
silently reducing coverage.

The native path is currently limited to exact axial direct transport.
It does not support a foreground screen, sampled oblique directions,
frequency redistribution, diffuse reinjection, thermal deposition
by scattering-out, or updates of ionic populations. Use established
observer interfaces for previously qualified foreground and oblique
diagnostics. Neither this operator nor a passing prescribed-grey scaling
test establishes full-native 3D radiative transfer.
