# Replot saved optically thin hybrid BHW results

These package-level display functions work after population, emissivity and
kinematic products have been computed. They are not a rerun or a complete
snapshot-to-PPV MPI workflow. Install the plotting/science dependencies,
including Matplotlib, before plotting.

## Selected-line profiles from saved bin powers

```python
from chianti_tools.rt.bhw_plotting import plot_velocity_profiles

plot_velocity_profiles(
    "m12_8k4-workstation/velocity_profiles.npz",
    "relabelled_profiles",
    lines=["OIII_5007", "HeII4686", "Halpha"],
    formats=("png", "pdf"),
)
```

The existing bin-integrated powers are displayed per velocity-bin width.
There is no finite-window renormalization or inclusion of approximate
unprofiled contributions. The raw line identifiers remain the file stems.

## Saved analytic PPV moments and coverage

```python
from chianti_tools.rt.bhw_plotting import plot_ppv_moments

plot_ppv_moments(
    "m12_8k5-workstation/Hbeta_x_moments.npz",
    "m12_8k5-cubes/Hbeta_x.npz",
    "relabelled_ppv/Hbeta_x",
    formats=("png", "pdf"),
)
```

Use matching original filenames for the moment and cube products from the
same run; the original private evidence receipts establish their provenance.
These are the analytic intensity, centroid, combined dispersion and kinematic
geometric coverage maps, not new moment calculations or full emergent RT.
No unknown contribution is inferred.

## Prepared hybrid emission maps

```python
from chianti_tools.rt.bhw_plotting import plot_hybrid_maps

# 'maps' must already contain the appropriate hybrid or sensitivity
# contribution, slice status, and coverage from bhw_hybrid_emission.maps().
plot_hybrid_maps(
    maps,
    "hot sensitivity HeII4686 RR (approximate sensitivity, not qualified coverage)",
    "erg cm^-3 s^-1",
    "relabelled_maps/hot_sensitivity_HeII4686_RR",
    formats=("png", "pdf"),
)
```

Keep strict and approximate contributions separate. Always pass the
appropriate qualification in the title. For existing private development
renderers, use `format_line_text` from `chianti_tools.synth` for figure
titles, without changing the numerical or frozen reference artifacts.
The new renderers do not regenerate historical figure bytes and refuse to
overwrite existing figure files.
