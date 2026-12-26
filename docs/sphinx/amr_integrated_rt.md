# Integrated frequency-dependent RT applications (v0.6.10)

The M12.10.8 workflow is the qualified **scoped** reference for post-processing
BlackHoleWeather (BHW) and Athena++ superwind outputs. It preserves hydrodynamic
temperature and does not evolve the snapshot. The ten-element bound-free
opacity is

$$
\kappa_\nu^{\rm bf}=\sum_{Z,q} n_{Z,q}\sigma_{Z,q}(\nu).
$$

Direct transfer with supported bound-bound extinction solves
$dI_\nu/ds=j_\nu-(\kappa_\nu^{\rm bf}+\kappa_\nu^{\rm bb})I_\nu$.
For constant coefficients on a segment, $I_{\rm out}=I_{\rm in}e^{-\tau}
+S_\nu(1-e^{-\tau})$, with $\tau=\kappa_\nu\Delta s$ and
$S_\nu=j_\nu/\kappa_\nu$ (the zero-opacity limit is
$I_{\rm in}+j_\nu\Delta s$).
The application uses direct-beam attenuation, not diffuse radiation transport.

## Prerequisites

Run from the **maintainer/reference source checkout**, not an installed wheel.
The strict benchmark drivers also require the compact frozen-reference receipts,
which are maintained separately from the public sdist; contact the author for them. Supply CHIANTI 11.0.2,
restored atomic data, MPI/mpi4py, NumPy, SciPy, h5py and Matplotlib. The
simulation snapshots and generated reference arrays are **not distributed**
with the package or GitHub repository; contact the author to obtain the
benchmark inputs and provenance information. The PG1211 SED is in
`examples/sed/pg1211_spectrum.dat`. Do not substitute a different snapshot
and call it an exact replay.

Build the consolidated C++17 native library:

```bash
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
```

## BlackHoleWeather: adaptive shielding and full-33 emission

The driver requires BHW prepared scientific inputs (from
`examples/bhw_uniform64/build_inputs.py`), frozen M12.10.1 Uniform64 and
Adaptive128 emission-reference directories, and the M12.10.4 ten-element
bound-free run. These are generated outputs, not bundled files. See
`docs/M12.10.8-workstation.md` and the earlier AMR milestone guides for
the staged procedure. Use the same inputs and shielding for every emission
mesh. A64 is the economical default; A128 is a sensitivity diagnostic.
No Uniform128 or full native emission run is required.

Python example (replace all external paths with the supplied data locations):

```python
from pathlib import Path
import subprocess
import sys

root = Path.cwd()
data = Path("/path/to/benchmark")
subprocess.run([
    sys.executable, "examples/run_bhw_rt.py",
    "--snapshot", str(data / "snapshot_high_turb_02080.rhdf"),
    "--inputs", str(data / "bhw-uniform64-full33-inputs"),
    "--uniform-reference", str(data / "m12_10_1-u64"),
    "--emission-reference", str(data / "m12_10_1-a128"),
    "--bound-free-run", str(data / "m12_10_4-ten-element"),
    "--chianti-root", str(root / "chianti"),
    "--atomic-root", str(root / "atomic"),
    "--library", str(root / "src/chianti_tools/cpp/libctrt.so"),
    "--ranks", "8", "--geometries", "a64", "u64", "a128",
    "--out-dir", str(root / "bhw-rt-new"),
], check=True)
```

The wrapper runs shared independently refined shielding (default at most
4096 leaves, levels 8/16/32), then the three requested emission products, and
one direct continuum/selected Voigt absorption run. Request only `a64` for
a smaller production comparison. Use fresh output paths. The direct render
driver also supports optional `--save-ppv`; compact PV, velocity moments,
profiles and maps are default. The 33-line emergent projections use
line-center bound-free attenuation, not self-consistent resonant
line radiative transfer. The separate direct spectra cover selected
O VII, O VIII and Fe XXVI transitions.

## Superwind: radial RT and emission

The qualified superwind driver accepts only the two explicitly pinned
snapshot pairs (`workstation` or `archive`). The workstation pair is
distinct from the uploaded archive pair; confirm both hashes and all
ancillary inputs before choosing. The run validates identities itself.

```python
from pathlib import Path
import subprocess
import sys

root = Path.cwd()
bench = Path("/path/to/superwind-1d-benchmark")
run = bench / "runs/production/nei_pie_rt"
subprocess.run([
    sys.executable, "examples/run_superwind_rt.py",
    "--pair", "workstation",
    "--prim", str(run / "superwind.prim.00020.athdf"),
    "--uov", str(run / "superwind.uov.00020.athdf"),
    "--input", str(bench / "inputs/nei_pie_rt.in"),
    "--abundance", str(bench / "atomic/abundances.dat"),
    "--sed", str(bench / "atomic/pie_rates/fixed_pie_sed_slice.spectrum1"),
    "--chianti-root", str(root / "chianti"),
    "--atomic-root", str(root / "atomic"),
    "--library", str(root / "src/chianti_tools/cpp/libctrt.so"),
    "--groups", "512", "--out-dir", str(root / "superwind-rt-new"),
], check=True)
```

The 32/64/128 runs are native inner-shell prefixes, not fixed-domain
resampling. They provide radial ionization, attenuation and emission
profiles, H/He/O fixed-temperature coupled PIE, archived ten-element
fixed-state opacity and matched RT1D parity. The archived NEI state is not
a requirement that equilibrium match time-dependent NEI.

## Scientific limits

The accepted BHW A64 and U64 luminosities agree to 0.511% in the shared-shield
comparison, but A128 [O III] luminosities are strongly resolution sensitive
(260--277 times U64), and Fe XXVI changes by about 21%. Full spatial
convergence is not established. Geometric coverage is not atomic support:
endpoint continuation, mixed Fe charge rates and other approximate
contributions remain explicitly tracked. Cold forbidden-line improvements
were fixture-qualified, not exercised in the BHW recovery dataset.
The prescribed source and direct-beam, fixed-temperature coupled shielding
are not a complete native-scale self-consistent PIE/CIE solution.
Diffuse radiation, full angular convergence, resonant scattering and
frequency redistribution are not qualified for these integrated applications.
