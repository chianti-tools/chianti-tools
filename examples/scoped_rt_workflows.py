#!/usr/bin/env python3
"""Manufactured, data-free documentation examples; not a physical campaign."""
import argparse
import json
from pathlib import Path

import numpy as np

from chianti_tools.rt.state import IonLayout, PlasmaState
from chianti_tools.rt.equilibrium import solve_equilibrium
from chianti_tools.rt.radial_transport import SphericalShellGrid, transport_photons
from chianti_tools.rt.amr_geometry import LeafMesh, LeafIndex
from chianti_tools.rt.amr_rays import Ray, trace_ray
from chianti_tools.rt.amr_transfer import CellField, formal_transfer


def run(library, out):
    out.mkdir(parents=True, exist_ok=True)
    layout = IonLayout((1,))
    # Supplied illustrative rates (not CHIANTI coefficients).
    C, alpha, G, n = 1e-12, 2e-12, 1e-10, 100.
    def equilibrium(g):
        return solve_equilibrium(
            layout, [1e4], [n], [1.], [C, 0], [0, alpha],
            photoionization_s=[g, 0], threads=1, library=library)
    cie, pie = equilibrium(0.), equilibrium(G)
    x_cie, x_pie = (float(r.state.fractions[0, 1]) for r in (cie, pie))
    reference_pie = (n*C-G + np.sqrt((n*C-G)**2+4*n*(C+alpha)*G))/(2*n*(C+alpha))
    np.testing.assert_allclose([x_cie, x_pie], [C/(C+alpha), reference_pie], rtol=1e-9)
    for result in (cie, pie):
        np.testing.assert_allclose(result.state.fractions.sum(axis=1), 1., atol=1e-10)
        np.testing.assert_allclose(result.electron_density_cm3, n*result.state.fractions[:, 1], rtol=1e-9)
    prescribed = PlasmaState(layout, [1e4], [n], [1.], [[.8, .2]])
    x_nei = float(prescribed.fractions[0, 1])  # No solve or time integration.

    # Two supplied opacity groups; fixed-state outward 1D spherical transport.
    faces = np.linspace(1e18, 2e18, 9)
    grid = SphericalShellGrid(faces)
    k = np.array([1e-18, 1e-19])
    inc = np.array([1e40, 2e40])
    radial = transport_photons(grid, np.tile(k, (8, 1)), inc)
    transmission = radial.face_photon_rate_s / inc
    np.testing.assert_allclose(transmission, np.exp(-(faces-faces[0])[:, None]*k), rtol=1e-13)
    np.testing.assert_allclose(radial.group_relative_closure, 0, atol=2e-12)

    # Direct, fixed-state ray through a 3D Cartesian mesh.
    mesh = LeafMesh.uniform([0, 0, 0], [1e18]*3, [2, 2, 2])
    path = trace_ray(LeafIndex(mesh), Ray([-1e17, 2.5e17, 2.5e17], [1, 0, 0], 1.2e18))
    field = CellField(mesh, np.tile(k, (mesh.nleaf, 1)))
    direct = formal_transfer(path, field, [1., 1.])
    assert np.all(direct.complete)
    np.testing.assert_allclose(direct.outgoing, np.exp(-1e18*k), rtol=1e-13)
    np.testing.assert_allclose(direct.closure_error, 0, atol=2e-12)

    report = dict(status="PASS_MANUFACTURED_DOCUMENTATION_EXAMPLES", physical_campaign=False,
                  ionized_fraction=dict(CIE=x_cie, PIE=x_pie, prescribed_NEI=x_nei),
                  electron_density_cm3=[float(r.electron_density_cm3[0]) for r in (cie, pie)],
                  radial_escape_fraction=transmission[-1].tolist(),
                  radial_relative_closure=radial.group_relative_closure.tolist(),
                  direct_outgoing=direct.outgoing.tolist(), direct_closure=direct.closure_error.tolist())
    (out/"report.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42, "ps.fonttype": 42})
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.1), constrained_layout=True)
    ax[0].bar(["CIE", "PIE", "NEI*"], [x_cie, x_pie, x_nei], color=["#4477AA", "#228833", "#AA3377"])
    ax[0].set(ylabel="Ionized H fraction", ylim=(0, 1), title="Supplied rates / state")
    for j, style in enumerate(("-", "--")):
        ax[1].plot((faces-faces[0])/1e18, transmission[:, j], style, lw=2, label=f"Group {j+1}")
    ax[1].set(xlabel=r"Depth ($10^{18}$ cm)", ylabel="Photon transmission", title="1D radial direct")
    ax[1].legend(frameon=False)
    ax[2].bar(["Group 1", "Group 2"], direct.outgoing, color=["#4477AA", "#228833"])
    ax[2].set(ylabel="Outgoing / incident", ylim=(0, 1), title="3D direct ray")
    fig.suptitle("Manufactured examples (NEI* prescribed; no physical data)")
    for ext in ("eps", "pdf", "png"):
        fig.savefig(out/f"m12153-scoped-example.{ext}", dpi=180)
    plt.close(fig)
    print(report["status"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--library", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    run(args.library.resolve(), args.out_dir)
