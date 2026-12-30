"""Generate the Sphinx public API reference from ``src/chianti_tools``.

The generated page deliberately groups public objects by module.  This avoids a
single long alphabetical list and keeps the HTML API reference organized under
headings such as ``chianti_tools.cel`` and ``chianti_tools.rc``.
"""

from __future__ import annotations

import ast
from pathlib import Path

MODULE_ORDER = [
    "chianti_tools",
    "chianti_tools.supplemental_data",
    "chianti_tools.cel",
    "chianti_tools.rc",
    "chianti_tools.cloudy_data",
    "chianti_tools.ext",
    "chianti_tools.cie",
    "chianti_tools.diagnostics",
    "chianti_tools.icf",
    "chianti_tools.xray",
    "chianti_tools.io",
    "chianti_tools.atom",
    "chianti_tools.solver",
    "chianti_tools.emissivity",
    "chianti_tools.convert",
    "chianti_tools.rt.sed",
    "chianti_tools.rt.energy",
    "chianti_tools.rt.sources",
    "chianti_tools.rt.state",
    "chianti_tools.rt.atomic",
    "chianti_tools.rt.native",
    "chianti_tools.rt.spectral",
    "chianti_tools.rt.chianti_rates",
    "chianti_tools.rt.electron_rates",
    "chianti_tools.rt.legacy_rates",
    "chianti_tools.rt.equilibrium",
    "chianti_tools.rt.auger",
    "chianti_tools.rt.fluorescence",
    "chianti_tools.rt.fluorescence_lines",
    "chianti_tools.rt.relaxation",
    "chianti_tools.rt.auger_energy",
    "chianti_tools.rt.auger_deposition",
    "chianti_tools.rt.charge_exchange",
    "chianti_tools.rt.secondary",
    "chianti_tools.rt.coupled",
    "chianti_tools.rt.fs10",
    "chianti_tools.rt.cx_root",
    "chianti_tools.rt.cooling",
    "chianti_tools.rt.thermal",
    "chianti_tools.rt.compton",
    "chianti_tools.rt.thermal_equilibrium",
    "chianti_tools.rt.thermal_scan",
    "chianti_tools.rt.chianti_cooling",
    "chianti_tools.rt.cooling_compat",
    "chianti_tools.rt.cooling_stationary",
    "chianti_tools.rt.cooling_table",
    "chianti_tools.rt.cooling_interpolation",
    "chianti_tools.rt.cooling_cache",
    "chianti_tools.rt.cooling_evaluation",
    "chianti_tools.rt.cooling_native",
    "chianti_tools.rt.cooling_total",
    "chianti_tools.rt.observer_transfer",
    "chianti_tools.rt.observer_spectrum",
    "chianti_tools.rt.observer_products",
    "chianti_tools.rt.diffuse_source",

    "chianti_tools.synth.regions",
    "chianti_tools.synth.leaf",
    "chianti_tools.synth.filters",
    "chianti_tools.synth.phases",
    "chianti_tools.synth.multiline",
    "chianti_tools.synth.multiline_store",
    "chianti_tools.synth.multiline_products",
    "chianti_tools.synth.native",
    "chianti_tools.synth.plotting",
    "chianti_tools.synth.kinematics",
    "chianti_tools.synth.kinematics_plot",
    "chianti_tools.synth.model",
    "chianti_tools.synth.emission",
    "chianti_tools.synth.projection",
    "chianti_tools.synth.multiresolution",
    "chianti_tools.synth.amr_spectra",
    "chianti_tools.synth.stream",
    "chianti_tools.synth.emission_store",
    "chianti_tools.synth.spectra",
    "chianti_tools.synth.geometry",
    "chianti_tools.synth.instrument",
    "chianti_tools.synth.outputs",
    "chianti_tools.synth.readers",
    "chianti_tools.synth.readers.blackholeweather",
]


def _underline(text: str, marker: str = "=") -> str:
    return marker * len(text)


def _module_path(src_root: Path, module: str) -> Path:
    if module == "chianti_tools":
        return src_root / "chianti_tools" / "__init__.py"
    rel = src_root.joinpath(*module.split("."))
    if rel.is_dir():
        return rel / "__init__.py"
    return rel.with_suffix(".py")


def _public_defs(path: Path) -> tuple[list[str], list[str]]:
    """Return public class/function names defined directly in a Python file."""
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    classes: list[str] = []
    functions: list[str] = []
    seen_classes: set[str] = set()
    seen_functions: set[str] = set()
    for node in tree.body:
        if isinstance(node, ast.ClassDef) and not node.name.startswith("_"):
            if node.name not in seen_classes:
                seen_classes.add(node.name)
                classes.append(node.name)
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and not node.name.startswith("_"):
            if node.name not in seen_functions:
                seen_functions.add(node.name)
                functions.append(node.name)
    return classes, functions


def build_api_reference(src_root: Path | str, output_path: Path | str) -> None:
    """Write ``api_reference.rst`` from public classes/functions in source files."""
    src_root = Path(src_root)
    output_path = Path(output_path)

    lines: list[str] = [
        "chianti-tool api reference",
        "==========================",
        "",
        "This page is generated from public classes and functions defined in ``src/chianti_tools``.",
        "Objects are grouped by module so the HTML reference remains easy to browse.",
        "",
        ".. contents:: Module groups",
        "   :local:",
        "   :depth: 2",
        "",
    ]

    for module in MODULE_ORDER:
        path = _module_path(src_root, module)
        if not path.exists():
            continue

        classes, functions = _public_defs(path)
        lines.extend([
            module,
            _underline(module, "-"),
            "",
            f".. automodule:: {module}",
            "   :no-members:",
            "",
        ])

        if module == "chianti_tools":
            lines.extend([
                "Top-level convenience imports are available from ``chianti_tools``.",
                "The implementation objects are documented in the module-specific sections below.",
                "",
            ])
            continue

        if classes:
            lines.extend(["Classes", "~~~~~~~", ""])
            for name in classes:
                lines.extend([f".. autoclass:: {module}.{name}", "   :members:", "   :show-inheritance:", ""])

        if functions:
            lines.extend(["Functions", "~~~~~~~~~", ""])
            for name in functions:
                lines.extend([f".. autofunction:: {module}.{name}", ""])

        if not classes and not functions:
            lines.extend(["No public classes or functions are defined directly in this module.", ""])

    output_path.write_text("\n".join(lines).rstrip() + "\n", encoding="utf-8")


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    build_api_reference(here.parent.parent / "src", here / "api_reference.rst")
