#!/usr/bin/env python3
"""Run the classic+DMS14 abundance MCMC table workflow for all table13 objects.

This batch example is a wrapper around
``pb6_mcmc_abundance_classic_dms14.py``.  Instead of hard-wiring PB 6, it reads
all unique ``PNG|Name`` object pairs from a machine-readable ``table13.dat``
file, runs the same representative CEL/RL MCMC abundance workflow for each
object, and writes one pipe-separated text file.

The output columns follow the same style as ``table13.dat`` and the single-
object example::

    PNG|Name|Ion|Type|ICF|Abund|ErrLow|ErrHigh

The rows include classical/KB94-WL07-L00 style results and DMS14
Delgado-Inglada, Morisset & Stasińska (2014) model-grid ICF results where the
required ionic abundances are available.  Objects with incomplete abundance-line coverage can be skipped or reported as
failures with ``--continue-on-error``. By default Te/ne are fixed at the
table6/table7/table8 central values, which also avoids failing only because an
auroral diagnostic line is absent; use ``--propagate-te-ne-errors`` to recover
the older diagnostic-sampling behavior.

Usage
-----
python examples/table13_mcmc_abundance_classic_dms14_all_objects.py \
    table4.dat table6.dat table11.dat table12.dat table13.dat table7.dat table8.dat \
    --nsample 10000 --sample-distribution uniform --ci 90 \
    --out table13_classic_dms14_mcmc.txt
"""

from __future__ import annotations

import argparse
import contextlib
import io
import sys
from pathlib import Path

# Allow this example to import sibling example modules when run from either
# the project root or another working directory.
_EXAMPLES_DIR = Path(__file__).resolve().parent
if str(_EXAMPLES_DIR) not in sys.path:
    sys.path.insert(0, str(_EXAMPLES_DIR))

import pb6_mcmc_abundance_classic_dms14 as single_object


def read_table13_objects(path: str | Path) -> list[tuple[str, str]]:
    """Return unique ``(PNG, object name)`` pairs from ``table13.dat``.

    The order follows the first appearance in the table.  Blank lines, comment
    lines, and optional header lines are ignored.
    """
    objects: list[tuple[str, str]] = []
    seen: set[tuple[str, str]] = set()
    for raw in Path(path).read_text(encoding="utf-8").splitlines():
        line = raw.strip("\n")
        if not line.strip() or line.lstrip().startswith(("#", "%")):
            continue
        parts = line.split("|")
        if len(parts) < 2:
            continue
        png = parts[0].strip()
        name = parts[1].strip()
        if not png or not name:
            continue
        if png.upper() == "PNG" and name.lower() in {"name", "object"}:
            continue
        key = (png, name)
        if key not in seen:
            seen.add(key)
            objects.append(key)
    return objects


def _filter_table_rows(text: str) -> list[str]:
    """Keep only table-like output rows from the single-object example."""
    rows: list[str] = []
    for raw in text.splitlines():
        line = raw.rstrip()
        if not line:
            continue
        if line.startswith("PNG|"):
            continue
        if line.count("|") >= 7 and line.startswith("PNG"):
            rows.append(line)
    return rows


def _single_object_argv(args: argparse.Namespace, png: str, name: str, seed: int) -> list[str]:
    argv = [
        args.table4,
        args.table6,
        args.table11,
        args.table12,
        args.table13,
    ]
    if args.table7 is not None:
        argv.append(args.table7)
    if args.table8 is not None:
        argv.append(args.table8)

    argv.extend([
        "--png",
        png,
        "--name",
        name,
        "--nsample",
        str(args.nsample),
        "--seed",
        str(seed),
        "--sample-distribution",
        args.sample_distribution,
        "--ci",
        str(args.ci),
        "--level-num",
        str(args.level_num),
        "--diag-solver",
        args.diag_solver,
        "--pop-solver",
        args.pop_solver,
        "--initial-density",
        str(args.initial_density),
        "--line-tolerance",
        str(args.line_tolerance),
        "--o-ii-source",
        args.o_ii_source,
        "--n-ii-source",
        args.n_ii_source,
        "--condition-mode",
        args.condition_mode,
        "--hbeta-err",
        str(args.hbeta_err),
    ])

    optional_pairs = [
        ("--he-temperature", args.he_temperature),
        ("--he-temperature-err", args.he_temperature_err),
        ("--he-density", args.he_density),
        ("--he-density-err", args.he_density_err),
        ("--heavy-temperature", args.heavy_temperature),
        ("--heavy-temperature-err", args.heavy_temperature_err),
        ("--heavy-density", args.heavy_density),
        ("--heavy-density-err", args.heavy_density_err),
    ]
    for flag, value in optional_pairs:
        if value is not None:
            argv.extend([flag, str(value)])
    if args.no_cache_check:
        argv.append("--no-cache-check")
    if args.propagate_te_ne_errors:
        argv.append("--propagate-te-ne-errors")
    return argv


def run_one_object(args: argparse.Namespace, png: str, name: str, seed: int) -> list[str]:
    """Run the single-object workflow and return table rows only."""
    buffer = io.StringIO()
    argv = _single_object_argv(args, png, name, seed)
    with contextlib.redirect_stdout(buffer):
        rc = single_object.main(argv)
    if rc != 0:
        raise RuntimeError(f"single-object workflow returned status {rc}")
    return _filter_table_rows(buffer.getvalue())


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run the classic+DMS14 PB 6-style abundance MCMC workflow for every object listed in table13.dat."
    )
    parser.add_argument("table4", help="Path to table4.dat line intensities")
    parser.add_argument("table6", help="Path to table6.dat CEL Te/ne values")
    parser.add_argument("table11", help="Path to table11.dat CEL ionic abundances")
    parser.add_argument("table12", help="Path to table12.dat RL ionic abundances")
    parser.add_argument("table13", help="Path to table13.dat; unique objects are read from this file")
    parser.add_argument("table7", nargs="?", default=None, help="Optional table7.dat He I recombination temperature file")
    parser.add_argument("table8", nargs="?", default=None, help="Optional table8.dat heavy-element RL Te/ne file")
    parser.add_argument("--out", default="table13_classic_dms14_mcmc.txt", help="Output text file")
    parser.add_argument("--nsample", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=12345)
    parser.add_argument("--seed-step", type=int, default=1000, help="Seed increment between objects")
    parser.add_argument("--sample-distribution", choices=["normal", "uniform"], default="uniform")
    parser.add_argument("--ci", type=float, default=90.0)
    parser.add_argument("--level-num", type=int, default=5)
    parser.add_argument("--diag-solver", default="cpp_fast", choices=["equib", "cpp", "cpp_fast", "f90", "f90_fast"])
    parser.add_argument("--pop-solver", default="cpp_fast", choices=["numpy", "cpp", "f90", "cpp_fast", "f90_fast", "auto"])
    parser.add_argument("--initial-density", type=float, default=1800.0)
    parser.add_argument("--line-tolerance", type=float, default=2.0)
    parser.add_argument("--o-ii-source", default="SSB17")
    parser.add_argument("--n-ii-source", default="FSL13")
    parser.add_argument("--condition-mode", choices=["table10", "table7-table8"], default="table10")
    parser.add_argument("--he-temperature", type=float, default=None)
    parser.add_argument("--he-temperature-err", type=float, default=None)
    parser.add_argument("--he-density", type=float, default=None)
    parser.add_argument("--he-density-err", type=float, default=None)
    parser.add_argument("--heavy-temperature", type=float, default=None)
    parser.add_argument("--heavy-temperature-err", type=float, default=None)
    parser.add_argument("--heavy-density", type=float, default=None)
    parser.add_argument("--heavy-density-err", type=float, default=None)
    parser.add_argument("--hbeta-err", type=float, default=0.0)
    parser.add_argument("--no-cache-check", action="store_true")
    parser.add_argument("--propagate-te-ne-errors", action="store_true", help="Propagate Te/ne uncertainties into ionic-abundance MC samples. By default Te/ne are fixed at table6/table7/table8 central values, matching the paper-style flux-error-only ionic-abundance uncertainties.")
    parser.add_argument("--max-objects", type=int, default=None, help="Optional debugging limit")
    parser.add_argument("--no-header", action="store_true", help="Do not write the header row")
    parser.add_argument("--continue-on-error", action="store_true", help="Continue when an object cannot be processed")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    objects = read_table13_objects(args.table13)
    if args.max_objects is not None:
        objects = objects[: args.max_objects]
    if not objects:
        raise RuntimeError(f"No objects found in {args.table13}")

    out_path = Path(args.out)
    all_rows: list[str] = []
    failures: list[str] = []

    for index, (png, name) in enumerate(objects):
        seed = args.seed + index * args.seed_step
        print(f"[{index + 1}/{len(objects)}] {png} {name}: nsample={args.nsample}, seed={seed}")
        try:
            rows = run_one_object(args, png, name, seed)
        except Exception as exc:
            message = f"{png}|{name}|ERROR|{exc}"
            failures.append(message)
            print(f"  ERROR: {exc}", file=sys.stderr)
            if not args.continue_on_error:
                raise
            continue
        all_rows.extend(rows)
        print(f"  wrote {len(rows)} rows")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", encoding="utf-8") as fh:
        if not args.no_header:
            fh.write("PNG|Name|Ion|Type|ICF|Abund|ErrLow|ErrHigh\n")
        for row in all_rows:
            fh.write(row + "\n")
        if failures:
            fh.write("# Failures\n")
            for failure in failures:
                fh.write(f"# {failure}\n")

    print(f"Saved {len(all_rows)} table rows for {len(objects) - len(failures)} object(s) to {out_path}")
    if failures:
        print(f"Encountered {len(failures)} failure(s); see comments at end of {out_path}", file=sys.stderr)
        return 1 if not args.continue_on_error else 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
