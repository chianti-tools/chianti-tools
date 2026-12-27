#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import platform
import sys
import numpy as np

from .io import available_ions, read_aij, read_elj, read_omij


def doctor(argv=None) -> int:
    """Inspect native runtime without requiring atomic data."""
    from . import __version__, compiled_backend_status

    ap = argparse.ArgumentParser(prog="chianti-tools doctor", description="Validate all native backends.")
    ap.add_argument("--json", action="store_true", help="Emit machine-readable status.")
    args = ap.parse_args(argv)
    backends = compiled_backend_status()
    ok = all(item["usable"] for item in backends.values())
    result = dict(version=__version__, platform=platform.system(),
                  architecture=platform.machine(), python=platform.python_version(),
                  usable=ok, backends=backends)
    if args.json:
        print(json.dumps(result, indent=2))
    else:
        print(f"chianti-tools {__version__} | {result['platform']} {result['architecture']} | Python {result['python']}")
        for key, item in backends.items():
            print(f"{key}: {'OK' if item['usable'] else 'FAIL'} | {item['path'] or item['expected_filename']}")
            if item["error"]:
                print(f"  {item['error']}")
            if not item["file_found"]:
                for path in item["candidates"]:
                    print(f"  checked: {path}")
            for directory in item["dll_directories"]:
                print(f"  DLL directory: {directory}")
    return 0 if ok else 1


def main(argv=None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    commands = {"download-hydrogenic": "download_hydrogenic_data",
                "download-heliumlike": "download_heliumlike_data",
                "download-rc": "download_rc", "download-rc-oii": "download_rc_oii"}
    if argv and argv[0] in commands:
        import chianti_tools as ct
        parser = argparse.ArgumentParser(prog="chianti-tools " + argv[0],
            description="Install version-pinned supplementary atomic data from Zenodo.")
        parser.add_argument("--dest", help="Local destination (file path for download-rc-oii)")
        parser.add_argument("--archive", help="Exact local Zenodo tar.gz archive")
        parser.add_argument("--overwrite", action="store_true")
        args = parser.parse_args(argv[1:])
        getattr(ct, commands[argv[0]])(dest=args.dest, archive=args.archive, overwrite=args.overwrite)
        return 0
    if argv[:1] == ["download-cloudy"]:
        from .cloudy_data import download_cloudy_data
        parser = argparse.ArgumentParser(prog="chianti-tools download-cloudy",
            description="Install selected Cloudy C25.00 supplementary RT/photoionization data.")
        parser.add_argument("--dest", help="Local data directory (default: cloudy_data)")
        parser.add_argument("--archive", help="Use a local C25.00 archive or selected data.tar.gz instead of Zenodo")
        args = parser.parse_args(argv[1:])
        download_cloudy_data(dest=args.dest, archive=args.archive)
        return 0
    if argv[:1] == ["doctor"]:
        return doctor(argv[1:])
    ap = argparse.ArgumentParser(description="Inspect raw CHIANTI atomic data.", epilog="Use chianti-tools doctor [--json] to validate native libraries; chianti-tools download-hydrogenic, download-heliumlike, download-rc, or download-rc-oii for supplementary data.")
    ap.add_argument("chianti_root", help="Path to CHIANTI data root")
    ap.add_argument("--atom", help="Element symbol, e.g. o")
    ap.add_argument("--ion", help="Ion stage, e.g. iii or 3")
    ap.add_argument("--level-num", type=int, default=None)
    ap.add_argument("--collision-format", choices=["auto", "scups", "splups"], default="auto")
    ap.add_argument(
        "--temperature",
        default="100,158.5,251.2,398.1,631.0",
        help="Comma-separated temperature grid in K for collision-strength evaluation.",
    )
    ap.add_argument("--atomneb-compatible", action="store_true",
                    help="Prepend AtomNeb-style pseudo-row to Omij output.")
    ap.add_argument("--list-ions", action="store_true")
    args = ap.parse_args(argv)

    if args.list_ions:
        for atom, stage in available_ions(args.chianti_root):
            print(f"{atom}_{stage}")
        return 0

    if not args.atom or not args.ion:
        ap.error("--atom and --ion are required unless --list-ions is used")

    T = np.array([float(x) for x in args.temperature.split(",") if x.strip()], dtype=float)

    elj = read_elj(args.chianti_root, args.atom, args.ion, level_num=args.level_num)
    aij = read_aij(args.chianti_root, args.atom, args.ion, level_num=args.level_num)
    omij = read_omij(
        args.chianti_root,
        args.atom,
        args.ion,
        level_num=args.level_num,
        temperature=T,
        collision_format=args.collision_format,
        atomneb_compatible=args.atomneb_compatible,
    )

    print(f"Levels: {len(elj['level'])} from {elj['file']}")
    print(f"A-values: {len(aij['a_value'])} from {aij['file']}")
    print(f"Collision transitions: {len(omij['level1'])} from {omij['file']} [{omij['collision_format']}]")
    print("First J values:", elj["j_v"][:10])
    print("First Ej values [cm^-1]:", elj["ej"][:10])
    if len(omij["strength"]):
        print("First strength row:", omij["strength"][0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
