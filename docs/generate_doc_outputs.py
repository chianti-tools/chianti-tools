#!/usr/bin/env python3
r"""Generate documentation text outputs and figures.

This utility scans LaTeX files for Python ``lstlisting`` blocks tagged with a
nearby output marker, executes the code, captures stdout, and writes the result
as plain-text files that can be included in LaTeX/Sphinx/Markdown documents.
It also runs a small curated set of plotting examples and collects the
generated figures into ``docs/generated``.

Tag a listing with a LaTeX comment immediately before the block::

    % chianti-tools-doc-output: print_ionic_oiii.txt
    \begin{lstlisting}[language=Python]
    ct.print_ionic("o_iii", 10000.0, 1000.0, level_num=5)
    \end{lstlisting}

By default the execution namespace already contains common aliases::

    import chianti_tools as ct
    from chianti_tools import rc, ext, icf, xray, io, obs
    import numpy as np

Only tagged blocks are executed. This is intentional: many documentation code
blocks are fragments, installation commands, or examples that should not run as
part of output generation.
"""

from __future__ import annotations

import argparse
import contextlib
import io
import os
from dataclasses import dataclass
from pathlib import Path
import re
import runpy
import shutil
import sys
import textwrap
import traceback
from typing import Iterable


_MARKER_RE = re.compile(
    r"^\s*%\s*(?:chianti-tools-doc-output|ct-doc-output)\s*:\s*(?P<name>[^\s]+)\s*$",
    re.MULTILINE,
)
_SKIP_RE = re.compile(
    r"^\s*%\s*(?:chianti-tools-doc-skip|ct-doc-skip)\b.*$",
    re.MULTILINE,
)
_LISTING_RE = re.compile(
    r"\\begin\{lstlisting\}(?:\[(?P<opts>[^\]]*)\])?\s*\n"
    r"(?P<code>.*?)"
    r"\n\\end\{lstlisting\}",
    re.DOTALL,
)


@dataclass(frozen=True)
class DocOutputBlock:
    tex_file: Path
    output_name: str
    code: str
    line: int


@dataclass(frozen=True)
class FigureJob:
    script: Path
    outputs: tuple[str, ...]
    argv: tuple[str, ...] = ()


FIGURE_JOBS: tuple[FigureJob, ...] = (
    FigureJob(
        script=Path("examples/diagnostic_grid_plot.py"),
        outputs=(
            "diagnostic_grid_plot.png",
            "diagnostic_grid_plot.eps",
            "diagnostic_grid_overlay.png",
            "diagnostic_grid_overlay.eps",
        ),
    ),
    FigureJob(
        script=Path("examples/ic4997_cross_diagnostic_plot.py"),
        outputs=(
            "ic4997_cross_diagnostic_plot.png",
            "ic4997_cross_diagnostic_plot.eps",
        ),
        argv=(
            "__TABLEA1__",
            "--c-hbeta", "0.65",
            "--temp-recombination-correction", "liu2000",
            "--recombination-temperature", "8000",
            "--recombination-abundance", "1e-4",
            "--ntemp", "70",
            "--ndens", "80",
        ),
    ),
    FigureJob(
        script=Path("examples/extinction_law_plot.py"),
        outputs=("extinction_law_plot.png", "extinction_law_plot.eps"),
    ),
)


def _is_python_listing(opts: str | None) -> bool:
    if not opts:
        return False
    normalized = re.sub(r"\s+", "", opts).lower()
    return (
        "language=python" in normalized
        or "style=ctpython" in normalized
        or "style=pythoncode" in normalized
    )


def _line_number(text: str, offset: int) -> int:
    return text.count("\n", 0, offset) + 1


def _nearest_marker(prefix: str, max_lines: int = 8) -> str | None:
    """Return the marker immediately associated with the following listing.

    The marker is intentionally local to the next listing.  This prevents a
    marker from being reused accidentally by a later Python listing and keeps
    ``chianti-tools-doc-skip`` local to the one listing it annotates.
    """
    for line in reversed(prefix.splitlines()[-max_lines:]):
        stripped = line.strip()
        if not stripped:
            continue
        if _SKIP_RE.match(stripped):
            return None
        marker = _MARKER_RE.match(stripped)
        if marker:
            return marker.group("name")
        # Any other non-empty line separates the marker from this listing.
        return None
    return None


def discover_blocks(tex_files: Iterable[Path]) -> list[DocOutputBlock]:
    blocks: list[DocOutputBlock] = []
    for tex_file in tex_files:
        text = tex_file.read_text(encoding="utf-8")
        for match in _LISTING_RE.finditer(text):
            if not _is_python_listing(match.group("opts")):
                continue
            output_name = _nearest_marker(text[: match.start()])
            if output_name is None:
                continue
            code = textwrap.dedent(match.group("code")).strip("\n")
            blocks.append(
                DocOutputBlock(
                    tex_file=tex_file,
                    output_name=output_name,
                    code=code,
                    line=_line_number(text, match.start()),
                )
            )
    return blocks


def build_namespace(setup_file: Path | None = None) -> dict[str, object]:
    namespace: dict[str, object] = {"__name__": "__doc_output__"}

    try:
        import chianti_tools as ct  # type: ignore

        namespace["ct"] = ct
        try:
            from chianti_tools import rc, ext, icf, xray, io, obs  # type: ignore

            namespace.update({
                "rc": rc,
                "ext": ext,
                "icf": icf,
                "xray": xray,
                "io": io,
                "obs": obs,
            })
        except Exception:
            pass
    except Exception as exc:
        raise RuntimeError(
            "Could not import chianti_tools. Run with PYTHONPATH=src or install "
            "the package before generating documentation outputs."
        ) from exc

    try:
        import numpy as np  # type: ignore

        namespace["np"] = np
    except Exception:
        pass

    if setup_file is not None:
        setup_path = setup_file.resolve()
        namespace.update(runpy.run_path(str(setup_path)))

    return namespace


def safe_output_path(outdir: Path, output_name: str) -> Path:
    candidate = (outdir / output_name).resolve()
    outdir_resolved = outdir.resolve()
    if os.path.commonpath([str(candidate), str(outdir_resolved)]) != str(outdir_resolved):
        raise ValueError(f"Unsafe output name outside output directory: {output_name!r}")
    return candidate


def execute_block(block: DocOutputBlock, namespace: dict[str, object]) -> str:
    buffer = io.StringIO()
    compiled = compile(block.code, f"{block.tex_file}:{block.line}", "exec")
    with contextlib.redirect_stdout(buffer):
        exec(compiled, namespace)
    return buffer.getvalue().rstrip() + "\n"


def generate_outputs(
    blocks: Iterable[DocOutputBlock],
    outdir: Path,
    namespace: dict[str, object],
    *,
    dry_run: bool = False,
    keep_going: bool = False,
) -> int:
    outdir.mkdir(parents=True, exist_ok=True)
    failures = 0

    for block in blocks:
        path = safe_output_path(outdir, block.output_name)
        source = f"{block.tex_file}:{block.line}"
        print(f"Generating {path} from {source}")

        if dry_run:
            continue

        try:
            text = execute_block(block, namespace)
        except Exception:
            failures += 1
            print(f"ERROR while executing {source}", file=sys.stderr)
            traceback.print_exc()
            if not keep_going:
                raise
            continue

        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")

    return failures


@contextlib.contextmanager
def _pushd(path: Path):
    old = Path.cwd()
    os.chdir(path)
    try:
        yield
    finally:
        os.chdir(old)


def run_figure_job(job: FigureJob, outdir: Path, *, dry_run: bool = False) -> None:
    script_path = job.script.resolve()
    print(f"Generating figures from {job.script}")
    if dry_run:
        if job.argv:
            print("  argv:", " ".join(job.argv))
        for name in job.outputs:
            print(f"  -> {outdir / name}")
        return

    outdir.mkdir(parents=True, exist_ok=True)
    stdout = io.StringIO()
    stderr = io.StringIO()
    argv = list(job.argv)
    if "__TABLEA1__" in argv:
        package_root = script_path.parents[1]
        candidates = []
        env_table = os.environ.get("CT_DOC_TABLEA1")
        if env_table:
            candidates.append(Path(env_table))
        candidates.extend([
            package_root / "tablea1.dat",
            package_root / "examples" / "tablea1.dat",
            package_root / "docs" / "tablea1.dat",
            outdir / "tablea1.dat",
        ])
        table_path = next((p for p in candidates if p.exists()), None)
        if table_path is None:
            print(
                "  skipping: tablea1.dat not found; set CT_DOC_TABLEA1=/path/to/tablea1.dat "
                "to generate the IC 4997 documentation figure."
            )
            return
        argv = [str(table_path.resolve()) if x == "__TABLEA1__" else x for x in argv]

    old_argv = sys.argv[:]
    try:
        sys.argv = [str(script_path), *argv]
        with _pushd(outdir), contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            runpy.run_path(str(script_path), run_name="__main__")
    finally:
        sys.argv = old_argv

    text = stdout.getvalue().strip()
    if text:
        print(text)
    errtext = stderr.getvalue().strip()
    if errtext:
        print(errtext, file=sys.stderr)

    for name in job.outputs:
        output_path = outdir / name
        if not output_path.exists():
            raise FileNotFoundError(f"Expected figure not created: {output_path}")


def generate_figures(
    outdir: Path,
    *,
    dry_run: bool = False,
    keep_going: bool = False,
) -> int:
    failures = 0
    for job in FIGURE_JOBS:
        try:
            run_figure_job(job, outdir, dry_run=dry_run)
        except Exception:
            failures += 1
            print(f"ERROR while executing figure job {job.script}", file=sys.stderr)
            traceback.print_exc()
            if not keep_going:
                raise
    return failures


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Generate plain-text documentation outputs from tagged LaTeX "
            "lstlisting blocks and generate selected example figures."
        )
    )
    parser.add_argument(
        "tex_files",
        nargs="*",
        type=Path,
        default=[Path("docs/latex/user_guide.tex")],
        help="LaTeX files to scan. Default: docs/latex/user_guide.tex",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path("docs/generated"),
        help="Directory where generated output files are written. Default: docs/generated",
    )
    parser.add_argument(
        "--setup-file",
        type=Path,
        default=None,
        help="Optional Python file executed before documentation snippets.",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="List tagged blocks and figure jobs without executing them.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Show what would be generated without executing snippets or examples.",
    )
    parser.add_argument(
        "--keep-going",
        action="store_true",
        help="Continue after snippet or figure failures and report failures at the end.",
    )
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    blocks = discover_blocks(args.tex_files)

    if args.list:
        for block in blocks:
            print(f"TXT\t{block.output_name}\t{block.tex_file}:{block.line}")
        for job in FIGURE_JOBS:
            argv = " ".join(job.argv)
            suffix = f"\targv: {argv}" if argv else ""
            print(f"FIG\t{job.script}\t{', '.join(job.outputs)}{suffix}")
        return 0

    namespace = build_namespace(args.setup_file)
    failures = 0
    failures += generate_outputs(
        blocks,
        args.outdir,
        namespace,
        dry_run=args.dry_run,
        keep_going=args.keep_going,
    )
    failures += generate_figures(
        args.outdir,
        dry_run=args.dry_run,
        keep_going=args.keep_going,
    )
    if failures:
        print(f"Completed with {failures} failed task(s).", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
