from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]
GENERATOR_PATH = ROOT / "docs" / "generate_doc_outputs.py"


def load_generator():
    spec = importlib.util.spec_from_file_location("generate_doc_outputs", GENERATOR_PATH)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_discover_blocks_finds_only_tagged_python_listings(tmp_path: Path):
    gen = load_generator()
    tex = tmp_path / "example.tex"
    tex.write_text(
        r'''
% chianti-tools-doc-output: first.txt
\begin{lstlisting}[language=Python]
print("first")
\end{lstlisting}

\begin{lstlisting}[language=Python]
print("untagged")
\end{lstlisting}

% chianti-tools-doc-output: shell.txt
\begin{lstlisting}[language=bash]
echo not python
\end{lstlisting}

% ct-doc-output: styled.txt
\begin{lstlisting}[style=ctpython]
print("styled")
\end{lstlisting}
''',
        encoding="utf-8",
    )

    blocks = gen.discover_blocks([tex])

    assert [block.output_name for block in blocks] == ["first.txt", "styled.txt"]
    assert [block.code for block in blocks] == ['print("first")', 'print("styled")']
    assert all(block.line > 0 for block in blocks)


def test_discover_blocks_honors_skip_marker(tmp_path: Path):
    gen = load_generator()
    tex = tmp_path / "example.tex"
    tex.write_text(
        r'''
% chianti-tools-doc-output: skipped.txt
% chianti-tools-doc-skip: illustrative fragment only
\begin{lstlisting}[language=Python]
print("do not run")
\end{lstlisting}

% chianti-tools-doc-output: kept.txt
\begin{lstlisting}[language=Python]
print("run")
\end{lstlisting}
''',
        encoding="utf-8",
    )

    blocks = gen.discover_blocks([tex])

    assert [block.output_name for block in blocks] == ["kept.txt"]
    assert blocks[0].code == 'print("run")'


def test_safe_output_path_rejects_paths_outside_output_directory(tmp_path: Path):
    gen = load_generator()
    outdir = tmp_path / "generated"

    safe = gen.safe_output_path(outdir, "subdir/output.txt")
    assert safe == (outdir / "subdir" / "output.txt").resolve()

    with pytest.raises(ValueError, match="Unsafe output name"):
        gen.safe_output_path(outdir, "../outside.txt")

    with pytest.raises(ValueError, match="Unsafe output name"):
        gen.safe_output_path(outdir, "/tmp/outside.txt")


def test_execute_block_captures_stdout(tmp_path: Path):
    gen = load_generator()
    block = gen.DocOutputBlock(
        tex_file=tmp_path / "example.tex",
        output_name="output.txt",
        code='value = 2 + 3\nprint("value:", value)',
        line=10,
    )

    text = gen.execute_block(block, {})

    assert text == "value: 5\n"


def test_generate_outputs_writes_text_and_dry_run_does_not_write(tmp_path: Path):
    gen = load_generator()
    outdir = tmp_path / "generated"
    block = gen.DocOutputBlock(
        tex_file=tmp_path / "example.tex",
        output_name="example.txt",
        code='print("generated")',
        line=1,
    )

    failures = gen.generate_outputs([block], outdir, {}, dry_run=True)
    assert failures == 0
    assert not (outdir / "example.txt").exists()

    failures = gen.generate_outputs([block], outdir, {}, dry_run=False)
    assert failures == 0
    assert (outdir / "example.txt").read_text(encoding="utf-8") == "generated\n"


def test_main_list_reports_text_blocks_and_figure_jobs(tmp_path: Path, capsys):
    gen = load_generator()
    tex = tmp_path / "example.tex"
    tex.write_text(
        r'''
% chianti-tools-doc-output: listed.txt
\begin{lstlisting}[language=Python]
print("listed")
\end{lstlisting}
''',
        encoding="utf-8",
    )

    rc = gen.main([str(tex), "--list"])
    captured = capsys.readouterr()

    assert rc == 0
    assert "TXT\tlisted.txt" in captured.out
    assert f"FIG\t{Path('examples') / 'diagnostic_grid_plot.py'}\t" in captured.out
    assert "diagnostic_grid_plot.png" in captured.out
    assert f"FIG\t{Path('examples') / 'extinction_law_plot.py'}\t" in captured.out
    assert "extinction_law_plot.eps" in captured.out
    assert f"FIG\t{Path('examples') / 'o_cie_ion_fractions_plot.py'}\t" in captured.out
    assert "oxygen_cie_ion_fractions.png" in captured.out
    assert "oxygen_cie_ion_fractions.eps" in captured.out
    assert f"FIG\t{Path('examples') / 'o_pie_ion_fractions_plot.py'}\t" in captured.out
    assert "oxygen_pie_ion_fractions.png" in captured.out
    assert "oxygen_pie_ion_fractions.eps" in captured.out


def test_run_figure_job_accepts_successful_system_exit(tmp_path: Path):
    gen = load_generator()
    script = tmp_path / "make_figure.py"
    script.write_text(
        'from pathlib import Path\n'
        'Path("example.png").write_text("png")\n'
        'Path("example.eps").write_text("eps")\n'
        'raise SystemExit(0)\n',
        encoding="utf-8",
    )
    job = gen.FigureJob(script=script, outputs=("example.png", "example.eps"))

    gen.run_figure_job(job, tmp_path / "generated")

    assert (tmp_path / "generated" / "example.png").read_text(encoding="utf-8") == "png"
    assert (tmp_path / "generated" / "example.eps").read_text(encoding="utf-8") == "eps"
