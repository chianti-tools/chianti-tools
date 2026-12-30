# chianti-tools documentation build checklist

**Tools for Plasma Diagnostics, Spectral Synthesis, and Photoionization Modeling Using the CHIANTI Atomic Database**

The documentation uses generated text-output blocks and generated figures.
Those files live in `docs/generated/` and are included by both the Sphinx/MyST
Markdown guide and the LaTeX guide.

## Quick Sphinx HTML rebuild

Use this when you changed documentation text only and the generated files in
`docs/generated/` are already current:

```bash
cd docs/sphinx
make html
```

`make html` does **not** run `docs/generate_doc_outputs.py`; it uses the
already-generated `.txt`, `.png`, and `.eps` files.

## Regenerate documentation outputs

Use this when examples, printed outputs, plots, CHIANTI data, or rc_data changed:

```bash
cd docs/sphinx
make doc-outputs
make html
```

or run the generator directly from the package root:

```bash
PYTHONPATH=src python docs/generate_doc_outputs.py
```

The generator requires local CHIANTI and recombination-line data paths to be
configured. It also runs the plotting examples and writes both PNG files for
Sphinx/HTML and EPS files for LaTeX.

## One-step full Sphinx rebuild

```bash
cd docs/sphinx
make html-with-outputs
```

This is reproducible, but slower because it regenerates all documentation
outputs before building HTML.

## LaTeX/PDF build

The canonical guide is `docs/user_guide.md`; keep `docs/sphinx/user_guide.md` byte-identical. After editing the guide, run `python docs/build_latex_guide.py` (Pandoc required) to regenerate LaTeX.

The LaTeX guide includes generated text outputs and EPS figures. Regenerate the
outputs first when needed:

```bash
PYTHONPATH=src python docs/generate_doc_outputs.py
cd docs/latex
latex user_guide.tex
latex user_guide.tex
dvips user_guide.dvi
ps2pdf user_guide.ps
```

This workflow uses EPS figures directly and does not require `pdflatex`.

## Useful checks

```bash
PYTHONPATH=src python docs/generate_doc_outputs.py --list
python -m compileall -q src examples docs/generate_doc_outputs.py setup.py
```

The `--list` command lists tagged text-output blocks and figure jobs without
executing them.

## Read the Docs (hosted HTML)

The repository-root `.readthedocs.yaml` uses `docs/conf.py` and
`docs/requirements.txt` with Python 3.13. The existing local
`docs/sphinx/conf.py` shares these settings. Both entry points document
the same active Markdown and API sources.

Commit the actual generated PNG/EPS figures before building on Read the Docs,
including both oxygen ion-fraction plots. The hosted build does not regenerate
scientific examples, download atomic databases, or compile native libraries.

Test the hosted layout locally from the repository root:

```bash
python -m pip install -r docs/requirements.txt
python -m sphinx -W --keep-going -b html docs docs/_build/html
```

The existing `cd docs/sphinx && make html` workflow is unchanged.
The hosted build is HTML-only initially; the existing LaTeX/EPS workflow
remains available separately.

## Mathematical notation in Markdown

The shared `docs/conf.py` enables MyST `dollarmath` and `amsmath` and
Sphinx MathJax. Use `$...$` for inline expressions (no spaces just inside
the delimiters), and place display delimiters on their own lines with a
blank line before and after the block:

```markdown
The luminosity is

$$
L = \sum_i \epsilon_i V_i.
$$

The next paragraph is ordinary text.
```

Do not use raw `\[` and `\]` as display delimiters in MyST Markdown.
Keep both copies of the user guide synchronized. The separate LaTeX
sources retain their original LaTeX delimiters.

After changing parser configuration, force a fresh build from the root:

```bash
python -m sphinx -E -a -W --keep-going -b html docs docs/_build/html
python -m pytest -q tests/test_docs_math.py
```

The source-format test does not replace checking the rendered HTML.


## RT historical figures and EPS policy

The small illustrations in `docs/generated/rt_reference/` are archived
numerical/workstation reference figures, not regenerated astrophysical
simulations. Keep both formats: PNG for Sphinx and EPS for LaTeX.
`python docs/build_latex_guide.py` now requires the EPS counterpart of
every MyST figure and fails explicitly if it is missing. For example,
when only a PNG is available, use ImageMagick 7:

```bash
magick input.png eps3:input.eps
```

For a vector reference PDF, use `pdftops -eps input.pdf input.eps`.
See the archived figure README for provenance and checksums.
Do not replace the Sphinx PNG paths with EPS paths.

The hosted documentation builds HTML with Sphinx and the PDF with the
committed `docs/latex/user_guide.tex` and EPS files. The custom Read the Docs
PDF job invokes `docs/build_print_pdf.sh`, not `generate_doc_outputs.py`.
The generated PNG and EPS assets must be included in the source repository.
