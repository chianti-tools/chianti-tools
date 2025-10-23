# chianti-tools documentation build checklist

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

The LaTeX guide includes generated text outputs and EPS figures. Regenerate the
outputs first when needed:

```bash
PYTHONPATH=src python docs/generate_doc_outputs.py
cd docs/latex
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
