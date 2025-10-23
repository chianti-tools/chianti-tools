# Generated documentation outputs

This directory stores generated documentation assets: plain-text output
captured from tagged Python `lstlisting` blocks in `docs/latex/user_guide.tex`,
plus PNG/EPS figures produced by documentation plotting examples.

Regenerate these files from the package root after configuring local CHIANTI
and recombination-line data paths:

```bash
PYTHONPATH=src python docs/generate_doc_outputs.py
```

The placeholder files are included so LaTeX/Sphinx literal and figure includes
have stable targets before local regeneration. The Sphinx Makefile also provides
`make doc-outputs` and `make html-with-outputs` convenience targets.
