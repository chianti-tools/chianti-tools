# Generated documentation outputs

This directory stores plain-text output captured from tagged Python
`lstlisting` blocks in `docs/latex/user_guide.tex`.

Regenerate these files from the package root after configuring local CHIANTI
and recombination-line data paths:

```bash
PYTHONPATH=src python docs/generate_doc_outputs.py
```

The placeholder files are included so LaTeX/Sphinx literal includes have stable
targets before local regeneration.
