# Generated documentation outputs

This directory is used by `docs/generate_doc_outputs.py`.

The generator scans tagged Python `lstlisting` blocks in LaTeX documentation,
executes them, captures standard output, and writes plain-text files here.
Generated text files are intentionally reproducible and may be regenerated with:

```bash
PYTHONPATH=src python docs/generate_doc_outputs.py
```
