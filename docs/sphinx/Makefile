SPHINXBUILD ?= sphinx-build
SOURCEDIR = .
BUILDDIR = _build

.PHONY: help checklist doc-outputs html html-with-outputs clean

help:
	@echo "chianti-tools Sphinx documentation targets"
	@echo ""
	@echo "  make html              Build HTML using existing files in ../generated."
	@echo "  make doc-outputs       Regenerate generated text outputs and PNG/EPS figures."
	@echo "  make html-with-outputs Build fresh generated outputs, then build HTML."
	@echo "  make clean             Remove the Sphinx _build directory."
	@echo "  make checklist         Print the recommended documentation-build checklist."
	@echo ""
	@echo "Recommended quick rebuild after text-only edits:"
	@echo "  make html"
	@echo ""
	@echo "Recommended full rebuild after code/example/figure changes:"
	@echo "  make doc-outputs"
	@echo "  make html"

checklist:
	@echo "Documentation build checklist"
	@echo ""
	@echo "1. Configure local CHIANTI and rc_data paths if generated outputs are stale."
	@echo "2. From docs/sphinx, run 'make doc-outputs' only when examples/outputs/figures changed."
	@echo "3. Run 'make html' to build Sphinx HTML from existing ../generated files."
	@echo "4. For a one-step full rebuild, run 'make html-with-outputs'."
	@echo "5. For LaTeX/PDF, run doc outputs first if needed, then use latex -> dvips -> ps2pdf in docs/latex."
	@echo ""
	@echo "LaTeX/PDF commands:"
	@echo "  cd ../.. && PYTHONPATH=src python docs/generate_doc_outputs.py"
	@echo "  cd docs/latex"
	@echo "  latex user_guide.tex"
	@echo "  dvips user_guide.dvi"
	@echo "  ps2pdf user_guide.ps"

# Regenerate documentation outputs only when needed. This can be slow because it
# runs examples, uses local CHIANTI/rc_data paths, and writes PNG/EPS figures.
doc-outputs:
	cd ../.. && PYTHONPATH=src python docs/generate_doc_outputs.py

# Default HTML build uses the already-generated files in ../generated.
# Run `make doc-outputs` first when code/output examples or figures need refresh.
html:
	$(SPHINXBUILD) -b html $(SOURCEDIR) $(BUILDDIR)/html

# Convenience target for a full reproducible rebuild.
html-with-outputs: doc-outputs
	$(SPHINXBUILD) -b html $(SOURCEDIR) $(BUILDDIR)/html

clean:
	rm -rf $(BUILDDIR)
