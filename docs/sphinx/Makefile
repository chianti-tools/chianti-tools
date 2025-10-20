SPHINXBUILD ?= sphinx-build
SOURCEDIR = .
BUILDDIR = _build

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
