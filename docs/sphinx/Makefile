SPHINXBUILD ?= sphinx-build
SOURCEDIR = .
BUILDDIR = _build

doc-outputs:
	cd ../.. && PYTHONPATH=src python docs/generate_doc_outputs.py

html: doc-outputs
	$(SPHINXBUILD) -b html $(SOURCEDIR) $(BUILDDIR)/html

clean:
	rm -rf $(BUILDDIR)
