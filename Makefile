PACKAGE         := ofiber

# --- notebook execution (override NOTEBOOKS on CLI to refresh just one) ---
# NB_TIMEOUT is the per-cell limit in seconds, the same as in test_all_notebooks.py,
# so a slow notebook trips both rather than passing one and failing the other.
NOTEBOOKS       := docs/*.ipynb
NB_TIMEOUT      := 600

PYLINT_TARGETS  := $(PACKAGE)/*.py tests/*.py .github/scripts/*.py
# pyyaml is for test_update_citation.py
WHEEL_TEST_DEPS := pytest pyyaml
EXTRA_RCHECKS   := release-check physverify

include common.mk

## lint             - Run black, ruff, pylint, rstcheck, and yamllint
.PHONY: lint
lint: black-check ruff-check pylint-check rst-check yaml-check

## physverify       - Run convergence tests that need physverify
# pyproject.toml deselects these tests by default, so test, coverage, and CI skip them
.PHONY: physverify
physverify:
	$(RUN) pytest $(PYTEST_OPTS) -m physverify tests/test_verification.py

## readme           - Remake images in readme
.PHONY: readme
readme:
	@cd docs/images && $(RUN) python make_readme_images.py

## release-check    - Check that the version is newer than every release
# standard library only, so --no-project avoids building an environment
.PHONY: release-check
release-check:
	@$(UV) run --no-project python .github/scripts/check_release.py

## update-notebooks - Format and re-execute docs notebooks in place, refreshing their outputs
# Sphinx renders the notebooks with nbsphinx_execute = "never", so the outputs
# committed in the .ipynb files are what readthedocs publishes.  Run this after
# any change that alters a printed value or a plot, then commit the result.
#
# record_timing=False keeps nbclient from stamping every cell with
# metadata.execution wall-clock times.  Those are the only thing that differs
# between two runs of unchanged notebooks, and they alone add ~70 changed lines
# per notebook.  Cell metadata is left otherwise intact, since some cells carry
# tags that nbsphinx acts on.
#
# black runs first so the committed outputs belong to the formatted source.
# It rewrites cell source only, leaving outputs and execution counts alone,
# and it reads line-length from pyproject.toml like every other black run.
# Set NOTEBOOKS to refresh just one file, then review the diff and commit it.
.PHONY: update-notebooks
update-notebooks:
	@echo "==> Formatting $(NOTEBOOKS) with black"
	$(RUN) black $(NOTEBOOKS)
	@echo "==> Executing $(NOTEBOOKS) in place"
	$(RUN) jupyter nbconvert --to notebook --execute --inplace \
	    --ExecutePreprocessor.timeout=$(NB_TIMEOUT) \
	    --ExecutePreprocessor.record_timing=False $(NOTEBOOKS)
	@echo "✅ Outputs refreshed -- review with 'git diff --stat docs'"
