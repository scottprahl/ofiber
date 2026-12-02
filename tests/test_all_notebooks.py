# pylint: disable=invalid-name
"""
This file is intended to be the target of a pytest run.

It recursively finds all `.ipynb` files in the docs directory, ignoring
directories that start with '.' and any files matching patterns found in the file
`.testignore`.

Sample invocations of pytest which make the output nicely readable::

    pytest --verbose --durations=5 test_all_notebooks.py

If you install `pytest-xdist` you can run tests in parallel with::

    pytest --verbose --durations=5 -n 4 test_all_notebooks.py

The per-cell timeout comes from the NB_TIMEOUT environment variable, which
`make note-test` sets from the Makefile variable of the same name.  That is
the same value `make update-notebooks` uses, so a notebook that is slow enough
to trip the limit fails in both places rather than just one::

    NB_TIMEOUT=1200 pytest --verbose test_all_notebooks.py

The committed outputs are also checked. Text must match exactly; PNG plots
are compared at reduced resolution to allow small font-rendering differences.
For an intentional output change, run ``make update-notebooks`` (or pass a
single notebook with ``NOTEBOOKS=docs/name.ipynb``), review the diff, and commit
the refreshed notebook. A cell with genuinely variable output can carry the
``skip-output-check`` tag, with a comment explaining why.

Original version is licensed under GPL 3.0 so this modified one is as well.

The original is at::

    https://github.com/alchemyst/Dynamics-and-Control/blob/master/test_all_notebooks.py
"""

import base64
import copy
import io
import os
import os.path
import pathlib
import numpy as np
import pytest
import nbformat
import nbconvert.preprocessors
from PIL import Image

# Seconds a single cell may run, kept in step with NB_TIMEOUT in the Makefile
CELL_TIMEOUT = int(os.environ.get("NB_TIMEOUT", "600"))
# The two axes-rendering changes observed across Matplotlib versions scored
# 0.010 and 0.018 on this scale; larger visual changes remain failures.
PLOT_DIFFERENCE_LIMIT = 0.025

# Default search path is the current directory
searchpath = pathlib.Path(".")

# Read patterns from .testignore file
ignores = []
if os.path.exists(".testignore"):
    with open(".testignore", encoding="utf-8") as file:
        ignores = [line.strip() for line in file if line.strip()]

# Ignore hidden folders (startswith('.')) and files matching ignore patterns
notebooks = [
    notebook
    for notebook in searchpath.glob("docs/*.ipynb")
    if not (
        any(parent.startswith(".") for parent in notebook.parent.parts)
        or any(notebook.match(pattern) for pattern in ignores)
    )
]

notebooks.sort()
ids = [str(n) for n in notebooks]


def test_output_check_detects_changed_text():
    """A notebook can still execute after its displayed answer becomes stale."""
    old = [nbformat.v4.new_output("stream", name="stdout", text="old result\n")]
    new = [nbformat.v4.new_output("stream", name="stdout", text="new result\n")]
    with pytest.raises(AssertionError, match="stream changed"):
        _check_outputs(old, new, pathlib.Path("docs/example.ipynb"), 1)


def test_plot_check_detects_large_visual_change():
    """Distinct plot images score above the rendering tolerance."""
    encoded = []
    for color in ("white", "black"):
        buffer = io.BytesIO()
        Image.new("RGB", (32, 32), color).save(buffer, format="PNG")
        encoded.append(base64.b64encode(buffer.getvalue()).decode("ascii"))
    assert _plot_difference(encoded[0], encoded[1]) > PLOT_DIFFERENCE_LIMIT


def _as_text(value):
    """Join notebook text stored as a string or a list of lines."""
    return "".join(value) if isinstance(value, list) else value


def _plot_difference(expected, actual):
    """Measure visual differences after smoothing small font and pixel shifts."""
    images = []
    for encoded in (expected, actual):
        data = base64.b64decode(_as_text(encoded))
        with Image.open(io.BytesIO(data)) as image:
            images.append(np.asarray(image.convert("RGB").resize((128, 128)), dtype=float))
    return np.mean(np.abs(images[0] - images[1])) / 255


def _check_outputs(expected, actual, notebook, cell_number):
    """Compare the visible results of one code cell with its committed outputs."""
    hint = f"{notebook} cell {cell_number}: refresh with make update-notebooks NOTEBOOKS={notebook}"
    assert len(actual) == len(expected), f"{hint} (output count changed)"
    for old, new in zip(expected, actual):
        assert old.output_type == new.output_type, f"{hint} (output type changed)"
        if old.output_type == "stream":
            assert old.name == new.name and _as_text(old.text) == _as_text(new.text), f"{hint} (stream changed)"
        elif old.output_type in ("display_data", "execute_result"):
            assert old.data.keys() == new.data.keys(), f"{hint} (output formats changed)"
            for mime, value in old.data.items():
                if mime == "image/png":
                    difference = _plot_difference(value, new.data[mime])
                    assert difference < PLOT_DIFFERENCE_LIMIT, f"{hint} (plot difference {difference:.3f})"
                else:
                    assert _as_text(value) == _as_text(new.data[mime]), f"{hint} ({mime} changed)"
        elif old.output_type == "error":
            assert (old.ename, old.evalue) == (new.ename, new.evalue), f"{hint} (error changed)"


@pytest.mark.parametrize("notebook", notebooks, ids=ids)
def test_run_notebook(notebook):
    """
    Read and execute notebook.

    The method here is directly from the nbconvert docs

    There is no error handling as any errors will be caught by pytest
    """
    with open(notebook, encoding="utf-8") as f:
        nb = nbformat.read(f, as_version=4)
    committed = copy.deepcopy(nb)
    ep = nbconvert.preprocessors.ExecutePreprocessor(timeout=CELL_TIMEOUT)
    ep.preprocess(nb, {"metadata": {"path": notebook.parent}})
    for number, (old, new) in enumerate(zip(committed.cells, nb.cells), start=1):
        if old.cell_type == "code" and "skip-output-check" not in old.metadata.get("tags", []):
            _check_outputs(old.outputs, new.outputs, notebook, number)
