.. |test-badge| image:: https://github.com/scottprahl/ofiber/actions/workflows/test.yaml/badge.svg
   :target: https://github.com/scottprahl/ofiber/actions/workflows/test.yaml
   :alt: Testing

.. |coverage-badge| image:: https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/scottprahl/ofiber/badges/coverage.json
   :target: https://github.com/scottprahl/ofiber/actions/workflows/test.yaml
   :alt: Coverage

.. |pypi-badge| image:: https://img.shields.io/pypi/v/ofiber?color=4c1
   :target: https://pypi.org/project/ofiber/
   :alt: PyPI

.. |pyversions-badge| image:: https://img.shields.io/pypi/pyversions/ofiber?color=4c1
   :target: https://pypi.org/project/ofiber/
   :alt: Python versions

.. |conda-badge| image:: https://img.shields.io/conda/vn/conda-forge/ofiber?label=conda&color=4c1
   :target: https://github.com/conda-forge/ofiber-feedstock
   :alt: Conda

.. |downloads-badge| image:: https://img.shields.io/pypi/dm/ofiber?color=4c1
   :target: https://pypi.org/project/ofiber/
   :alt: Downloads

.. |license-badge| image:: https://img.shields.io/github/license/scottprahl/ofiber?color=4c1
   :target: https://github.com/scottprahl/ofiber/blob/main/LICENSE.txt
   :alt: License

.. |readthedocs-badge| image:: https://readthedocs.org/projects/ofiber/badge
   :target: https://ofiber.readthedocs.io
   :alt: Docs

.. |doi-badge| image:: https://img.shields.io/badge/DOI-10.5281%2Fzenodo.8368598-4c1
   :target: https://doi.org/10.5281/zenodo.8368598
   :alt: DOI

.. |lite-badge| image:: https://img.shields.io/badge/try-JupyterLite-4c1.svg
   :target: https://scottprahl.github.io/ofiber/
   :alt: Try JupyterLite


ofiber
======

=================  =====================================================================
**Testing**        |test-badge| |coverage-badge|
**Package**        |pypi-badge| |conda-badge| |pyversions-badge| |downloads-badge|
**Documentation**  |readthedocs-badge| |doi-badge| |license-badge|
**Explore**        |lite-badge|
=================  =====================================================================

``ofiber`` is a Python library for analyzing guided-wave propagation in optical fibers and related dielectric waveguiding structures.
It provides analytical and numerical tools for mode analysis, dispersion engineering, and far-field radiation modeling.

The theoretical framework closely follows well-established treatments in:

- **Ghatak & Thyagarajan**, *An Introduction to Fiber Optics* (Cambridge University Press)
  `<https://doi.org/10.1017/CBO9781139174770>`_

- **Chen**, *Foundations for Guided-Wave Optics* (Wiley)
  `<https://doi.org/10.1002/0470042222>`_

The accompanying examples and notebooks are intended to support instruction, research reproducibility, and optical design workflows.

Installation
------------

With ``pip``::

    pip install ofiber

Or with ``conda`` from conda-forge::

    conda install -c conda-forge ofiber


Documentation and Examples
---------------------------

Comprehensive user documentation, theory notes, and executable Jupyter examples are available at:

📄 https://ofiber.readthedocs.io

or use immediately in your browser via the JupyterLite button below

    |lite-badge|

Examples
--------

Symmetric planar waveguides
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. image:: https://raw.githubusercontent.com/scottprahl/ofiber/main/docs/images/planarwaveguide.svg
   :target: https://ofiber.readthedocs.io/en/latest/3-Planar-Waveguide-Modes.html
   :align: center

Cylindrical step-index fibers
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. image:: https://raw.githubusercontent.com/scottprahl/ofiber/main/docs/images/stepindexmodes.svg
   :target: https://ofiber.readthedocs.io/en/latest/4-Circular-Step-Index-Fiber.html
   :align: center

.. image:: https://raw.githubusercontent.com/scottprahl/ofiber/main/docs/images/modeirradiance.svg
   :target: https://ofiber.readthedocs.io/en/latest/4-Circular-Step-Index-Fiber.html
   :align: center

Far-field radiation patterns
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. image:: https://raw.githubusercontent.com/scottprahl/ofiber/main/docs/images/farfieldirradiance.svg
   :target: https://ofiber.readthedocs.io/en/latest/9-Far-field-irradiance.html
   :align: center

Fiber design and dispersion control
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. image:: https://raw.githubusercontent.com/scottprahl/ofiber/main/docs/images/fiberdesign.svg
   :target: https://ofiber.readthedocs.io/en/latest/6-Zero-Dispersion.html
   :align: center


Citation
--------

If you use ``ofiber`` in academic, instructional, or applied technical work, please cite:

Prahl, S. (2026). *ofiber: A Python module for modeling guided-wave light propagation in optical fibers* (Version 1.0.1) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.8368598

BibTeX
^^^^^^

.. code-block:: bibtex

   @software{ofiber_prahl_2026,
     author    = {Scott Prahl},
     title     = {ofiber: A Python module for modeling guided-wave light propagation in optical fibers},
     year      = {2026},
     version   = {1.0.1},
     doi       = {10.5281/zenodo.8368598},
     url       = {https://github.com/scottprahl/ofiber},
     publisher = {Zenodo}
   }

The DOI above is the Zenodo concept DOI, which always resolves to the newest release.
Zenodo also assigns a separate DOI to every release. To cite the exact version you used,
choose it from the version list on the `Zenodo record <https://doi.org/10.5281/zenodo.8368598>`_
and use that DOI instead.

---

License
-------

``ofiber`` is released under the MIT License.
