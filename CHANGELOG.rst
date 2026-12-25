Changelog
=========

1.1.2 (2026-12-25)
------------------
* ``make realclean`` also removes ``.mypy_cache``
* let ``make lite-deploy`` be turned off in packages that have a different website
* do not wait for macOS on GitHub before publishing to PyPI, because ``make rcheck`` tests it

1.1.1 (2026-12-23)
------------------
* remove ``test_check_release.py`` and ``test_update_citation.py``, since the scripts are now shared and tested elsewhere
* write the changelog as valid GitHub Markdown, so that it can be pasted into a release
* move the Makefile targets shared with other packages to ``common.mk``
* add ``make citation`` and ``make citation-check``, and remove ``citation.yaml``, so a tagged release contains its own citation
* add ``make html-check``, lite-check, dist-check, and wheel-test-X.Y, and run the checks in ``make rcheck`` in parallel
* publish to PyPI only from a tag, after testing the built wheel
* ``make lite-deploy`` uploads the site that is already built instead of building it first
* add twine, setuptools, and nbclient to the dev extra, and remove Pillow
* replace ``test_all_notebooks.py`` with a simpler MIT-licensed one that no longer compares outputs with the committed ones
* move the convergence tests run by ``make physverify`` from ``test_verification.py`` to ``test_physverify.py``
* run the notebooks in ``make note-test`` in parallel, and add pytest-xdist to the dev extra
* before a release, test only Python 3.15 on macOS and Windows, and both 3.11 and 3.15 on Linux

1.1.0 (2026-12-13)
------------------
* add ``test_verification.py`` to check modes, dispersion, rays, losses, and glass data against independent references
* fix ``_LP_mode_value()`` root bracket so ``LP_mode_value()`` and ``LP_mode_values()`` no longer lose strongly guided modes when V exceeds about 100
* use scaled Bessel functions in ``cylinder_step.py`` so modes, fields, irradiances, ``PetermannW()``, ``V_d2bV_by_V()``, and ``bending_loss_db()`` work for V above about 700
* tighten the brentq tolerance in ``_LP_mode_value()`` so fields and irradiances stay accurate at large V
* bracket the ``FF_node_polar_angle()`` root with Bessel zeros so nodes beyond ``k*a*sin(theta)=30`` are found instead of raising RuntimeError
* avoid overflow of ``K_ell`` in ``_RHS_eqn_8_40()`` so ``LP_mode_values()`` keeps the mode nearest cutoff when ell is about 150 or more
* avoid overflow of ``K_ell`` in ``LP_clad_irradiance()``, ``LP_total_irradiance()``, ``LP_radial_field()``, and ``V_d2bV_by_V()`` at large ell
* document that ``thermal_min_power()`` and ``quantum_min_power()`` return the power during a one, twice the average power
* correct the bandwidth in the ``thermal_min_power()`` docstring to half the bit rate, as in Ghatak eqn 13.33
* use the bit error rates of Ghatak examples 13.11 and 13.12 in ``7-Detectors.ipynb`` and state which power is printed
* rename glasses "9.1% P2O2" and "10.5% P2O2" to "9.1% P2O5" and "10.5% P2O5" in ``ALL_GLASS_NAMES``; the old names no longer work in ``find_glass()``
* test the ``_K_ratio()`` and ``_K_decay()`` overflow branches in ``test_cylinder_step.py`` so ``make coverage`` is back to 100%
* add physverify to the dev extra and a ``make physverify`` target for the convergence tests, which other test runs and CI leave out
* make every uv command in the Makefile use ``PY_VERSION`` (3.15), which was set but never used
* run coverage and physverify in ``make rcheck``, test before building, and drop the duplicate test and dist steps
* add ``check_release.py`` and ``make release-check``, run first by ``make rcheck``, to verify the version and changelog before a release

1.0.2 (2026-12-03)
------------------
* fix ``_FF_polar_x()`` returning nan at the removable far-field singularity
* let ``LP_mode_values()`` find every guided radial mode instead of stopping at nine
* exclude cutoff modes from ``parabolic_propagation_constants()``
* let ``first_derivative()`` handle two-sample inputs
* drop Python 3.10 support: add Python 3.15 support
* test on Python 3.11 through 3.15 in ``test.yaml``
* add a coverage job to ``test.yaml`` that publishes ``coverage.json`` to the badges branch, and a coverage badge to ``README.rst``
* improve ``README.rst``
* correct ``release.txt`` to use ``CHANGELOG.rst`` and derive the release tag from ``ofiber.__version__``
* update ``citation.yaml`` from the triggering release and grant write permission for its commit
* install and verify the built wheel and release tag before ``pypi.yaml`` publishes
* build Sphinx documentation with warnings as errors in ``test.yaml``
* check committed notebook outputs against executed results in ``test_all_notebooks.py``
* install PyYAML in ``test.yaml`` and ``pypi.yaml`` for the citation regression tests
* require Python 3.15 test results in ``test.yaml`` and ``pypi.yaml`` now that 3.15 is stable
* remove Python 3.14 from CI tests and use 3.15 for the remaining workflow jobs
* clarify version and all-version Zenodo DOIs in ``CITATION.cff`` and ``README.rst``
* remove the notebook execution job from ``test.yaml``

1.0.1 (2026-10-07)
------------------
* fix ``FF_polar_irradiance_x()`` underestimating the azimuthal integral by a factor of two for ell = 0
* verify far-field azimuthal integrals against numerical quadrature for zero and nonzero mode orders
* fold negative ell to abs(ell) in ``_FF_polar_x()`` so ``FF_irradiance_x()`` and ``FF_polar_irradiance_x()`` give the same far field for -ell and ell
* verify the ``_FF_polar_x()`` radial factor (Chen eq. 10.13) against a numerical Hankel transform of ``LP_radial_field()``

1.0.0 (2026-07-30)
------------------
* migrate Makefile to a uv-first workflow with shared RUN wrappers and no .venv/.ready bootstrap prerequisite
* add RM/RMR cleanup variables and replace hardcoded rm cleanup commands
* raise package Python support metadata to 3.10 through 3.14 and update docs/lite dependency ranges
* update CI/runtime Python defaults to 3.14 and the test matrix to 3.10 and 3.14
* add release dates to each changelog heading using release or tag dates
* fix missing += in ``_d2_sellmeier`` so ``d2n()`` sums all three Sellmeier terms again
* restore the full Schott names of 44 glasses that were truncated to six characters
* ``find_glass()`` prefers an exact name and raises ValueError instead of quietly returning SiO2
* add unit tests for ``refraction.py``
* ``make test`` runs the unit tests instead of doing nothing
* add ``make coverage`` to report unit test coverage of the package in the terminal
* add ``make update-notebooks`` to format the docs notebooks with black and re-execute them in place
* share ``NB_TIMEOUT`` between note-test and update-notebooks
* fix ``first_derivative()`` appending its padding value in the wrong place and dividing by a negative step
* add unit tests for ``graded_index.py``
* fix ``power_law_profile()`` so a scalar radius outside the core also returns the cladding index
* export ``ray_delay()`` from the package, previously called ``velocity()`` and missing from ``__all__``
* fix the material dispersion of ``ray_delay()``, which did not reduce to the plain form at zero dispersion
* add a ``profile_dispersion`` argument to ``ray_delay()`` so the delay-equalising exponent comes out at q = 2 - 2P
* fix ``__all__`` in ``cylinder_step.py``, misspelled ``_all_``, which leaked np, plt, scipy and special into ofiber
* add unit tests for ``cylinder_step.py``
* fix integer arrays of V, ell or em returning zeros from ``LP_mode_value()``, ``PetermannW()``, ``V_d2bV_by_V()``, ``bending_loss_db()`` and ``FF_node_polar_angle()``
* fix the em check in ``LP_mode_value()`` and ``FF_node_polar_angle()`` raising on an array, which made the em branch unreachable
* correct the accuracy range in the ``V_d2bV_by_V_Approx()`` docstring, 1% holds for 1.35<V<2.08 rather than 1.4<V<2.4
* fix ``TE_planar_parabolic_field()`` calling np.math.factorial, removed in numpy 2.0
* fix ``parabolic_propagation_constants()`` counting modes with an unrelated formula and passing a float to np.empty
* add unit tests for ``planar_parabolic.py``
* add unit tests for ``planar_step.py``
* fix ``TE_field()`` and ``TM_field()`` returning a flat field for a mode the waveguide cannot guide, nan is now returned
* fix ``TE_propagation_constant()`` and ``TM_propagation_constant()`` raising TypeError on a scalar V
* fix integer arrays of V returning zeros from ``TE_propagation_constant()`` and ``TM_propagation_constant()``
* correct the TM signatures in the ``planar_step`` docstring and label them magnetic rather than electric
* fix the symmetric branch of the mode plots being drawn every pi/2 instead of every pi
* fix ``TM_mode_plot()`` scaling its x axis by ``(n1/n2)**2``, xi never exceeds V/2
* ``V_d2bV_by_V()`` returns nan rather than 0 for an unguided mode, since 0 is a legal value
* document that ``FF_node_polar_angle()`` returns ``k*a*sin(theta)``, not the polar angle itself
* correct the ``Dispersion()`` docstring, it returns material and waveguide dispersion but not their sum
* correct the ``glass()`` docstring, which referenced a nonexistent ``ofiber.glass_index`` and inverted ``find_glass`` and ``glass_name``
* correct ``LP_mode_value()`` pointing at itself instead of ``_LP_mode_value`` for the calculation details
* correct the ``cutoff_wavelength()`` docstring, the default is the LP11 cutoff and LP01 has no cutoff at all
* add ``V_parameter()`` to the basics docstring, drop the duplicated ``critical_angle`` entry and stray colons
* describe m in ``R_par()``, ``R_per()`` and ``R_unpolarized()`` as the relative index of the two media
* fix ``R_par()``, ``R_per()`` and ``R_unpolarized()`` returning nan past the critical angle instead of total reflection
* add unit tests for ``basics.py``
* note in the noise docstrings that I0 is the post-gain current for ``shot_noise`` but the primary one for ``best_APD_gain``
* correct the ``thermal_min_power()`` summary, it reaches the requested signal-to-noise ratio rather than one
* list the noise functions in the module docstring and explain Np in ``quantum_min_power()``
* use scipy.constants in ``noise.py`` instead of four-digit values for q, k, h and c, matching the rest of the package
* replace the 4.34 and 4.343 dB conversions in ``cylinder_step.py`` with an exact 10/ln(10), they disagreed with each other
* use ``scipy.constants.speed_of_light`` rather than 3e8 in ``1-Refractive-Index.ipynb``
* default q to np.inf in ``Waveguide_Dispersion()`` and ``Dispersion()``, replacing the 1e20 stand-in for a step index fiber
* correct the accuracy claim for approx=True in ``Waveguide_Dispersion()``, the error peaks near 6% at V=2.44
* list the functions in the dispersion module docstring and note where the silica material zero falls
* add unit tests for ``dispersion.py``, completing 100% statement and branch coverage of the package
* build Delta and V in ``Waveguide_Dispersion()`` from the basics routines instead of repeating their formulas
* run the unit tests in CI rather than only pip check, and execute every notebook in a second job
* test on ubuntu, macos and windows in CI, forcing the Agg matplotlib backend so headless runners agree
* require the tests to pass before the pypi workflow publishes a release
* drop the package-wide automodapi from ``docs/ofiber.rst``, which documented every function a second time
* accept q=np.inf in ``esi_Delta()``, ``esi_radius()`` and ``esi_V_parameter()`` so dispersion and basics share one step-index sentinel
* raise RuntimeError rather than StopIteration when the far-field node search finds no sign change
* fix an RST substitution error from writing ``|x|`` in the ``power_law_profile()`` docstring
* add a black-check target that reports formatting without rewriting files
* add a lint target that runs black, ruff, pylint, rstcheck and yamllint, and have rcheck defer to it
* run ``make lint`` in CI as its own job, using the official astral-sh/setup-uv action with caching
* update the CI actions, checkout v4 to v7 and setup-python v5 to v7
* reformat with black, which had drifted in six files
* add unit tests for ``noise.py``

0.9.1 (2026-01-14)
------------------
* remove ``requirements*.txt``, all deps in ``pyproject.toml``
* use ``np.trapezoid()``
* version info only in ``__init__.py``
* update readthedocs configuration
* update ``docs/conf.py``
* update github action to publish to pypi
* fix pylint warnings in ``update_citation.py``
* move ``jupyter_lite_config.json`` to ofiber folder
* update zenodo url

0.9.0 (2025-11-18)
------------------
* support for jupyterlite
* use ``pyproject.toml`` and ``requirements-dev.txt``
* better citation
* normalizing code formatting with black

0.8.1 (2024-05-05)
------------------
* Implemented ``FF_node_polar_angle`` (@matt8s)
* Added ``FF_node_polar_angle()`` example to ``9-Far-field-irradiance.ipynb`` (@matt8s)
* Modified ``_FF_polar_x`` to take argument kasin (@matt8s)
* Improved configuration for ruff linting tool
* Edited Jupyter notebooks
* Added images and improved README

0.8.0 (2024-02-13)
------------------
* add functions for far-field irradiance (thanks @matt8s)
* improve calc of b for cylindrical step fibers for large V
* add new notebook for far-field irradiance
* enable use of arrays in ``cylinder_step.LP_mode_value()``

0.7.1 (2023-09-21)
------------------
* fix long-description for pypi

0.7.0 (2023-09-21)
------------------
* better handling of propagation factor b
* add import boilerplate needed for Jupyterlite
* Makefile packaging for Jupyterlite file
* use ``__version__`` and other dunders
* flake8 now passes
* fix various docstrings
* readthedocs fixes
* ruff support
* add erbium fiber doc
* clean up notebooks
* add copyright stuff
* add .github actions
* update badges
* conda support

v0.6.2 (2021-08-06)
-------------------
* create pure python packages
* include wheel file
* package as python3 only

v0.6.1 (2021-03-26)
-------------------
* add colab and binder badges
* improve docs
* rename dispersion api
* start using more descriptive names in notebooks

v0.6.0 (2021-01-05)
-------------------
* improve ``help()``
* improve sphinx docs
* new names

v0.5.0 (2020-05-25)
-------------------
* sphinx docs
* reorganize and improve docs
* add lint target to Makefile
* add rcheck target to Makefile

v0.4.0 (2020-01-22)
-------------------
* improve packaging
* add some documentation
* more glasses
* more functions

v0.3.0 (2018-03-12)
-------------------
* add ``basics.py``
* add documentation for functions

v0.2.1 (2018-03-05)
-------------------
* fix typo

v0.2.0 (2018-03-05)
-------------------
* Add ``noise.py``
* Improve packaging

v0.1.0 (2018-02-26)
-------------------
* Initial release
