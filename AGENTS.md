# Repository Guidelines

## Project Structure & Module Organization
Python interfaces live under `lib/healpy`, organized by functionality (`pixelfunc.py`, `visufunc.py`, `rotator.py`, etc.). Cython and C++ performance kernels are in `src/` (e.g., `_pixelfunc.pyx`, `_healpy_sph_transform_lib.cc`). End-to-end tests sit in `test/`, with shared fixtures in `lib/healpy/conftest.py`. Documentation sources are in `doc/`. The build is driven by Meson (`meson.build`); vendored HEALPix, cfitsio, and libsharp sources are fetched on demand as Meson subprojects (see `subprojects/*.wrap`) when a suitable system installation is not found via `pkg-config`. Keep ancillary scripts in `bin/` and avoid introducing new top-level directories without discussion.

## Build, Test, and Development Commands
First install the build requirements (`meson`, `meson-python`, `cython`, `numpy`, `setuptools_scm`), since with `--no-build-isolation` pip no longer pulls them in; then install editable dependencies with `python -m pip install --no-build-isolation -e .[all,test]`. Produce a distribution bundle via `python -m build`. Run the full suite locally with `pytest --doctest-plus --doctest-cython --pyargs healpy && pytest test/`. To iterate on a single module, target the file: `pytest test/test_pixelfunc.py -k ring2nest`. Regenerate documentation using `make -C doc html`, which writes to `doc/.build/html`.

When working with `uv`, create the project environment with `uv venv && source .venv/bin/activate`. Install the core package via `uv pip install .` (or `uv pip install --no-editable .` if C extensions must be imported during tests). Pull in test extras with `uv pip install '.[test]'`. Run the standard suite using `uv run --no-editable --extra test pytest --doctest-plus --doctest-cython --pyargs healpy` followed by `uv run --no-editable --extra test pytest test/`.

## Coding Style & Naming Conventions
Follow PEP 8 with 4-space indentation and descriptive, lower_snake_case function names. Public APIs exported from `lib/healpy/__init__.py` should use concise, astronomy-friendly names; private helpers stay prefixed with `_`. Maintain NumPy-style docstrings, including clear parameter units. Cython modules should mirror existing naming (`_module.cpp`, `_module.pyx`) and keep the Python shim in `lib/healpy/`. When touching compiled code, match the brace and spacing conventions already present in the surrounding file.

## Testing Guidelines
Extend or create tests alongside code under `test/`, mirroring the module name (`test_pixelfunc.py` exercises `pixelfunc`). Prefer `pytest.mark.parametrize` for coverage over loops. New features should include doctest-ready examples so the `--doctest-plus` stage exercises them. When a change alters numerical tolerance, adjust the relevant assertion message and justify the threshold in a code comment. Keep optional dependencies (matplotlib, scipy) guarded with `pytest.importorskip`.

## Notebook Visualization Guidelines
When authoring comparison notebooks:
- Prefer `projview` over `mollview`.
- For side-by-side map comparisons, use a shared **linear** color scale across panels.
- Compute common `vmin`/`vmax` from all compared maps and round them to readable values before plotting.
- Include physical units on all plot axes, colorbars, and titles where applicable.
- For power-spectrum plots, use LaTeX labels and write multipoles with `\ell` (for example `$C_\\ell$` vs `$\ell$`).

## Commit & Pull Request Guidelines
Commits follow a short, imperative summary (`Fix query_disc strip for NEST`). Group related file changes together and update `CHANGELOG.rst` for user-visible behavior. Before opening a pull request, rerun the full pytest matrix and document output or screenshots for visual routines. Create and manage PRs via the GitHub CLI (`gh pr create`, `gh pr status`) so reviewers get a consistent template. Reference related issues with GitHub keywords, describe the scientific motivation, and mention any doc or data updates. Maintain PRs in sync with `main` to avoid stale generated C files.

**Never push directly to `main` without explicit user approval.** Always show the proposed changes and ask for confirmation before pushing to any protected branch.

## CI Workflows
- **Tests** (`.github/workflows/tests.yml`): Runs on every push to `main`, on pull requests, and weekly on a Tuesday schedule. Installs healpy in editable mode (`pip install --no-build-isolation -e ".[test]"`) and runs doctests plus the test suite. Matrix: Python 3.11–3.15 on ubuntu-latest, Python 3.12 on macos-latest, plus one ubuntu job with the astropy pre-release (`continue-on-error: true`); Windows is disabled pending mesonbuild/meson-python#940. Uses ccache to speed up C++ recompilation on repeat runs (~2 min per Linux job and ~6 min on macOS with ccache hits).
- **Build & Publish** (`.github/workflows/cibuildwheel.yml`): Builds source dist and binary wheels for multiple platforms. Runs cibuildwheel smoke tests inside each wheel. Publishes to PyPI on GitHub release.

## Release Process
Follow the checklist in `RELEASE.md` for tagging, wheel builds, and PyPI uploads. Confirm CI artifacts match the documented version bump and update communication channels as described there.
