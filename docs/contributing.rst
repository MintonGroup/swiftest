.. _contributing:

***************************
Contributing to Swiftest
***************************

.. note::

    This document is a work in progress.  It is not yet complete.

Overview
========

TBD

Running the CI checks locally
=============================

Every pull request to ``main`` runs the GitHub Actions workflows in ``.github/workflows``, which take 15 to 30 minutes.
``buildscripts/ci_local.sh`` runs the same jobs on your own machine first: natively on macOS, and in Docker for Linux.
It is written for an Apple silicon Mac with `Docker <https://www.docker.com/products/docker-desktop/>`__ running and
`uv <https://docs.astral.sh/uv/>`__ installed.

.. code-block:: bash

   # Lint, then the test suite on the development build (.venv) with 1, 2 and all OpenMP threads, then on an
   # oversubscribed machine (more pytest workers than cores)
   buildscripts/ci_local.sh

   # Every job CI runs except Windows: also the macOS and Linux aarch64 wheels, LLVM Flang, Coarrays and the sdist
   buildscripts/ci_local.sh full

   # Individual jobs, and every Python version CI builds wheels for
   buildscripts/ci_local.sh wheel-linux-aarch64 flang --all-pythons

Run ``buildscripts/ci_local.sh --help`` for the job list. Each job writes its output to ``build/ci-local/logs/<job>.log``,
and the script prints a summary at the end. Which job catches what:

- ``pytest`` catches results that depend on the number of OpenMP threads; the wheels are tested with
  ``OMP_NUM_THREADS=1``, while a development machine usually runs with all its cores.
- ``stress`` catches tests that depend on timing or machine load. CI runners have only 2 to 4 cores and run 2 to 4 test
  workers at once.
- The wheel jobs build with ``cibuildwheel``, at the version the workflow pins and with the settings in
  ``pyproject.toml``. They install each wheel into a clean environment and run the full suite on it, as CI does. The
  Linux containers are pinned to 4 CPUs, like the CI runners. The macOS job also checks the wheels' deployment target
  and linkage. It needs the pinned gfortran in ``/usr/local/gfortran``; the job prints where to get it if it is
  missing.
- ``flang``, ``coarray`` and ``sdist`` run the same scripts as their workflows (``buildscripts/ci/``), so a change to one
  is a change to both. conda-forge has no LLVM Flang for Linux on arm64, so on an Apple silicon Mac the ``flang`` job
  runs in an emulated x86_64 container, at about half speed.

Windows wheels are x64 only and still need CI or a Windows x64 machine. To lint before every commit, enable the
pre-commit hooks once with ``uvx pre-commit install``.
