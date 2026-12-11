.. module:: swiftest

Swiftest
========

Swiftest is a software packaged designed to model the long-term dynamical dynamics of n-body systems with a dominant central body, like the solar system. 


**Useful links**:
`Home <https://swiftest.readthedocs.io/en/latest/>`__ |
`Code Repository <https://github.com/MintonGroup/swiftest>`__ |
`Issues <https://github.com/MintonGroup/swiftest/issues>`__ |
`Discussions <https://github.com/MintonGroup/swiftest/discussions>`__ |
`Releases <https://github.com/MintonGroup/swiftest/releases>`__ |


.. important::

   **Upgrading from Swiftest prior to v2026.12.1 (NetCDF4)?**

   Swiftest v2026.12.1 replaced NetCDF4/HDF5 (``data.nc``, ``init_cond.nc``, ``collisions.nc``, ``encounters.nc``,
   ``ring.nc``) with a normalized Apache Arrow IPC dataset format (``data.swiftest/`` and ``init_cond.swiftest/``)
   and zero-copy Awkward Array + Vector analysis tools (see :doc:`user-guide/arrow-data-model`).

   To convert existing NetCDF4 simulations to Swiftest v2026.12.1+ (including updating ``param*.in`` for ``RESTART = T``
   and optionally reclaiming disk space by removing verified legacy ``.nc`` files), install the optional
   ``legacy`` extra and run ``swiftest-migrate``:

   .. code-block:: bash

      python -m pip install "swiftest[legacy]"

      # Preview what will be converted (no files modified)
      swiftest-migrate path/to/simdir --dry-run

      # Migrate a simulation in place (add --remove-legacy to delete verified .nc files)
      swiftest-migrate path/to/simdir --remove-legacy

      # Recursively migrate an entire directory tree of old simulations
      swiftest-migrate path/to/runs --recursive --remove-legacy

   Or from Python: ``swiftest.migrate_simulation("path/to/simdir", remove_legacy=True)``.
   See :ref:`migrating-legacy-netcdf` for full migration options, verification details, and copy-mode
   (``--out-dir``) usage.


.. grid:: 1 1 2 2
    :gutter: 2

    .. grid-item-card:: Getting started
        :img-top: _static/index_getting_started.svg
        :link: getting-started-guide/index
        :link-type: doc

        New to *swiftest*? Check out the getting started guides. They contain an
        introduction to *Swiftest's* main concepts and links to additional tutorials.

    .. grid-item-card::  User guide
        :img-top: _static/index_user_guide.svg
        :link: user-guide/index
        :link-type: doc

        The user guide provides in-depth information on the
        key concepts of Swiftest with useful background information and explanation.

    .. grid-item-card::  Example gallery
        :img-top: _static/index_gallery.svg
        :link: auto_examples/index
        :link-type: doc

        Explore complete, runnable example scripts covering Solar System dynamics,
        SyMBA + Fraggle fragmentation, non-Keplerian forces, and Ringmoons.

    .. grid-item-card::  API reference
        :img-top: _static/index_api_reference.svg
        :link: api
        :link-type: doc

        The reference guide contains a detailed description of the Swiftest API.
        The reference describes how the methods work and which parameters can
        be used. It assumes that you have an understanding of the key concepts.

    .. grid-item-card::  Developer guide
        :img-top: _static/index_contribute.svg
        :link: contributing
        :link-type: doc

        Saw a typo in the documentation? Want to improve existing functionalities?
        The contributing guidelines will guide you through the process of improving
        Swiftest.

.. toctree::
   :maxdepth: 2
   :hidden:
   :caption: For users

   Getting Started <getting-started-guide/index>
   User Guide <user-guide/index>
   Example Gallery <auto_examples/index>
   API Reference <api>

.. toctree::
   :maxdepth: 2
   :hidden:
   :caption: For developers/contributors

   Contributing Guide <contributing>
   What's New <whats-new>
   GitHub repository <https://github.com/MintonGroup/swiftest>

.. toctree::
   :maxdepth: 1
   :hidden:
   :caption: Community

   GitHub discussions <https://github.com/MintonGroup/swiftest/discussions>
