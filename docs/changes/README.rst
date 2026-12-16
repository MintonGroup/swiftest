Changelog fragments
===================

Each pull request describes its user-visible changes in one or more files here instead of editing
``docs/whats-new.rst``, so that pull requests never conflict over the changelog. Name a fragment
``+<short-name>.<type>.rst``, where ``<type>`` is one of ``feature``, ``breaking``, ``bugfix``, ``performance``,
``doc`` and ``internal``, and write one entry in it, as reStructuredText, without the leading ``-``. At release,
``towncrier build --version X.Y.Z`` moves the fragments into ``docs/whats-new.rst``. See ``docs/contributing.rst``.
