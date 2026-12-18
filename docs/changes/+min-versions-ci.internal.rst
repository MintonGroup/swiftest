A CI job runs the test suite on Python 3.11 with every dependency at its lower bound, as ``tools/min_versions.py``
reads them from ``pyproject.toml``; a test checks that every dependency has one.
