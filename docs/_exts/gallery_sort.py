"""Sort key for Sphinx-Gallery examples (``docs/conf.py``, ``sphinx_gallery_conf["within_subsection_order"]``)."""

from __future__ import annotations

import re


def example_number(filename: str) -> tuple[float, float, str]:
    """
    Order gallery examples by their numeric prefix so that ``1.2`` sorts before ``1.10``.

    Parameters
    ----------
    filename : str
        The file name of the example, beginning with ``<section>.<number>`` (e.g. ``1.2-solar_impact.py``).

    Returns
    -------
    tuple[float, float, str]
        The section number, example number, and file name; files without a numeric prefix sort after numbered ones.
    """
    match = re.match(r"(\d+)\.(\d+)", filename)
    if match is None:
        return (float("inf"), float("inf"), filename)
    return (int(match.group(1)), int(match.group(2)), filename)
