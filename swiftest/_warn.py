"""
Warnings attributed to the caller's code: the frame reported is the first one outside the swiftest package, however
deeply the warning was raised inside it.
"""

from __future__ import annotations

import sys
import warnings
from pathlib import Path
from types import FrameType

_PACKAGE_DIR = Path(__file__).resolve().parent


def warn(message: str, category: type[Warning] = UserWarning) -> None:
    """
    Issue a warning that points at the first caller outside the swiftest package.

    Parameters
    ----------
    message : str
        The warning text.
    category : type of Warning, default UserWarning
        The warning class.
    """
    frame: FrameType | None = sys._getframe(0)
    level = 1
    while frame is not None and Path(frame.f_code.co_filename).resolve().is_relative_to(_PACKAGE_DIR):
        frame = frame.f_back
        level += 1
    warnings.warn(message, category, stacklevel=level)
