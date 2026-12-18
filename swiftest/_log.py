"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

Progress and informational messages.

Every message is logged at INFO on the ``"swiftest"`` logger, so it can be shown, filtered or redirected with the
standard :mod:`logging` configuration. With ``verbose`` (the Simulation default), a message is also printed to standard
output, as Swiftest always has, unless the logging configuration already shows it.
"""

import logging

logger = logging.getLogger("swiftest")
logger.addHandler(logging.NullHandler())


def _shown_by_logging() -> bool:
    """True if a handler the user configured shows INFO messages from the swiftest logger."""
    if not logger.isEnabledFor(logging.INFO):
        return False
    current: logging.Logger | None = logger
    while current is not None:
        for handler in current.handlers:
            if not isinstance(handler, logging.NullHandler) and handler.level <= logging.INFO:
                return True
        if not current.propagate:
            break
        current = current.parent
    return False


def info(message: str, verbose: bool = True) -> None:
    """Log ``message`` at INFO, and with ``verbose`` print it unless logging already shows it."""
    logger.info(message)
    if verbose and not _shown_by_logging():
        print(message)
