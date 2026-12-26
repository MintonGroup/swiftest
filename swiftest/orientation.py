"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.

The orientation of a rigid body: conversions between Swiftest's attitude quaternions and SciPy rotations, the frame of
a body's principal axes, and the moments of inertia of an ellipsoid.

Swiftest stores a body's ``attitude`` as a unit quaternion ``(q0, q1, q2, q3)``, scalar first, that takes vectors in the
body's principal frame to the inertial frame. :class:`scipy.spatial.transform.Rotation` puts the scalar last. The
functions here convert between the two, so that a rotation never has to be built from reordered components by hand.
"""

from __future__ import annotations

import numpy as np
import numpy.typing as npt
from scipy.spatial.transform import Rotation

__all__ = ["Ip_from_ellipsoid", "attitude_from_rotation", "principal_axes_from_attitude", "rotation_from_attitude"]


def attitude_from_rotation(rotation: Rotation) -> npt.NDArray[np.float64]:
    """
    The Swiftest attitude quaternion of a rotation from a body's principal frame to the inertial frame.

    Parameters
    ----------
    rotation : scipy.spatial.transform.Rotation
        One rotation or a stack of them. The columns of ``rotation.as_matrix()`` are the body's principal axes in the
        inertial frame.

    Returns
    -------
    numpy.ndarray
        The quaternion ``(q0, q1, q2, q3)``, scalar first, of shape (4,) for one rotation or (n, 4) for a stack.
    """
    if not isinstance(rotation, Rotation):
        raise TypeError(f"Expected a scipy Rotation, not {type(rotation).__name__}")
    return np.roll(rotation.as_quat(), 1, axis=-1)


def rotation_from_attitude(attitude: npt.ArrayLike) -> Rotation:
    """
    The SciPy rotation of Swiftest attitude quaternions.

    Parameters
    ----------
    attitude : array-like of float, shape (4,) or (n, 4)
        Quaternions ``(q0, q1, q2, q3)``, scalar first, as Swiftest stores them.

    Returns
    -------
    scipy.spatial.transform.Rotation
        One rotation, or a stack of n.

    Raises
    ------
    ValueError
        If the quaternions are not of shape (4,) or (n, 4), or one is not finite (a body without an attitude).
    """
    q = np.asarray(attitude, dtype=np.float64)
    if q.shape[-1:] != (4,) or q.ndim > 2:
        raise ValueError(f"attitude must have shape (4,) or (n, 4), not {q.shape}")
    if not np.all(np.isfinite(q)):
        raise ValueError("An attitude is not finite: the body has no attitude at that time")
    return Rotation.from_quat(np.roll(q, -1, axis=-1))


def principal_axes_from_attitude(attitude: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """
    A body's principal axes in the inertial frame, from its attitude quaternions.

    Parameters
    ----------
    attitude : array-like of float, shape (..., 4)
        Quaternions ``(q0, q1, q2, q3)``, scalar first. They need not be normalized; a quaternion that is not finite
        gives NaN axes.

    Returns
    -------
    numpy.ndarray, shape (..., 3, 3)
        ``axes[..., k, :]`` is principal axis k (x, y, z of the body frame) in inertial coordinates: the rows are the
        columns of the rotation matrix.
    """
    q = np.asarray(attitude, dtype=np.float64)
    if q.shape[-1] != 4:
        raise ValueError(f"attitude must have 4 components in its last dimension, not {q.shape[-1]}")
    q = q / np.linalg.norm(q, axis=-1, keepdims=True)
    w, x, y, z = np.moveaxis(q, -1, 0)
    axes = np.stack(
        [
            np.stack([1 - 2 * (y * y + z * z), 2 * (x * y + w * z), 2 * (x * z - w * y)], axis=-1),
            np.stack([2 * (x * y - w * z), 1 - 2 * (x * x + z * z), 2 * (y * z + w * x)], axis=-1),
            np.stack([2 * (x * z + w * y), 2 * (y * z - w * x), 1 - 2 * (x * x + y * y)], axis=-1),
        ],
        axis=-2,
    )
    return axes


def Ip_from_ellipsoid(a: float, b: float, c: float, radius: float | None = None) -> npt.NDArray[np.float64]:  # noqa: N802
    """
    The principal moments of inertia of a homogeneous ellipsoid, normalized as Swiftest's ``Ip``.

    Parameters
    ----------
    a, b, c : float
        The semi-axes along the body's x, y and z principal axes.
    radius : float, optional
        The radius the body has in the simulation, in the units of the axes. Defaults to the radius of the sphere of
        the same volume, :math:`(abc)^{1/3}`.

    Returns
    -------
    numpy.ndarray, shape (3,)
        The moments about the x, y and z axes divided by :math:`m R^2`: :math:`(b^2 + c^2) / 5 R^2`,
        :math:`(a^2 + c^2) / 5 R^2` and :math:`(a^2 + b^2) / 5 R^2`.
    """
    a, b, c = (float(v) for v in (a, b, c))
    if min(a, b, c) <= 0:
        raise ValueError("The semi-axes must be positive")
    radius = (a * b * c) ** (1.0 / 3.0) if radius is None else float(radius)
    if radius <= 0:
        raise ValueError("radius must be positive")
    return np.array([b * b + c * c, a * a + c * c, a * a + b * b]) / (5.0 * radius**2)
