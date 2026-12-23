"""Reference rotations and fields shared by the tests of rigid-body rotation (#291)."""

import numpy as np

# 4-pi normalization of the degree-2 coefficients C20, C21, C22 (the sine terms share those of their order)
NORM2 = np.sqrt([5.0, 5.0 / 3, 5.0 / 12])


def quat_mul(p, q):
    """The product of two quaternions (q0, q1, q2, q3)."""
    return np.array(
        [
            p[0] * q[0] - p[1:] @ q[1:],
            *(p[0] * q[1:] + q[0] * p[1:] + np.cross(p[1:], q[1:])),
        ]
    )


def quat_matrix(q):
    """The rotation matrix of a unit quaternion (q0, q1, q2, q3)."""
    q0, q1, q2, q3 = q
    return np.array(
        [
            [1 - 2 * (q2**2 + q3**2), 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
            [2 * (q1 * q2 + q0 * q3), 1 - 2 * (q1**2 + q3**2), 2 * (q2 * q3 - q0 * q1)],
            [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), 1 - 2 * (q1**2 + q2**2)],
        ]
    )


def c_lm_from_tensor(inertia, lmax=2):
    """A 4-pi normalized field whose degree-2 terms are those of an inertia tensor per M R^2 (MacCullagh's formula)."""
    t = inertia - np.trace(inertia) / 3 * np.eye(3)
    c_lm = np.zeros((2, lmax + 1, lmax + 1))
    c_lm[0, 0, 0] = 1.0
    c_lm[0, 2, 0] = -1.5 * t[2, 2] / NORM2[0]
    c_lm[0, 2, 1] = -t[0, 2] / NORM2[1]
    c_lm[1, 2, 1] = -t[1, 2] / NORM2[1]
    c_lm[0, 2, 2] = (t[1, 1] - t[0, 0]) / 4 / NORM2[2]
    c_lm[1, 2, 2] = -t[0, 1] / 2 / NORM2[2]
    return c_lm
