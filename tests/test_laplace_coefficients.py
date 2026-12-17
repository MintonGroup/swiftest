"""
Copyright 2026 - David Minton.

This file is part of Swiftest.
Swiftest is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
Swiftest is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with Swiftest.
If not, see: https://www.gnu.org/licenses.
"""

import subprocess
import sys
import unittest
import warnings

import numpy as np
from scipy.integrate import IntegrationWarning, quad

from swiftest import core


def _quad(f):
    # quad warns of roundoff when the integral is far smaller than the integrand (high j, small alpha); the tolerance
    # of the tests allows for it
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", IntegrationWarning)
        return quad(f, 0.0, np.pi, limit=2000, epsabs=0.0, epsrel=1e-13)[0] * 2.0 / np.pi


def laplace_reference(alpha, s, j, n):
    """
    The Laplace coefficient b_s^(j)(alpha) (Murray & Dermott 1999, eq. 6.67) or its first or second derivative in alpha,
    by quadrature of the defining integral.
    """

    def integrand(p):
        D = 1.0 - 2.0 * alpha * np.cos(p) + alpha**2
        u = 2.0 * alpha - 2.0 * np.cos(p)
        if n == 0:
            g = D**-s
        elif n == 1:
            g = -s * u * D ** -(s + 1)
        else:
            g = s * (s + 1) * u**2 * D ** -(s + 2) - 2.0 * s * D ** -(s + 1)
        return np.cos(j * p) * g

    return _quad(integrand)


class TestLaplaceCoefficients(unittest.TestCase):
    def test_against_quadrature(self):
        """
        Both series (F below alpha = 0.9, G above it) and the first two derivatives match the integral.
        """
        for alpha in (0.1, 0.3, 0.6, 0.85, 0.92, 0.95, 0.99):
            for s in (0.5, 1.5, 2.5):
                for j in (0, 1, 2, 5):
                    for n in (0, 1, 2):
                        with self.subTest(alpha=alpha, s=s, j=j, n=n):
                            value = core.laplace_coefficient(alpha, s, j, n)
                            reference = laplace_reference(alpha, s, j, n)
                            self.assertLess(abs(value - reference), 1e-9 * abs(reference))

    def test_negative_order(self):
        """
        b_s^(-j) = b_s^(j) (Murray & Dermott 1999, eq. 6.69), including for the derivatives.
        """
        for alpha in (0.5, 0.95):
            for n in (0, 1, 2):
                with self.subTest(alpha=alpha, n=n):
                    self.assertEqual(core.laplace_coefficient(alpha, 1.5, -2, n), core.laplace_coefficient(alpha, 1.5, 2, n))

    def test_g_series_derivative_of_order_zero_returns(self):
        """
        The derivative of b^(0) near alpha = 1 recurses to b^(-1). It once divided by zero there and never returned.
        """
        code = "from swiftest import core; print(core.laplace_coefficient(0.92, 0.5, 0, 1))"
        result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=60, check=True)
        self.assertAlmostEqual(float(result.stdout), laplace_reference(0.92, 0.5, 0, 1), delta=1e-9)


if __name__ == "__main__":
    unittest.main()
