import unittest
import numpy as np
from forecast import scales, retained, residual


class Forecast(unittest.TestCase):
    def test_units(self):
        period, alpha = scales(1, 5)
        self.assertAlmostEqual(period, 2.5)
        self.assertAlmostEqual(alpha, 51.3, delta=0.05)

    def test_invalid(self):
        with self.assertRaises(ValueError):
            scales(-1, 1)

    def test_projection(self):
        x = np.column_stack([np.ones(6), np.arange(6)])
        np.testing.assert_allclose(residual(x[:, 1], x), 0, atol=1e-12)

    def test_long_arc(self):
        self.assertTrue(0 < retained(10) < retained(1) <= 1)
