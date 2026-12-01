import math
import unittest

import numpy as np

from colebrook_clamond import f_clamond


class TestClamondImplementation(unittest.TestCase):
    def test_scalar_returns_float_and_satisfies_colebrook(self):
        Re = 7.0e5
        K = 0.01
        f = f_clamond(Re, K, iters=2)

        self.assertIsInstance(f, float)
        self.assertGreater(f, 0.0)

        residual = (
            1.0 / math.sqrt(f)
            + 2.0 * math.log10(K / 3.7 + 2.51 / (Re * math.sqrt(f)))
        )
        self.assertLess(abs(residual), 1.0e-10)

    def test_vectorized_inputs(self):
        Re = np.array([3.0e3, 7.0e5, 1.0e7])
        K = 0.01
        f = f_clamond(Re, K, iters=2)

        self.assertIsInstance(f, np.ndarray)
        self.assertEqual(f.shape, Re.shape)
        self.assertTrue(np.all(np.isfinite(f)))
        self.assertTrue(np.all(f > 0.0))

    def test_broadcasting(self):
        Re = np.array([[1.0e4], [1.0e5]])
        K = np.array([0.0, 1.0e-4, 1.0e-2])
        f = f_clamond(Re, K, iters=2)

        self.assertEqual(f.shape, (2, 3))
        self.assertTrue(np.all(np.isfinite(f)))
        self.assertTrue(np.all(f > 0.0))

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            f_clamond(0.0, 0.01)
        with self.assertRaises(ValueError):
            f_clamond(1.0e5, -0.01)
        with self.assertRaises(ValueError):
            f_clamond(1.0e5, 0.01, iters=-1)


if __name__ == "__main__":
    unittest.main()
