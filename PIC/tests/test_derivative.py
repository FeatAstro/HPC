"""The grid: the derivative from the nodes to the cell centres is centred, so second order in dx."""
import math
import unittest

import numpy as np

from common import pic


def derivative_errors(cell_counts):
    """Largest error of the derivative of sin(x), taken from the nodes to the cell centres."""
    dx, errors = [], []
    for nx in cell_counts:
        grid = pic.Grid(nx=nx, dx=2.0 * math.pi / nx)
        nodes = np.arange(nx) * grid.dx
        cell_centres = nodes + 0.5 * grid.dx
        derivative = pic.derivative_at_cell_centres(np.sin(nodes), grid)
        dx.append(grid.dx)
        errors.append(np.max(np.abs(derivative - np.cos(cell_centres))))
    return np.array(dx), np.array(errors)


def fitted_slope(x, y):
    """Slope of log(y) against log(x): the power p in y ~ x^p."""
    return np.polyfit(np.log(x), np.log(y), 1)[0]


class TestDerivative(unittest.TestCase):

    def test_derivative_error_falls_as_dx_squared(self):
        """For sin(x), the largest error of a centred derivative is dx^2 / 24."""
        cell_counts = [16, 32, 64, 128]
        dx, errors = derivative_errors(cell_counts)
        slope = fitted_slope(dx, errors)
        print("\n  cells      dx      error   dx^2/24 (expected for sin x)", end="")
        for nx, step, error in zip(cell_counts, dx, errors):
            print(f"\n  {nx:5d}  {step:.4f}  {error:.2e}  {step**2 / 24:.2e}", end="")
        print(f"\n  error ~ dx^{slope:.3f}, expected dx^2", end="")
        self.assertAlmostEqual(slope, 2.0, delta=0.05)


if __name__ == "__main__":
    unittest.main()
