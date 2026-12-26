"""The grid: the derivatives from the nodes to the cell centres and back are centred, so second order in dx."""
import math
import os
import unittest

import matplotlib
import numpy as np

from common import pic

matplotlib.use("Agg")  # draws into a file, without opening a window
import matplotlib.pyplot as plt  # noqa: E402


def errors_at_cell_centres(cell_counts):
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


def errors_at_nodes(cell_counts):
    """Largest error of the derivative of sin(x), taken from the cell centres to the nodes."""
    dx, errors = [], []
    for nx in cell_counts:
        grid = pic.Grid(nx=nx, dx=2.0 * math.pi / nx)
        nodes = np.arange(nx) * grid.dx
        cell_centres = nodes + 0.5 * grid.dx
        derivative = pic.derivative_at_nodes(np.sin(cell_centres), grid)
        dx.append(grid.dx)
        errors.append(np.max(np.abs(derivative - np.cos(nodes))))
    return np.array(dx), np.array(errors)


def fitted_slope(x, y):
    """Slope of log(y) against log(x): the power p in y ~ x^p."""
    return np.polyfit(np.log(x), np.log(y), 1)[0]


def plot_errors(dx, errors, file_name):
    """The measured errors against dx on log scales, with the expected dx^2 / 24."""
    plt.figure()
    plt.loglog(dx, errors, "o", label="measured")
    plt.loglog(dx, dx**2 / 24, "k--", label=r"$dx^2 / 24$ (expected for sin x)")
    plt.xlabel("dx")
    plt.ylabel("largest error")
    plt.legend()
    plt.savefig(os.path.join(os.path.dirname(__file__), file_name))
    plt.close()


class TestDerivative(unittest.TestCase):

    def test_derivative_at_cell_centres_error_falls_as_dx_squared(self):
        """For sin(x), the largest error of a centred derivative is dx^2 / 24."""
        cell_counts = [16, 32, 64, 128]
        dx, errors = errors_at_cell_centres(cell_counts)
        slope = fitted_slope(dx, errors)
        plot_errors(dx, errors, "derivative_at_cell_centres.png")
        print(f"\n  error ~ dx^{slope:.3f}, expected dx^2", end="")
        self.assertAlmostEqual(slope, 2.0, delta=0.05)

    def test_derivative_at_nodes_error_falls_as_dx_squared(self):
        """The same derivative in the other direction, from the cell centres to the nodes."""
        cell_counts = [16, 32, 64, 128]
        dx, errors = errors_at_nodes(cell_counts)
        slope = fitted_slope(dx, errors)
        plot_errors(dx, errors, "derivative_at_nodes.png")
        print(f"\n  error ~ dx^{slope:.3f}, expected dx^2", end="")
        self.assertAlmostEqual(slope, 2.0, delta=0.05)


if __name__ == "__main__":
    unittest.main()
