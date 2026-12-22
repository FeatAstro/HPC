"""OpenMP: sharing the particles between threads must not change the result."""
import math
import unittest

import numpy as np

from common import pic


def warm_protons(grid):
    """The same protons every time (same seed)."""
    return pic.maxwellian_protons(grid, 200, density=lambda x: 1.0, ux=lambda x: 0.0, uy=lambda x: 0.0,
                                  uz=lambda x: 0.0, temperature=lambda x: 1.0, seed=0)


def push_and_deposit(n_threads):
    pic.set_number_of_threads(n_threads)
    grid = pic.Grid(nx=64, dx=2.0 * math.pi / 64)
    fields = pic.Fields(grid)
    fields.B.z = np.ones(grid.nx)
    ions = warm_protons(grid)
    pic.push(ions, fields, grid, 0.1)
    return ions, pic.deposit(ions, grid)


class TestOpenMP(unittest.TestCase):

    def test_four_threads_give_the_result_of_one_thread(self):
        """push: each particle is computed by one thread only, so the result must be identical.
        deposit: the additions are done in another order, so the density may differ by rounding."""
        ions_1, moments_1 = push_and_deposit(n_threads=1)
        ions_4, moments_4 = push_and_deposit(n_threads=4)
        pic.set_number_of_threads(1)

        largest_position_change = np.abs(ions_4.x - ions_1.x).max()
        largest_density_change = np.abs(moments_4.density - moments_1.density).max()
        print(f"\n  push:    largest change of x between 1 and 4 threads: {largest_position_change}, expected 0"
              f"\n  deposit: largest change of the density: {largest_density_change:.1e}, expected rounding only",
              end="")
        self.assertEqual(largest_position_change, 0.0)
        self.assertLess(largest_density_change, 1e-12)


if __name__ == "__main__":
    unittest.main()
