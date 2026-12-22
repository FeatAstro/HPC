"""Ohm's law, the two terms that move the magnetic field with the plasma: -u x B and the Hall term j x B / n.
Each is checked on a case simple enough to compute by hand."""
import math
import unittest

import numpy as np

from common import pic


def uniform_plasma(grid):
    """Density 1, at rest."""
    moments = pic.Moments(grid)
    moments.density = np.ones(grid.nx)
    return moments


class TestOhm(unittest.TestCase):

    def test_plasma_moving_across_a_magnetic_field_feels_minus_u_cross_B(self):
        """A conductor moving at velocity u through a magnetic field B feels the electric field E = -u x B
        (as a wire moved past a magnet). Here u = (0, 1, 0) and B = (1, 0, 0), so E = (0, 0, 1)
        exactly, everywhere."""
        grid = pic.Grid(nx=8, dx=1.0)
        moments = uniform_plasma(grid)
        moments.bulk_velocity.y = np.ones(grid.nx)
        B = pic.VectorField(grid)
        B.x = np.ones(grid.nx)

        E = pic.ohm(moments, B, grid, pic.PlasmaParameters())
        print(f"\n  largest |Ex|, |Ey|, |Ez - 1|: {np.abs(E.x).max()}, {np.abs(E.y).max()}, "
              f"{np.abs(E.z - 1.0).max()}, expected 0, 0, 0", end="")
        self.assertTrue(np.all(E.x == 0.0) and np.all(E.y == 0.0) and np.all(E.z == 1.0))

    def test_current_across_a_magnetic_field_gives_the_hall_field(self):
        """A plasma at rest, density n = 1, in B = (1, sin x, 0). The field varies, so by Ampere's law a
        current flows: jz = dBy/dx = cos x. This current, carried by the electrons across Bx, gives
        the Hall field E = j x B / n, whose y component is Ey = jz Bx / n = cos x. On the grid the
        derivative is centred, so the largest error should be dx^2 / 24."""
        grid = pic.Grid(nx=64, dx=2.0 * math.pi / 64)
        nodes = np.arange(grid.nx) * grid.dx
        cell_centres = nodes + 0.5 * grid.dx  # By lives at the cell centres, Ey on the nodes
        B = pic.VectorField(grid)
        B.x = np.ones(grid.nx)
        B.y = np.sin(cell_centres)

        E = pic.ohm(uniform_plasma(grid), B, grid, pic.PlasmaParameters())
        error = np.max(np.abs(E.y - np.cos(nodes)))
        print(f"\n  largest |Ey - cos x| = {error:.2e}, expected dx^2/24 = {grid.dx**2 / 24:.2e}", end="")
        self.assertLess(error, grid.dx**2 / 12)


if __name__ == "__main__":
    unittest.main()
