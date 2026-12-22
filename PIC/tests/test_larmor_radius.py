"""The push of one ion: an ion turning in a magnetic field has the Larmor radius r_L = m v / (q B)."""
import math
import unittest

import numpy as np

from common import pic


def larmor_orbit(m, steps_per_turn=200):
    """One ion (q = 1, mass m, speed 1) in B = 1 along z, pushed for one turn (period 2 pi m).
    Returns its positions x, measured from the middle of the orbit."""
    grid = pic.Grid(nx=10, dx=10.0)  # a box much larger than the orbits
    fields = pic.Fields(grid)
    fields.B.z = np.ones(grid.nx)
    ion = pic.Population(q=1.0, m=m)
    ion.x, ion.vx, ion.vy, ion.vz, ion.w = [50.0], [1.0], [0.0], [0.0], [1.0]

    x = [ion.x[0]]
    for step in range(steps_per_turn):
        pic.push(ion, fields, grid, 2.0 * math.pi * m / steps_per_turn)
        x.append(ion.x[0])
    x = np.array(x)
    return x - (x.max() + x.min()) / 2.0


class TestLarmorRadius(unittest.TestCase):

    def test_larmor_radius_grows_with_mass(self):
        """Here q = v = B = 1, so r_L = m."""
        for m in (1.0, 4.0, 16.0):
            larmor_radius = larmor_orbit(m).max()
            print(f"\n  m = {m:g}: r_L = {larmor_radius:.6f}, expected {m:g}", end="")
            self.assertAlmostEqual(larmor_radius / m, 1.0, delta=1e-5)


if __name__ == "__main__":
    unittest.main()
