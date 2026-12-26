"""The push of one ion: an ion turning in a magnetic field has the Larmor radius r_L = m v / (q B)."""
import math
import os
import unittest

import matplotlib
import numpy as np

from common import pic

matplotlib.use("Agg")  # draws into a file, without opening a window
import matplotlib.pyplot as plt  # noqa: E402

PLOT_FILE = os.path.join(os.path.dirname(__file__), "larmor_orbits.png")
STEPS_PER_TURN = 200


def larmor_orbit(m, steps_per_turn=STEPS_PER_TURN):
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


def plot_orbits(masses, orbits):
    """x against time over one turn for each mass, with the exact orbit x = m sin(2 pi t / period)."""
    fraction_of_turn = np.arange(STEPS_PER_TURN + 1) / STEPS_PER_TURN
    plt.figure()
    for m, x in zip(masses, orbits):
        plt.plot(fraction_of_turn, x, "o", markersize=2, label=f"m = {m:g}")
        plt.plot(fraction_of_turn, m * np.sin(2.0 * math.pi * fraction_of_turn), "k--", linewidth=0.8)
    plt.xlabel("time / period")
    plt.ylabel("x, from the middle of the orbit")
    plt.title("dots: push; dashed: exact orbit")
    plt.legend()
    plt.savefig(PLOT_FILE)
    plt.close()


class TestLarmorRadius(unittest.TestCase):

    def test_larmor_radius_grows_with_mass(self):
        """Here q = v = B = 1, so r_L = m."""
        masses = (1.0, 4.0, 16.0)
        orbits = [larmor_orbit(m) for m in masses]
        plot_orbits(masses, orbits)
        for m, x in zip(masses, orbits):
            larmor_radius = x.max()
            print(f"\n  m = {m:g}: r_L = {larmor_radius:.6f}, expected {m:g}", end="")
            self.assertAlmostEqual(larmor_radius / m, 1.0, delta=1e-5)


if __name__ == "__main__":
    unittest.main()
