"""Loading and deposit: the moments on the grid approach the profiles as 1 / sqrt(particles per cell)."""
import math
import os
import unittest

import matplotlib
import numpy as np

from common import pic

matplotlib.use("Agg")  # draws into a file, without opening a window
import matplotlib.pyplot as plt  # noqa: E402

PLOT_FILE = os.path.join(os.path.dirname(__file__), "deposit_noise.png")


def density_profile(x):
    return 1.0 + 0.5 * np.sin(x)


def velocity_profile(x):
    return 0.5 * np.cos(x)


def temperature_profile(x):
    return 1.0 + 0.5 * np.cos(x)


def rms(values):
    return np.sqrt(np.mean(values**2))


def moment_errors(particles_per_cell):
    """The rms difference on the nodes between each deposited moment and its profile."""
    grid = pic.Grid(nx=64, dx=2.0 * math.pi / 64)
    nodes = np.arange(grid.nx) * grid.dx
    errors = {"density": [], "velocity": [], "temperature": []}
    for count in particles_per_cell:
        ions = pic.maxwellian_protons(grid, int(count), density=density_profile, ux=velocity_profile,
                                      uy=lambda x: 0.0, uz=lambda x: 0.0, temperature=temperature_profile, seed=0)
        moments = pic.deposit(ions, grid)
        errors["density"].append(rms(moments.density - density_profile(nodes)))
        errors["velocity"].append(rms(moments.bulk_velocity.x - velocity_profile(nodes)))
        errors["temperature"].append(rms(moments.temperature - temperature_profile(nodes)))
    return errors


def fitted_slope(x, y):
    """Slope of log(y) against log(x): the power p in y ~ x^p."""
    return np.polyfit(np.log(x), np.log(y), 1)[0]


def plot_errors(particles_per_cell, all_errors):
    """The errors against N on log scales, with a line N^-1/2 through the first density error."""
    plt.figure()
    for moment, errors in all_errors.items():
        plt.loglog(particles_per_cell, errors, "o-", label=moment)
    first_error = all_errors["density"][0]
    reference = first_error * np.sqrt(particles_per_cell[0] / particles_per_cell)
    plt.loglog(particles_per_cell, reference, "k--", label=r"$N^{-1/2}$")
    plt.xlabel("particles per cell N")
    plt.ylabel("rms error on the nodes")
    plt.legend()
    plt.savefig(PLOT_FILE)
    plt.close()


class TestDepositNoise(unittest.TestCase):

    def test_moments_approach_the_profiles_as_one_over_square_root_of_particles(self):
        """The deposited moments are the profiles plus a noise that falls as 1 / sqrt(particles per cell),
        like any average of random numbers."""
        particles_per_cell = np.array([25, 100, 400, 1600])
        all_errors = moment_errors(particles_per_cell)
        plot_errors(particles_per_cell, all_errors)
        print("\n      N   density  velocity  temperature   (rms errors)", end="")
        for row, count in enumerate(particles_per_cell):
            print(f"\n  {count:5d}  {all_errors['density'][row]:.2e}  {all_errors['velocity'][row]:.2e}"
                  f"     {all_errors['temperature'][row]:.2e}", end="")
        for moment, errors in all_errors.items():
            slope = fitted_slope(particles_per_cell, errors)
            print(f"\n  {moment}: error ~ N^{slope:.3f}, expected N^-0.5", end="")
            self.assertAlmostEqual(slope, -0.5, delta=0.1)


if __name__ == "__main__":
    unittest.main()
