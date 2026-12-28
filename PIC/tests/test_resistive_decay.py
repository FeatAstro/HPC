"""Resistivity and hyper-resistivity: a magnetic field that cannot move fades, each mode k at the rate
gamma = eta k^2 + nu k^4."""
import math
import os
import subprocess
import tempfile
import unittest

import matplotlib
import numpy as np

from common import BUILD, pic

matplotlib.use("Agg")  # draws into a file, without opening a window
import matplotlib.pyplot as plt  # noqa: E402

PLOT_FILE = os.path.join(os.path.dirname(__file__), "resistive_decay.png")

RESISTIVITY = pic.resistive_decay().parameters.resistivity
HYPER_RESISTIVITY = pic.resistive_decay().parameters.hyper_resistivity


def run_program(case):
    """Returns the output times, By and Bz at the cell centres, and the density on the nodes
    (one row per output time)."""
    with tempfile.TemporaryDirectory() as folder:
        subprocess.run([os.path.join(BUILD, "hybrid"), case], cwd=folder, check=True, capture_output=True)
        output = np.loadtxt(os.path.join(folder, case + ".csv"), delimiter=",")
    By, Bz, density = np.split(output[:, 1:], 3, axis=1)
    return output[:, 0], By, Bz, density


def mode_amplitudes():
    """By = b (sin x + sin 2x) at the start. Returns the output times and the amplitudes of the modes
    k = 1 and k = 2 of By at each time."""
    t, By, Bz, density = run_program("decay")
    nx = By.shape[1]
    cell_centres = (np.arange(nx) + 0.5) * 2.0 * math.pi / nx
    mode_1 = np.abs(np.mean(By * np.exp(-1j * cell_centres), axis=1))
    mode_2 = np.abs(np.mean(By * np.exp(-2j * cell_centres), axis=1))
    return t, mode_1, mode_2


def plot_amplitudes(t, mode_1, mode_2):
    """Each measured mode against time, next to the expected exp(-gamma t) from the same start."""
    plt.figure()
    for k, amplitude in ((1, mode_1), (2, mode_2)):
        expected_gamma = RESISTIVITY * k**2 + HYPER_RESISTIVITY * k**4
        plt.loglog(t, amplitude, "o", markersize=3, label=f"k = {k}, measured")
        plt.loglog(t, amplitude[0] * np.exp(-expected_gamma * t), "k--", label=f"k = {k}, expected")
    #plt.xscale('log')
    plt.xlabel("t")
    plt.ylabel("amplitude of the mode")
    plt.legend()
    plt.tight_layout()
    plt.savefig(PLOT_FILE)
    plt.close()


class TestResistiveDecay(unittest.TestCase):

    def test_each_mode_decays_at_eta_k2_plus_nu_k4(self):
        """With no Bx and the ions at rest, By does not move but fades as exp(-gamma t).
        Two modes check both terms of gamma."""
        t, mode_1, mode_2 = mode_amplitudes()
        plot_amplitudes(t, mode_1, mode_2)
        for k, amplitude in ((1, mode_1), (2, mode_2)):
            gamma = -np.polyfit(t, np.log(amplitude), 1)[0]  # slope of log(amplitude) = -gamma t
            expected_gamma = RESISTIVITY * k**2 + HYPER_RESISTIVITY * k**4
            print(f"\n  k = {k}: gamma = {gamma:.5f}, expected {expected_gamma:.5f}", end="")
            self.assertAlmostEqual(gamma / expected_gamma, 1.0, delta=0.02)


if __name__ == "__main__":
    unittest.main()
