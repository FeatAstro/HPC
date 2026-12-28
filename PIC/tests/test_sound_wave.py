"""The electron pressure: a small density ripple travels like sound, at the speed sqrt(T_e)."""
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

PLOT_FILE = os.path.join(os.path.dirname(__file__), "sound_wave.png")

# The box has length 2 pi, so the ripple has k = 1 and omega = k sqrt(T_e) = sqrt(T_e).
EXPECTED_OMEGA = math.sqrt(pic.ion_sound_wave().parameters.electron_temperature)


def run_program(case):
    """Returns the output times, By and Bz at the cell centres, and the density on the nodes
    (one row per output time)."""
    with tempfile.TemporaryDirectory() as folder:
        subprocess.run([os.path.join(BUILD, "hybrid"), case], cwd=folder, check=True, capture_output=True)
        output = np.loadtxt(os.path.join(folder, case + ".csv"), delimiter=",")
    By, Bz, density = np.split(output[:, 1:], 3, axis=1)
    return output[:, 0], By, Bz, density


def ripple_of_the_sound_wave():
    """The density is n = 1 + delta cos(x - omega t). Returns the output times, the complex
    amplitude (delta / 2) exp(-i omega t) of the ripple (its angle turns at omega, its size is delta / 2),
    and the density on the nodes."""
    t, By, Bz, density = run_program("sound")
    nx = density.shape[1]
    nodes = np.arange(nx) * 2.0 * math.pi / nx
    return t, np.mean(density * np.exp(-1j * nodes), axis=1), density


def plot_density_at_x0(t, density):
    """At x = 0 the ripple is n - 1 = delta cos(omega t): measured, and expected with omega = sqrt(T_e)."""
    ripple_at_x0 = density[:, 0] - 1.0
    delta = ripple_at_x0[0]
    plt.figure()
    plt.plot(t, ripple_at_x0, "o", markersize=3, label="measured")
    plt.plot(t, delta * np.cos(EXPECTED_OMEGA * t), "k--", label="expected delta cos(omega t)")
    plt.ticklabel_format(axis="y", style="sci", scilimits=(0, 0), useMathText=True)#better style
    plt.xlabel("t")
    plt.ylabel("density - 1 at x = 0")
    plt.legend()
    plt.tight_layout()
    plt.savefig(PLOT_FILE)
    plt.close()


class TestSoundWave(unittest.TestCase):

    def test_density_ripple_travels_at_the_sound_speed(self):
        """The ripple turns at omega = k sqrt(T_e) and keeps its amplitude."""
        t, ripple, density = ripple_of_the_sound_wave()
        plot_density_at_x0(t, density)
        omega = -np.polyfit(t, np.unwrap(np.angle(ripple)), 1)[0]  # slope of the angle -omega t
        amplitude_kept = abs(ripple[-1]) / abs(ripple[0])
        print(f"\n  omega = {omega:.4f}, expected {EXPECTED_OMEGA:.4f}; amplitude kept to {amplitude_kept:.4f}", end="")
        self.assertAlmostEqual(omega / EXPECTED_OMEGA, 1.0, delta=0.02)
        self.assertAlmostEqual(amplitude_kept, 1.0, delta=0.05)


if __name__ == "__main__":
    unittest.main()
