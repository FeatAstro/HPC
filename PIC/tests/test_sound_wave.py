"""The electron pressure: a small density ripple travels like sound, at the speed sqrt(T_e)."""
import math
import os
import subprocess
import tempfile
import unittest

import numpy as np

from common import BUILD, pic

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
    """The density is n = 1 + delta cos(x - omega t). Returns the output times and the complex
    amplitude (delta / 2) exp(-i omega t) of the ripple: its angle turns at omega, its size is delta / 2."""
    t, By, Bz, density = run_program("sound")
    nx = density.shape[1]
    nodes = np.arange(nx) * 2.0 * math.pi / nx
    return t, np.mean(density * np.exp(-1j * nodes), axis=1)


class TestSoundWave(unittest.TestCase):

    def test_density_ripple_travels_at_the_sound_speed(self):
        """The ripple turns at omega = k sqrt(T_e) and keeps its amplitude."""
        t, ripple = ripple_of_the_sound_wave()
        omega = -np.polyfit(t, np.unwrap(np.angle(ripple)), 1)[0]  # slope of the angle -omega t
        amplitude_kept = abs(ripple[-1]) / abs(ripple[0])
        print(f"\n  omega = {omega:.4f}, expected {EXPECTED_OMEGA:.4f}; amplitude kept to {amplitude_kept:.4f}", end="")
        self.assertAlmostEqual(omega / EXPECTED_OMEGA, 1.0, delta=0.02)
        self.assertAlmostEqual(amplitude_kept, 1.0, delta=0.05)


if __name__ == "__main__":
    unittest.main()
