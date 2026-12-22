"""The whole loop on the simplest case: in a uniform plasma at rest, nothing happens."""
import os
import subprocess
import tempfile
import unittest

import numpy as np

from common import BUILD


def run_program(case):
    """Returns the output times, By and Bz at the cell centres, and the density on the nodes
    (one row per output time)."""
    with tempfile.TemporaryDirectory() as folder:
        subprocess.run([os.path.join(BUILD, "hybrid"), case], cwd=folder, check=True, capture_output=True)
        output = np.loadtxt(os.path.join(folder, case + ".csv"), delimiter=",")
    By, Bz, density = np.split(output[:, 1:], 3, axis=1)
    return output[:, 0], By, Bz, density


class TestUniformPlasma(unittest.TestCase):

    def test_nothing_happens_in_a_uniform_plasma_at_rest(self):
        """No current, no pressure, no motion, so E = 0 exactly."""
        t, By, Bz, density = run_program("uniform")
        density_change = np.abs(density - density[0]).max()
        print(f"\n  largest |By|, |Bz|, change of the density over {len(t)} output times: "
              f"{np.abs(By).max()}, {np.abs(Bz).max()}, {density_change}", end="")
        self.assertTrue(np.all(By == 0.0) and np.all(Bz == 0.0))
        self.assertEqual(density_change, 0.0)


if __name__ == "__main__":
    unittest.main()
