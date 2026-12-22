"""The periodic box: an ion leaving on one side comes back on the other."""
import unittest

from common import pic


def one_step_without_fields(x, vx):
    """The new position of one ion pushed for dt = 1 in a box of length 10."""
    grid = pic.Grid(nx=10, dx=1.0)
    ion = pic.Population()
    ion.x, ion.vx, ion.vy, ion.vz, ion.w = [x], [vx], [0.0], [0.0], [1.0]
    pic.push(ion, pic.Fields(grid), grid, 1.0)
    return ion.x[0]


class TestPeriodicBox(unittest.TestCase):

    def test_ion_leaving_the_box_comes_back_on_the_other_side(self):
        leaving_on_the_right = one_step_without_fields(x=9.9, vx=0.5)
        leaving_on_the_left = one_step_without_fields(x=0.1, vx=-0.5)
        print(f"\n  right: 9.9 -> {leaving_on_the_right:.6f}, expected 0.4 (first cell)"
              f"\n  left:  0.1 -> {leaving_on_the_left:.6f}, expected 9.6 (last cell)", end="")
        self.assertAlmostEqual(leaving_on_the_right, 0.4, delta=1e-12)
        self.assertAlmostEqual(leaving_on_the_left, 9.6, delta=1e-12)


if __name__ == "__main__":
    unittest.main()
