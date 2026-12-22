"""The gather: the field at an ion is read by a straight line between the two grid points around it."""
import unittest

import numpy as np

from common import pic


def gather_errors(grid, positions):
    """Largest error of the gather of the straight line f(x) = x, from the nodes and from the cell centres."""
    nodes = np.arange(grid.nx) * grid.dx
    cell_centres = nodes + 0.5 * grid.dx
    from_nodes = [pic.gather_on_nodes(nodes, x, grid) for x in positions]
    from_cell_centres = [pic.gather_on_cell_centres(cell_centres, x, grid) for x in positions]
    return np.max(np.abs(from_nodes - positions)), np.max(np.abs(from_cell_centres - positions))


class TestGather(unittest.TestCase):

    def test_gather_is_exact_for_a_straight_line(self):
        """A field that is itself a straight line, f(x) = x, is read exactly. Reading the cell centres
        from the wrong place would give an error of dx / 2. The ions stay away from the last cell,
        where the periodic box joins the end of the line to its start."""
        grid = pic.Grid(nx=8, dx=0.5)
        positions = np.linspace(0.5 * grid.dx, grid.length() - grid.dx, 50)
        error_on_nodes, error_on_cell_centres = gather_errors(grid, positions)
        print(f"\n  largest error from the nodes: {error_on_nodes:.1e}, "
              f"from the cell centres: {error_on_cell_centres:.1e}, expected 0", end="")
        self.assertLess(error_on_nodes, 1e-12)
        self.assertLess(error_on_cell_centres, 1e-12)


if __name__ == "__main__":
    unittest.main()
