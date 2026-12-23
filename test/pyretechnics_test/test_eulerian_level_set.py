# [[file:../../org/pyretechnics.org::test-spread-state-ignition][test-spread-state-ignition]]
import numpy as np
import pytest
from pyretechnics.eulerian_level_set import SpreadState


@pytest.mark.parametrize("cell", [(-1, 1), (1, -1), (3, 1), (1, 4)])
def test_ignite_cell_rejects_out_of_bounds_coordinate(cell):
    state = SpreadState((1, 3, 4))

    with pytest.raises(ValueError, match="outside"):
        state.ignite_cell(cell)

    matrices = state.get_full_matrices()
    assert np.all(matrices["phi"] == 1.0)
    assert np.isnan(matrices["time_of_arrival"]).all()


@pytest.mark.parametrize("origin", [(-1, 0), (0, -1), (2, 0), (0, 3)])
def test_ignite_cells_rejects_out_of_bounds_region_without_igniting_cells(origin):
    state = SpreadState((1, 3, 4))
    ignition = np.full((2, 2), -1.0, dtype=np.float32)

    with pytest.raises(ValueError, match="outside"):
        state.ignite_cells(origin, ignition)

    matrices = state.get_full_matrices()
    assert np.all(matrices["phi"] == 1.0)
    assert np.isnan(matrices["time_of_arrival"]).all()


def test_ignition_accepts_cells_at_grid_edges():
    state = SpreadState((1, 3, 4)).set_start_time(0.0)
    ignition = np.full((2, 2), -1.0, dtype=np.float32)

    assert state.ignite_cell((0, 0)) is state
    assert state.ignite_cells((1, 2), ignition) is state

    matrices = state.get_full_matrices()
    expected = np.ones((3, 4), dtype=np.float32)
    expected[0, 0] = -1.0
    expected[1:, 2:] = -1.0
    np.testing.assert_array_equal(matrices["phi"], expected)
    np.testing.assert_array_equal(matrices["time_of_arrival"],
                                  np.where(expected < 0.0, 0.0, np.nan))
# test-spread-state-ignition ends here
