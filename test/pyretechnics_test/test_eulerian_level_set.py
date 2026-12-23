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
# [[file:../../org/pyretechnics.org::test-weather-refresh-at-band-boundaries][test-weather-refresh-at-band-boundaries]]
from pyretechnics.eulerian_level_set import spread_fire_with_phi_field
from pyretechnics.space_time_cube import SpaceTimeCube


@pytest.mark.parametrize("refresh_rates", [{}, {"fuel_moisture_dead_1hr": 1.0 / 60.0}])
def test_fire_stalls_during_wet_band_and_resumes_afterward(refresh_rates):
    shape = (4, 100, 100)
    constant_inputs = {
        "fuel_model": 102,
        "slope": 0.0,
        "aspect": 0.0,
        "wind_speed_10m": 10.0,
        "upwind_direction": 270.0,
        "fuel_moisture_dead_10hr": 0.07,
        "fuel_moisture_dead_100hr": 0.08,
        "fuel_moisture_live_herbaceous": 0.60,
        "fuel_moisture_live_woody": 0.90,
        "foliar_moisture": 1.0,
        "canopy_cover": 0.0,
        "canopy_height": 0.0,
        "canopy_base_height": 0.0,
        "canopy_bulk_density": 0.0,
    }
    cubes = {name: SpaceTimeCube(shape, value) for name, value in constant_inputs.items()}
    moisture = np.array([0.06, 0.40, 0.06, 0.06], dtype=np.float32)
    cubes["fuel_moisture_dead_1hr"] = SpaceTimeCube(shape, moisture)
    state = SpreadState(shape).ignite_cell((50, 50))

    result = spread_fire_with_phi_field(cubes, state, (60.0, 30.0, 30.0), 0.0, 180.0,
                                        cube_refresh_rates=refresh_rates)

    assert result["stop_time"] == 180.0
    matrices = result["spread_state"].get_full_matrices(["fire_type", "time_of_arrival"])
    arrivals = matrices["time_of_arrival"][matrices["fire_type"] > 0]
    assert np.any(arrivals < 60.0)
    assert not np.any((arrivals >= 60.0) & (arrivals < 120.0))
    assert np.any(arrivals >= 120.0)
# test-weather-refresh-at-band-boundaries ends here
