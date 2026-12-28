# Version 2026.12.28

## Changes for Developers
- Added JOSS paper to `paper` folder along with a script and Github Actions workflow to compile the PDF on demand.
- Added Github Actions workflow to build wheels using `cibuildwheel` for Windows, MacOS, and GNU/Linux.
- Extended the CI workflow to automatically publish new tagged releases to PyPI.
- Added bounds checks to `SpreadState.ignite_cell` and `SpreadState.ignite_cells`.
- Prevent `els.spread_one_timestep` from spreading beyond the current band in a single timestep.
- Updated `els.refresh_inputs_if_needed` to correctly handle refresh rates that fall on band boundaries.

## Changes for Users
- You can no longer attempt to ignite a cell outside of the SpaceTimeCube's bounds.
- If a fire's spread rate drops to zero, the simulation skips ahead to the next temporal band in the `SpaceTimeCube` rather than exiting immediately. This enables fires to become dormant and then resume spreading once temporal conditions change.

# Version 2026.12.23

## Changes for Developers
- Updated Python dependencies to support Numpy 2.

## Changes for Users
- Added INSTALL.md with installation instructions and added a pointer to it in README.md.
- Update dual license terms to EPLv2 + Commons Clause OR Pyretechnics Commercial License.

# Version 2026.11.20

## Changes for Developers
- Removed unused functions from `eulerian_level_set.{py,pxd}`.
- Replaced `emacs-minimal` with `emacs-no-x` (for `libxml` support) and added `emacs-citeproc` in `guix.scm` to support woven docs with the new bibliography exporter.

## Changes for Users
- Added "Overview of Pyretechnics" and "Helpful Links for Common Use Cases" sections to the "Preface".
- Added a "Theoretical Models" section to provide an overview of the mathematics and scientific literature implemented in Pyretechnics.
- Rewrote the "For Developers" section under "Fire Spread Algorithm (ELMFIRE): Eulerian Level Set Method (pyretechnics.eulerian_level_set)" to more clearly describe the data structures and algorithms implemented in that module.
- Added some introductory text to "Fire Suppression Techniques (pyretechnics.suppression)".
- Added a "References" section with all citations from the literate program.

# Version 2026.10.20

## Changes for Developers
- Replaced the EPLv2 `LICENSE` file with a custom, dual-license `LICENSE.md` file and updated `README.md` accordingly.

## Changes for Users
- Fixed underprediction in these directional fire behavior functions due to their elliptical adjustment factor (increasing spread rates, fireline intensities, and flame lengths calculated by these functions by up to 2x over the previous version):
  - `pyretechnics.surface_fire.calc_surface_fire_behavior_in_direction`
  - `pyretechnics.crown_fire.calc_crown_fire_behavior_in_direction`
  - `pyretechnics.burn_cells.burn_cell_toward_azimuth`
  - `pyretechnics.burn_cells.burn_all_cells_toward_azimuth`
  - `pyretechnics.burn_cells.burn_cells_by_time_of_arrival`
- Changed `pyretechnics.crown_fire.calc_crown_fire_behavior_in_direction` to not automatically transition a flanking or backing active crown fire to a passive crown fire if its directional spread rate is less than the critical crown fire spread rate.

# Version 2026.8.10

## Changes for Developers
- Fixed `pkginfo` mismatch by downgrading 1.12-->1.10.

## Changes for Users
- Matched sheltered condition for `pyretechnics.surface_fire.calc_wind_adjustment_factor` to Behave+: `(CC/3 > 0.05 and CH > 6 ft)`
- ROS-based crowning checks in `pyretechnics.eulerian_level_set.spread_fire_with_phi_field` now require `CC > 0.4` to crown.

# Version 2026.5.15

## Changes for Developers
- Updated `guix.scm`, `pyproject.toml`, and `requirements.txt` to include `scipy` as a runtime dependency.

## Changes for Users
- Added `pyretechnics.eulerian_level_set.SpreadState.render_at_new_resolution`
  - This enables fast upsampling/downsampling of fire spread results to a new resolution in post-processing.
- Added section "How to Spread a Fire at Low Resolution and Upsample It to a Higher Resolution"

# Version 2026.5.12

## Changes for Developers
- Updated `setup.py` to include PXD files in the distribution tarball.

## Changes for Users
- Added section "Burn Cells by Time of Arrival"
  - New function:
    - burn_cells_by_time_of_arrival
- Fixed a bug in `pyretechnics.eulerian_level_set.spread_fire_with_phi_field` that prevented users for setting `start_time = 0`.
- Fixed a bug in `pyretechnics.load_landfire.maybe_resample_resolution` that made its optional resampling features work incorrectly.

# Version 2026.3.25

## Changes for Developers
- Updated DEVELOPMENT_HOWTO.md.
- Updated the copyright dates to 2023-2026.

## Changes for Users
- Some new figures in the Literate Program:
  - Added examples of how to make 3D plots of SpaceTimeCube and LazySpaceTimeCube objects.
  - Added examples of how to make 3D plots of the SpreadState data.

- Numerous enhancements to the `pyretechnics.eulerian_level_set.SpreadState` class:
  - New functions:
    - set_resolution
    - set_start_time
    - get_cube_shape
    - get_resolution
    - get_simulation_time
    - copy_with_new_shape
    - rewind_to_time
  - More robust error checking to prevent improper time travel or ignition of already burned cells
  - Less confusing outputs:
    - `get_full_matrices` now trims off the 2 cell buffer from the `phi` matrix, so that it matches the other returned layers.
    - `get_full_matrices` and `get_burned_matrices` now return `np.nan` in unburned cells of the `spread_direction` and `time_of_arrival` matrices.

- Updates to `pyretechnics.eulerian_level_set.spread_fire_with_phi_field`:
  - Some inputs are now optional if set on the `SpreadState` object:
    - cube_resolution
    - start_time
  - The returned dictionary now includes a `"frontier_cells"` field that maps to a dict of `{"burned_cells": (ndarray, ndarray), "unburned_cells": (ndarray, ndarray)}`.

- New highly configurable `pyretechnics.suppression` module documented in section "Fire Suppression Techniques":
  - New functions:
    - order_frontier_cells
    - score_frontier_cells
    - select_frontier_cells_for_suppression
    - build_firelines
    - make_constant_value_fn
    - make_sdi_suppression_priority_fn
    - make_flame_length_suppression_priority_fn
  - Supports user-configuration via these functions and parameters:
    - suppression_priority_function
    - fireline_construction_rate_function
    - max_construction_time
    - suppressed_fuel_model_function

# Version 2025.6.13

## Changes for Developers
- Disabled bounds checking in `SpaceTimeCube.get*` functions.

## Changes for Users
- Fixed array index out-of-bounds error thrown by `is_frontier_cell` due to `is_burnable_cell` checks on neighboring cells.

# Version 2025.6.3

## Changes for Developers
- Upgraded to the latest Guix version (newer `python`, `setuptools`, `pkginfo`, and `numpy`).
- Built a custom `rasterio` package that depends on `cython3`.
- Pinned Python dependency versions in `pyproject.toml` to match `requirements.txt` and `guix.scm`.
- Exposed `$HOME/.pypirc` in the `$DEV_CONTAINER_SHELL` to enable the `make.sh upload-{test,}pypi` commands.
- Set `$MPLCONFIGDIR` in the Guix `$DEV_CONTAINER_SHELL` to avoid `matplotlib` warnings.
- Fixed linting errors in `org/pyretechnics.org`.

## Changes for Users
- Added an exit early from `spread_fire_with_phi_field` when a zero length timestep is encountered.

# Version 2025.5.15

## Changes for Developers
- Created 8 different scripts to benchmark a variety of parallel-processing techniques in Python, ultimately identifying the most resource efficient approach to use when running fire simulations in parallel (`prof/spread_fire_multiprocessing.py)`.
- Replaced `==` with `~=` for all dependency versions in requirements.txt.
- Added `README.multiprocessing.md`.
- Added an Overview section to `README.md`.
- Fixed parenthesis error in `.dir-locals.el` that broke Emacs users' Guix shell integration.
- Removed the `container-shell` command from `make.sh` and containerized all `make.sh` commands.
- Removed unnecessary inputs from `guix.scm`.
- Renamed `install-user` to `install-guix` in `make.sh`.
- Enabled bounds checking on the `SpaceTimeCube.get*` functions.
- Ensured that `SpaceTimeCube.*_repetitions` values are computed via floating point division in C.

## Changes for Users
- Added Conda installation URL to `README.md`.
- Enabled `pyretechnics.load_landfire.load_raster` to optionally resample rasters at load time.
- Allowed `SpaceTimeCubes` to wrap base data whose shape does not evenly divide the cube shape.
- Added a warning when creating a new `SpaceTimeCube` requires copying the base data into a new Numpy array.
- Added a warning about misbehaving index lookups beyond the edges of the `cube_shape` when creating a new `SpaceTimeCube` whose base data doesn't evenly divide the `cube_shape`.
- Fixed `x_range` checking bug in `pyretechnics.burn_cells.burn_all_cells_as_head_fire` and `pyretechnics.burn_cells.burn_all_cells_toward_azimuth`.

# Version 2025.4.8

## Changes for Developers
- Averaged the `phi_gradient_xy` from both Runge-Kutta passes to match the `time_of_arrival` for newly burned cells.
- Set `time_of_arrival` to `stop_time` instead of `ignition_time` for all spot-ignited cells.
- Calculated all fire behavior values for each spot-ignited cell.
- Enabled spot-ignited cells to cast firebrands.
- Removed unused `from_spotting` parameter from `BurnedCellInfo` struct.

## Changes for Users
- Enhanced the temporal precision associated with fire behavior values produced by `spread_fire_with_phi_field`.
- Filled in fire behavior values for spot-ignited cells and allowed them to cast firebrands.

# Version 2025.4.4

## Changes for Developers
- Replaced all C longs with C long longs to ensure compatibility on both 32-bit and 64-bit build targets.
- Added dask and distributed as optional Python dependencies.

## Changes for Users
- This release resolves runtime memory allocation issues occurring on architectures that represent C longs as 32 bit primitives (e.g., Microsoft Windows).

# Version 2025.4.3

## Changes for Developers
- Removed deprecated `distutils` dependency in `setup.py`.
- Be explicit about all Numpy buffer types created in `random.py`.
- Only apply custom compiler flags when performing builds under `make.sh`.

## Changes for Users
- This release should work on a Windows system after being compiled with the Microsoft C++ compiler (cl.exe) and should respect the `CFLAGS` settings on computers that have set `CC="gcc"`.

# Version 2025.4.2

## Changes for Developers
- Restricted custom compiler flags to only be used when distutils.sysconfig.get_config_var("CC") == "gcc".
- Removed project.license entry from pyproject.toml to eliminate conflict between pypa-build and setuptools.

## Changes for Users
- This release should be C compiler agnostic when building wheels.

# Version 2025.3.27

## Changes for Developers
- Updated the `license` field definition in `pyproject.toml` to conform to PEP 639.
- Updated the `upload-testpypi` and `upload-pypi` commands in `make.sh` to only upload source builds.
- Updated object types in *.py and *.pxd files to more specific Python types where possible.
- Fixed optional typing mistake in burn_cells.pxd.
- Corrected Numpy ndarray types in all *.py and *.pxd files.
- Replaced all `x == None` expressions with `x is None`.
- Removed unnecessary `@cy.exceptval` decorators.
- Addressed index performance hints in `space_time_cube.py` by type-hinting more `SpaceTimeCube` methods.

## Changes for Users
- Added a `SpreadState` class to `pyretechnics.eulerian_level_set`.
- Updated `spread_fire_phi_field` to take and return a `SpreadState` object instead of an `output_matrices` dict.

# Version 2025.3.8

## Changes for Developers
- Major round of efficiency optimizations (many of them non-trivial and relying heavily on low-level programming and C semantics), improving throughput by over 1400x.
- Overhauled the high-level structure of the fire spread code. This was done for optimization purposes, but it also paves the way to using other fire behavior equations than Rothermel’s, as this change largely decouples the fire spread logic from the fire behavior calculations.
- Redefined frontier cells as burnable cells with a burnable neighbor of opposite phi sign. This optimization dramatically improves performance on landscapes with a lot of non-burnable cells, restoring near linear scaling of runtime to the number of cells burned.
- Fixed numerical stability issues (related to flux-limiting).
- The phi matrix is now padded by 2 cells on each side. It was already planned to do breaking changes to this part of the API (because we don’t want to let users create output matrices themselves), so it’s not a huge regression.
- Added a new `num_tracked_cells` metric to the return results from `spread_fire_with_phi_field`. This is mostly only useful for testing purposes.
- Added `build-cython`, `build-cython-profiled`, `benchmark`, `profile`, and `snakeviz` commands to `make.sh`.

## Changes for Users
- The `fuel_model_table` dictionary in `pyretechnics.fuel_models` is no longer public. Fuel models should now be looked up with `get_fuel_model(fm_number)`, `list_fuel_model_numbers()`, and `list_fuel_models()` instead.
- More fuel model properties (in `pyretechnics.fuel_models`) are now pre-calculated at module load time.
- The default value for `surface_lw_ratio_model` is now "behave" rather than "rothermel" to better agree with both ELMFIRE and Behave7.
- The `calc_combined_fire_behavior` function in `pyretechnics.crown_fire` was updated to allow for passive crown fires with a crown spread rate of 0 since this is mathematically possible and matches FlamMap's behavior.
- Added `burn_all_cells_as_head_fire` and `burn_all_cells_toward_azimuth` functions to `burn_cells.py`.
- The conversion coefficient between 10m and 20ft wind speeds has been updated to match Behave7.
- Floating point precision has been changed from 64 bit doubles to 32 bit floats for memory efficiency.
- Functions that return fire behavior metrics as dictionaries may contain a `dphi_dt` attribute that can be ignored. Also, the `fire_type` attribute in these dictionaries has changed type from string to integer as follows:
  - "unburned" -> 0
  - "surface" -> 1
  - "passive_crown" -> 2
  - "active_crown" -> 3
- Added an optional `cube_refresh_rates` parameter to `spread_fire_with_phi_field` in `pyretechnics.eulerian_level_set`, which makes Pyretechnics interpolate between temporal band readings for each layer at its specified refresh rate.
- The following default values have been set for unspecified `spot_config` parameters in `pyretechnics.eulerian_level_set.spread_fire_with_phi_field`:
  - `firebrands_per_unit_heat`: 5e-11
  - `downwind_distance_mean`: 11.7
  - `crosswind_distance_stdev`: 10.0
  - `decay_distance`: 500.0

# Version 2024.11.7

## Changes for Developers
- Added `org-eval` command to `make.sh` to complete Emacs-free developer tooling.
- Added separate `upload-pypi` and `upload-testpypi` commands to `make.sh`.
- Updated woven LP documentation for Github Pages compatibility.

## Changes for Users
- Added LP section "How to Spread a Fire, Pause, Fork, and Continue".
- Renamed `heat_per_firebrand` to `firebrands_per_unit_heat` in `spotting_config`.
- Allow `SpaceTimeCube` and `LazySpaceTimeCube` look-up functions to accept `None` for open index ranges.
- Return `random_generator` from `pyretechnics.eulerian_level_set.spread_fire_with_phi_field`, so it can be used to re-seed subsequent runs.
- Exposed `surface_lw_ratio_model` parameter in `burn_cell_*` and `spread_fire_*` functions.
- Renamed `max_length_to_width_ratio` parameter to `crown_max_lw_ratio` in all functions that use it for clarity.

# Version 2024.10.31

Initial beta release, containing functions for:
- dataset unification (via `SpaceTimeCube` and `LazySpaceTimeCube` classes)
- fuel model and moisture equations
- surface fire equations
- crown fire equations
- spot fire equations
- burning cells on a grid (surface fire + crown fire)
- fire spread algorithms
- 3D vector operations
- units conversion functions
- LANDFIRE data loading functions
