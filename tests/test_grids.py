"""Grid helpers: GMRT fill masking, split file names, and Kongsberg depth modes."""
import numpy as np
import pytest

from sat_planner.constants import KONGSBERG_DEPTH_MODES, kongsberg_depth_mode_indices
from sat_planner.gmrt_split import bathy_path_after_split, mask_grid_fill, topo_path_after_split


@pytest.mark.parametrize("src, bathy, topo", [
    ("grid.tif", "grid_bathy.tif", "grid_topo.tif"),
    ("grid.TIFF", "grid_bathy.TIFF", "grid_topo.TIFF"),
    ("grid.nc", "grid_bathy.tif", "grid_topo.tif"),
])
def test_split_file_names(src, bathy, topo):
    assert bathy_path_after_split(src) == bathy
    assert topo_path_after_split(src) == topo


class TestMaskGridFill:
    def test_gmrt_fill_and_impossible_elevations_become_nan(self):
        data = np.array([-99999.0, -12001.0, -50.0, 0.0, 9001.0, np.inf])
        cleaned = mask_grid_fill(data)
        assert cleaned.dtype == np.float32
        assert np.isnan(cleaned[[0, 1, 4, 5]]).all()
        assert cleaned[2] == -50.0 and cleaned[3] == 0.0

    def test_file_nodata_value_is_masked(self):
        cleaned = mask_grid_fill(np.array([-32768.0, -100.0]), nodata=-32768)
        assert np.isnan(cleaned[0]) and cleaned[1] == -100.0

    def test_zero_nodata_is_not_treated_as_fill(self):
        """GEBCO stores sea level as 0: a nodata of 0 must not erase the coastline."""
        cleaned = mask_grid_fill(np.array([0.0, -5.0]), nodata=0)
        assert cleaned.tolist() == [0.0, -5.0]

    def test_input_is_not_changed(self):
        data = np.array([-99999.0, -10.0], dtype=np.float32)
        mask_grid_fill(data)
        assert data[0] == -99999.0


class TestKongsbergDepthModes:
    def test_boundary_depth_takes_the_deeper_mode(self):
        modes = KONGSBERG_DEPTH_MODES["EM712"]
        names = [m["name"] for m in modes]
        idx = kongsberg_depth_mode_indices([1.0, 2.0, 99.9, 100.0, 5000.0, np.nan], modes)
        assert idx.tolist() == [
            -1,
            names.index("Very Shallow"),
            names.index("Very Shallow"),
            names.index("Shallow"),
            names.index("Extra Deep"),
            -1,
        ]

    @pytest.mark.parametrize("system", sorted(KONGSBERG_DEPTH_MODES))
    def test_modes_are_contiguous_and_end_open(self, system):
        modes = KONGSBERG_DEPTH_MODES[system]
        for shallower, deeper in zip(modes, modes[1:]):
            assert shallower["max_m"] == deeper["min_m"]
        assert modes[-1]["max_m"] is None
