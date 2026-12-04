"""Profile sampling keeps the prepared GeoTIFF grid between calls."""
import numpy as np
import pytest

pytest.importorskip("rasterio")

from sat_planner.mixins.profiles_mixin import ProfilesMixin


class FakeDataset:
    crs = "EPSG:4326"

    def __init__(self, grid):
        self.grid = grid
        self.reads = 0

    def read(self, band):
        assert band == 1
        self.reads += 1
        return self.grid.copy()


class ProfileHost(ProfilesMixin):
    def __init__(self, dataset):
        self.geotiff_dataset_original = dataset
        self.geotiff_original_extent = [-70.0, -69.0, 43.0, 44.0]
        self.geotiff_extent = None
        self.geotiff_nan_value = -99999.0


def make_grid():
    rows, cols = np.mgrid[0:11, 0:11]
    grid = -(100.0 + 10.0 * rows + cols)
    grid[5, 5] = -99999.0
    return grid


def sample(host):
    lats = np.array([44.0, 43.5, 43.0, 43.75])
    lons = np.array([-70.0, -69.5, -69.0, -69.25])
    return host._get_profile_data_from_geotiff(lats, lons)


def test_grid_is_read_once_and_results_repeat():
    dataset = FakeDataset(make_grid())
    host = ProfileHost(dataset)
    first = sample(host)
    second = sample(host)
    assert dataset.reads == 1
    np.testing.assert_array_equal(first[0], second[0])
    np.testing.assert_array_equal(first[1], second[1])
    assert first[0][0] == -100.0
    assert np.isnan(first[0][1])  # the NaN-cutoff cell at the centre
    assert first[0][2] == -210.0


def test_new_cutoff_or_dataset_rebuilds_grid():
    dataset = FakeDataset(make_grid())
    host = ProfileHost(dataset)
    sample(host)
    host.geotiff_nan_value = -150.0
    elevations, _, _ = sample(host)
    assert dataset.reads == 2
    assert elevations[1] == -99999.0

    other = FakeDataset(make_grid() - 1.0)
    host.geotiff_dataset_original = other
    elevations, _, _ = sample(host)
    assert other.reads == 1
    assert elevations[0] == -101.0


def test_closing_the_dataset_drops_the_grid():
    host = ProfileHost(FakeDataset(make_grid()))
    sample(host)
    assert host._profile_grid_cache is not None
    host.geotiff_dataset_original = None
    assert sample(host) == (None, None, None)
    assert host._profile_grid_cache is None
