"""Zoomed windows of a projected GeoTIFF are reprojected onto lat/lon."""
import numpy as np
import pytest

rasterio = pytest.importorskip("rasterio")
pyproj = pytest.importorskip("pyproj")

from rasterio.transform import from_origin

from sat_planner.mixins.geotiff_mixin import GeoTIFFMixin

# UTM zone 10N has its centre at 123 W; 125.5 W is 2.5 degrees off it, where
# the grid is turned about 1.5 degrees from north.
UTM = "EPSG:32610"
PIT_LON, PIT_LAT = -125.5, 37.0
CELL = 30.0


class FakeAxes:
    def __init__(self, xlim, ylim):
        self.xlim, self.ylim = xlim, ylim

    def get_xlim(self):
        return self.xlim

    def get_ylim(self):
        return self.ylim


class Host(GeoTIFFMixin):
    def __init__(self, dataset, xlim, ylim):
        self.geotiff_dataset_original = dataset
        self.ax = FakeAxes(xlim, ylim)
        self.dynamic_resolution_enabled = True
        self.geotiff_nan_value = -99999.0
        self.map_view = None


def pit_centre(data, extent):
    """Lat/lon of the middle of the deep cells."""
    rows, cols = np.nonzero(data < -1500.0)
    west, east, south, north = extent
    lon = west + (cols.mean() + 0.5) * (east - west) / data.shape[1]
    lat = north - (rows.mean() + 0.5) * (north - south) / data.shape[0]
    return lon, lat


def miss_m(lon, lat):
    dx = (lon - PIT_LON) * 111320.0 * np.cos(np.radians(PIT_LAT))
    dy = (lat - PIT_LAT) * 111320.0
    return float(np.hypot(dx, dy))


@pytest.fixture
def utm_grid(tmp_path):
    """60 km of flat -1000 m sea floor with a -2000 m pit at PIT_LON, PIT_LAT."""
    x, y = pyproj.Transformer.from_crs("EPSG:4326", UTM, always_xy=True).transform(PIT_LON, PIT_LAT)
    size = 2000
    # The pit is near the north-west corner of the grid, far from its middle.
    left, top = x - 300 * CELL, y + 300 * CELL
    grid = np.full((size, size), -1000.0, dtype=np.float32)
    grid[297:304, 297:304] = -2000.0
    path = tmp_path / "utm.tif"
    with rasterio.open(
        path, "w", driver="GTiff", width=size, height=size, count=1, dtype="float32",
        crs=UTM, transform=from_origin(left, top, CELL, CELL), nodata=-99999.0,
    ) as dst:
        dst.write(grid, 1)
    with rasterio.open(path) as dataset:
        yield dataset


def test_zoomed_window_puts_the_pit_in_the_right_place(utm_grid):
    # View about 30 km wide with the pit near its north-west corner.
    host = Host(utm_grid, (-125.53, -125.2), (36.78, 37.02))
    assert host._load_geotiff_at_resolution()
    lon, lat = pit_centre(host.geotiff_data_array, host.geotiff_extent)
    assert miss_m(lon, lat) < 2 * CELL


def test_zoomed_window_is_in_lat_lon_box_of_the_view(utm_grid):
    host = Host(utm_grid, (-125.45, -125.35), (36.85, 36.95))
    assert host._load_geotiff_at_resolution()
    west, east, south, north = host.geotiff_extent
    # The view plus its 10% margin.
    assert np.allclose([west, east, south, north], [-125.46, -125.34, 36.84, 36.96])
    # The view is inside the grid, so every cell has data.
    assert np.isfinite(host.geotiff_data_array).all()


def test_zoomed_and_overview_agree(utm_grid):
    host = Host(utm_grid, (-125.6, -124.7), (36.4, 37.1))
    overview, extent = host._read_wgs84_geotiff_array(utm_grid.name)
    host.ax = FakeAxes((-125.52, -125.45), (36.97, 37.03))
    assert host._load_geotiff_at_resolution()
    zoomed = pit_centre(host.geotiff_data_array, host.geotiff_extent)
    assert miss_m(*zoomed) < 2 * CELL
    assert miss_m(*pit_centre(overview, extent)) < 2 * CELL


def test_view_beyond_the_grid_is_cut_to_it(utm_grid):
    host = Host(utm_grid, (-130.0, -120.0), (30.0, 45.0))
    assert host._load_geotiff_at_resolution()
    west, east, south, north = host.geotiff_extent
    b = utm_grid.bounds
    full = host._transform_bounds_to_wgs84(b.left, b.bottom, b.right, b.top, utm_grid.crs)
    assert np.allclose([west, south, east, north], full)
    assert max(host.geotiff_data_array.shape) <= host._grid_long_side_budget()


def test_view_off_the_grid_loads_nothing(utm_grid):
    host = Host(utm_grid, (-100.0, -99.0), (10.0, 11.0))
    assert not host._load_geotiff_at_resolution()
