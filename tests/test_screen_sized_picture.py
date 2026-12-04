"""The elevation grid and map picture follow the map's size in screen pixels."""
import pytest

pytest.importorskip("rasterio")

from sat_planner.constants import MAX_GRID_LONG_SIDE_PX, WORKING_GRID_LONG_SIDE_PX
from sat_planner.mixins.geotiff_mixin import GeoTIFFMixin, screen_grid_budget, working_grid_shape
from sat_planner.mixins.plotting_mixin import PlottingMixin


class FakeView:
    def __init__(self, width, height, ratio):
        self._w, self._h, self._r = width, height, ratio

    def width(self):
        return self._w

    def height(self):
        return self._h

    def devicePixelRatioF(self):
        return self._r


class Host(GeoTIFFMixin, PlottingMixin):
    def __init__(self, view=None, high_res=True):
        self.map_view = view
        self.high_res_screenshot_var = high_res


def test_budget_follows_screen_with_floor_and_cap():
    assert screen_grid_budget(0) == WORKING_GRID_LONG_SIDE_PX
    assert screen_grid_budget(1000) == WORKING_GRID_LONG_SIDE_PX
    assert screen_grid_budget(2400) == 3120
    assert screen_grid_budget(10000) == MAX_GRID_LONG_SIDE_PX
    assert screen_grid_budget("bad") == WORKING_GRID_LONG_SIDE_PX


def test_screen_size_uses_scaling():
    host = Host(FakeView(1600, 1000, 1.5))
    assert host._map_screen_long_px() == 2400
    assert host._grid_long_side_budget() == 3120
    assert host._map_picture_limit() == 3120


def test_no_map_or_tiny_map_keeps_the_old_budget():
    assert Host()._grid_long_side_budget() == WORKING_GRID_LONG_SIDE_PX
    assert Host(FakeView(10, 10, 1.0))._grid_long_side_budget() == WORKING_GRID_LONG_SIDE_PX


def test_grid_shape_uses_the_budget():
    rows, cols, factor = working_grid_shape(6000, 12000, 3120)
    assert cols == 3120 and rows == 1560 and factor == 4
    # A window already smaller than the budget keeps its real cells.
    assert working_grid_shape(1000, 2000, 3120) == (1000, 2000, 1)


def test_picture_is_not_shrunk_below_the_grid():
    host = Host(FakeView(1600, 1000, 1.5))
    assert host._display_raster_shape(1500, 3000, host._map_picture_limit()) == (1500, 3000)
    assert host._display_raster_shape(2000, 4000, host._map_picture_limit()) == (1560, 3120)


def test_contour_picture_matches_screen_or_low_res():
    assert Host(FakeView(1600, 1000, 1.5))._contour_picture_px() == 2400
    assert Host(FakeView(1600, 1000, 1.5), high_res=False)._contour_picture_px() == 900
    assert Host(FakeView(4000, 2500, 2.0))._contour_picture_px() == MAX_GRID_LONG_SIDE_PX
    assert Host()._contour_picture_px() == 2700
