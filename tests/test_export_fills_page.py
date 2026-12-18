"""The exported map is widened to fill its box on the page."""
import math

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from PIL import Image

from sat_planner import export_utils
from sat_planner.mixins.export_import_mixin import ExportImportMixin

WIDE = ((-122.53, -122.50), (37.785, 37.790))  # like a wide, short screen view


class Host(ExportImportMixin):
    def __init__(self, xlim, ylim, grid_extent=None):
        self.figure = Figure(figsize=(12, 4), dpi=40)
        FigureCanvasAgg(self.figure)
        self.ax = self.figure.add_subplot(111)
        self.ax.imshow(
            np.zeros((10, 10)), extent=(-123, -122, 37, 38), cmap="Blues", vmin=-1, vmax=1
        )
        self.ax.set_xlim(xlim)
        self.ax.set_ylim(ylim)
        self.geotiff_dataset_original = object() if grid_extent else None
        self.geotiff_extent = grid_extent
        self.dynamic_resolution_enabled = True
        self.redraws = []

    def _export_type_enabled(self, name):
        return name == "map_png_high"

    def _load_geotiff_at_resolution(self):
        self.geotiff_extent = list(self.ax.get_xlim()) + list(self.ax.get_ylim())
        return True

    def _plot_survey_plan(self, preserve_view_limits=True):
        self.redraws.append((self._last_user_xlim, self._last_user_ylim))


def ground_ratio(xlim, ylim):
    lat = (ylim[0] + ylim[1]) / 2.0
    return abs(xlim[1] - xlim[0]) * math.cos(math.radians(lat)) / abs(ylim[1] - ylim[0])


def test_wide_view_gets_taller_to_fill_the_box():
    host = Host(*WIDE)
    host.figure.set_size_inches(11, 8.5)
    host._lay_out_export_map_page("vertical")
    xlim, ylim = host._export_window_filling_page()
    box = host.ax.get_position(original=True)
    assert np.allclose(xlim, WIDE[0])
    assert ylim[0] < WIDE[1][0] and ylim[1] > WIDE[1][1]  # widened, never cut
    assert math.isclose(sum(ylim) / 2, sum(WIDE[1]) / 2)
    assert math.isclose(ground_ratio(xlim, ylim), box.width * 11 / (box.height * 8.5), rel_tol=1e-3)


def test_tall_view_gets_wider():
    host = Host((-122.51, -122.50), (37.70, 37.80))
    host.figure.set_size_inches(11, 8.5)
    host._lay_out_export_map_page("vertical")
    xlim, ylim = host._export_window_filling_page()
    assert np.allclose(ylim, (37.70, 37.80))
    assert xlim[0] < -122.51 and xlim[1] > -122.50


def test_grid_cover_check():
    host = Host(*WIDE, grid_extent=[-122.6, -122.4, 37.78, 37.80])
    assert host._export_grid_covers((-122.55, -122.45), (37.785, 37.795))
    assert not host._export_grid_covers((-122.55, -122.45), (37.70, 37.80))
    host.dynamic_resolution_enabled = False
    assert host._export_grid_covers((-122.55, -122.45), (37.70, 37.80))


def map_rows(path):
    """Rows of the page that the map's blue covers."""
    with Image.open(path) as image:
        rgb = np.asarray(image.convert("RGB")).astype(int)
    blue = (rgb[:, :, 2] - rgb[:, :, 0]) > 60
    rows = np.nonzero(blue.any(axis=1))[0]
    return rows.min(), rows.max(), rgb.shape[0]


def test_export_fills_the_page_and_restores_the_view(tmp_path, monkeypatch):
    monkeypatch.setattr(export_utils, "MAP_EXPORT_HIGH_DPI", 40)
    host = Host(*WIDE, grid_extent=[-122.531, -122.499, 37.7849, 37.7901])
    path = tmp_path / "map.png"
    host._save_export_map_png(str(path))
    top, bottom, height = map_rows(path)
    # The map runs from near the title to near the longitude labels.
    assert (bottom - top) / height > 0.8
    # The grid did not cover the taller window, so it was read and drawn again,
    # and the planner's own view was put back afterwards.
    assert len(host.redraws) == 1
    assert np.allclose(host.ax.get_xlim(), WIDE[0]) and np.allclose(host.ax.get_ylim(), WIDE[1])
    assert getattr(host, "_last_user_xlim", None) is None


class ImageryHost(Host):
    """Draws imagery for the export the way the basemap code does, with imshow."""

    def _draw_export_web_layers(self):
        xlim, ylim = self.ax.get_xlim(), self.ax.get_ylim()
        self.ax.imshow(np.zeros((4, 4)), extent=(xlim[0], xlim[1], ylim[0], ylim[1]),
                       cmap="Blues", vmin=-1, vmax=1, zorder=-10)
        self.ax.set_xlim(xlim)
        self.ax.set_ylim(ylim)


def test_imagery_does_not_shrink_the_map(tmp_path, monkeypatch):
    monkeypatch.setattr(export_utils, "MAP_EXPORT_HIGH_DPI", 40)
    host = ImageryHost(*WIDE)  # the grid covers the window, so no redraw
    path = tmp_path / "map.png"
    host._save_export_map_png(str(path))
    top, bottom, height = map_rows(path)
    assert (bottom - top) / height > 0.8


def scale_host(xlim, ylim):
    from sat_planner.mixins.plotting_mixin import PlottingMixin

    class ScaleHost(Host, PlottingMixin):
        pass

    host = ScaleHost(xlim, ylim)
    host.elevation_colorbar = host.figure.colorbar(
        host.ax.images[0], ax=host.ax, fraction=0.1, pad=0.02, aspect=40
    )
    host.elevation_colorbar.set_label("Elevation (m)")
    host.figure.set_size_inches(11, 8.5)
    return host


def scale_extent(host):
    canvas = host.figure.canvas
    canvas.draw()
    box = host.elevation_colorbar.ax.get_tightbbox(canvas.get_renderer())
    return box.transformed(host.figure.transFigure.inverted())


def test_scale_underneath_sits_near_the_bottom_of_the_page():
    host = scale_host(*WIDE)
    _prev, _moved, side = host._lay_out_export_map_page()
    assert side == "horizontal"
    assert abs(scale_extent(host).y0 - host.EXPORT_PAGE_EDGE_MARGIN) < 0.005
    map_box = host.ax.get_position(original=True)
    scale_box = host.elevation_colorbar.ax.get_position()
    assert map_box.y0 < 0.2 and scale_box.y1 < map_box.y0  # still below the map


def test_scale_on_the_right_sits_near_the_right_of_the_page():
    host = scale_host((-122.51, -122.50), (37.70, 37.80))
    _prev, _moved, side = host._lay_out_export_map_page()
    assert side == "vertical"
    assert abs(scale_extent(host).x1 - (1 - host.EXPORT_PAGE_EDGE_MARGIN)) < 0.005
    assert host.elevation_colorbar.ax.get_position().x0 > host.ax.get_position(original=True).x1
