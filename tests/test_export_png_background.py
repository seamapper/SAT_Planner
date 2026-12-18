"""Exported PNGs have a white page around the map, its labels and titles."""
import io

import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from PIL import Image

from sat_planner import export_utils
from sat_planner.mixins.plotting_mixin import PlottingMixin


def make_figure():
    fig = Figure(figsize=(4, 3), dpi=50)
    FigureCanvasAgg(fig)
    ax = fig.add_subplot(111)
    ax.imshow(np.arange(100.0).reshape(10, 10), extent=(-70, -69, 43, 44))
    ax.set_title("Map")
    return fig, ax


def corner_rgba(path):
    with Image.open(path) as image:
        return image.convert("RGBA").getpixel((0, 0))


class Host(PlottingMixin):
    def __init__(self, fig, ax):
        self.figure, self.ax = fig, ax
        self.map_view = None
        self.high_res_screenshot_var = True

    def _terrain_artists_present(self):
        return True


def test_map_picture_leaves_the_figure_background_as_it_was(tmp_path):
    fig, ax = make_figure()
    before = fig.patch.get_facecolor(), fig.patch.get_alpha()
    png, bounds = Host(fig, ax)._terrain_png()
    assert png.startswith(b"\x89PNG") and bounds is not None
    assert (fig.patch.get_facecolor(), fig.patch.get_alpha()) == before

    path = tmp_path / "map.png"
    export_utils.save_export_png(fig, str(path), save_low=False, dpi=50)
    assert corner_rgba(path) == (255, 255, 255, 255)


def test_export_is_white_even_with_a_see_through_figure(tmp_path):
    fig, _ax = make_figure()
    fig.patch.set_alpha(0)
    path = tmp_path / "map.png"
    high, low = export_utils.save_export_png(fig, str(path), dpi=50, low_match_figure=True, low_dpi=30)
    assert corner_rgba(high) == (255, 255, 255, 255)
    assert corner_rgba(low) == (255, 255, 255, 255)
    assert fig.patch.get_alpha() == 0  # the figure itself is left alone
