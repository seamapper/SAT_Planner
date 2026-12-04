"""The map picture can be built on a background thread without changing it."""
import time

import numpy as np
import pytest

pytest.importorskip("rasterio")
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from sat_planner.mixins.plotting_mixin import PlottingMixin

EXTENT = (-70.0, -69.0, 43.0, 44.0)


class RecordingView:
    def __init__(self):
        self.calls = []

    def show_bathymetry_png(self, png, *bounds):
        self.calls.append(("png", png, bounds))

    def show_bathymetry(self, url, *bounds):
        self.calls.append(("url", url, bounds))


class Host(PlottingMixin):
    def __init__(self, background):
        self._background_picture_builds = background
        self.map_view = RecordingView()
        self.geotiff_extent = list(EXTENT)
        fig, ax = plt.subplots()
        self.figure, self.ax = fig, ax
        z = np.linspace(-200.0, -20.0, 60 * 80).reshape(60, 80)
        z[0, 0] = np.nan
        self.geotiff_hillshade_plot = ax.imshow(
            np.ma.masked_invalid((z - z.min()) / 180.0), cmap="gray", extent=EXTENT, vmin=0, vmax=1)
        self.geotiff_image_plot = ax.imshow(np.ma.masked_invalid(z), cmap="viridis", extent=EXTENT, alpha=0.5)

    def _axes_frame_grid(self):
        return False

    def _sync_map_colorbar_overlay(self):
        pass

    def _map_picture_limit(self):
        return 1800


@pytest.fixture(scope="module")
def qt_app():
    from PyQt6.QtCore import QCoreApplication

    return QCoreApplication.instance() or QCoreApplication([])


def wait_for(condition, app, timeout=10.0):
    end = time.monotonic() + timeout
    while not condition() and time.monotonic() < end:
        app.processEvents()
        time.sleep(0.01)
    return condition()


def test_background_picture_matches_the_direct_one(qt_app):
    direct = Host(background=False)
    direct._sync_maplibre_bathymetry()
    background = Host(background=True)
    background._sync_maplibre_bathymetry()
    assert background.map_view.calls == []  # nothing yet: it is being built
    assert wait_for(lambda: background.map_view.calls, qt_app)
    assert background.map_view.calls == direct.map_view.calls
    kind, png, bounds = direct.map_view.calls[0]
    assert kind == "png" and png.startswith(b"\x89PNG")
    assert bounds == (-70.0, 43.0, -69.0, 44.0)


def test_only_the_newest_picture_is_shown(qt_app):
    host = Host(background=True)
    host._sync_maplibre_bathymetry()
    host._sync_maplibre_bathymetry()
    host._sync_maplibre_bathymetry()
    assert wait_for(lambda: not getattr(host, "_picture_busy", False) and host.map_view.calls, qt_app)
    qt_app.processEvents()
    # The first build was out of date when it finished; the second never ran.
    assert len(host.map_view.calls) == 1


def test_a_stale_result_is_dropped():
    host = Host(background=False)
    host._picture_generation = 5
    host._on_background_picture((4, (b"\x89PNGold", EXTENT), 0.0))
    assert host.map_view.calls == []
    host._on_background_picture((5, (b"\x89PNGnew", (-70.0, 43.0, -69.0, 44.0)), 0.0))
    assert host.map_view.calls == [("png", b"\x89PNGnew", (-70.0, 43.0, -69.0, 44.0))]


def test_clearing_the_map_cancels_a_build_under_way():
    host = Host(background=False)
    host._picture_generation = 7
    host.geotiff_hillshade_plot = host.geotiff_image_plot = None
    host._sync_maplibre_bathymetry()  # nothing to draw: clears the map now
    assert host.map_view.calls == [("url", "", (None, None, None, None))]
    host._on_background_picture((7, (b"\x89PNGold", EXTENT), 0.0))
    assert len(host.map_view.calls) == 1


def test_snapshot_norm_is_a_detached_copy():
    host = Host(background=False)
    _data, _cmap, norm, _alpha = host._image_parts(host.geotiff_image_plot)
    original = host.geotiff_image_plot.norm
    assert norm is not original and norm.callbacks is not original.callbacks
    norm.vmin = -1000.0
    assert original.vmin != -1000.0
