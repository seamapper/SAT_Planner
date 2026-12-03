"""MapLibreView.capture_png: the map picture arrives by callback, with no nested event loop."""
import base64
import os
import time

import pytest

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PyQt6.QtCore import QObject  # noqa: E402
from PyQt6.QtWidgets import QApplication  # noqa: E402

from sat_planner.maplibre import map_view  # noqa: E402

PNG = b"\x89PNG\r\n\x1a\nmap"
DATA_URL = "data:image/png;base64," + base64.b64encode(PNG).decode("ascii")


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


class FakePage:
    def __init__(self):
        self.callbacks = []

    def runJavaScript(self, script, callback):
        self.callbacks.append(callback)


class FakeView(QObject):
    """Just enough of MapLibreView for capture_png."""

    capture_png = map_view.MapLibreView.capture_png
    _png_from_capture = map_view.MapLibreView._png_from_capture

    def __init__(self):
        super().__init__()
        self._startup_applied = True
        self._page = FakePage()
        self.grabbed = 0

    def page(self):
        return self._page

    def _grab_widget_png(self):
        self.grabbed += 1
        return b"widget screenshot"


def wait_for(condition, timeout=2.0):
    end = time.monotonic() + timeout
    while not condition() and time.monotonic() < end:
        QApplication.processEvents()
        time.sleep(0.01)
    return condition()


def test_capture_returns_before_the_page_answers(app):
    view, got = FakeView(), []
    assert view.capture_png(got.append) is True
    assert got == []  # nothing yet: the caller is not blocked waiting
    view.page().callbacks[0](DATA_URL)
    assert got == [PNG]
    assert view._last_capture_includes_overlays is False


def test_second_capture_while_busy_is_ignored(app):
    view, got = FakeView(), []
    view.capture_png(got.append)
    assert view.capture_png(got.append) is False
    view.page().callbacks[0](DATA_URL)
    assert got == [PNG]
    assert view.capture_png(got.append) is True  # free again


def test_timeout_falls_back_to_a_widget_screenshot(app):
    view, got = FakeView(), []
    view.capture_png(got.append, timeout_ms=20)
    assert wait_for(lambda: got)
    assert got == [b"widget screenshot"]
    assert view._last_capture_includes_overlays is True
    # A late page answer after the timeout is ignored.
    view.page().callbacks[0](DATA_URL)
    assert got == [b"widget screenshot"]


def test_unreadable_canvas_falls_back_to_a_widget_screenshot(app):
    view, got = FakeView(), []
    view.capture_png(got.append)
    view.page().callbacks[0]("")
    assert got == [b"widget screenshot"] and view.grabbed == 1


def test_page_not_ready_answers_none(app):
    view, got = FakeView(), []
    view._startup_applied = False
    assert view.capture_png(got.append) is True
    assert got == [None]
    assert view.page().callbacks == []
