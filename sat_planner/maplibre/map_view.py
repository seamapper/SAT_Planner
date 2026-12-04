"""
Local MapLibre map embedded in the main window.

MapLibre GL JS is served from this package over 127.0.0.1 so the page loads
offline and its WebGL worker is allowed to start. Survey lines are copied
onto this map from the matplotlib axes after each redraw. World imagery is a
remote tile layer. NOAA ENC charts are the same Maritime Chart Service export
the desktop app already uses, served here as {z}/{x}/{y} tiles.
"""
import logging
import base64
import json
import math
import mimetypes
import os
import re
import sys
import threading
import time
from collections import OrderedDict
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from urllib.request import Request, urlopen

from PyQt6.QtCore import QFile, QObject, QTimer, QUrl, pyqtSignal, pyqtSlot
from PyQt6.QtWebChannel import QWebChannel
from PyQt6.QtWebEngineCore import QWebEnginePage, QWebEngineSettings
from PyQt6.QtWebEngineWidgets import QWebEngineView

from sat_planner.constants import PLANNING_PLACEHOLDER_TEXT
from sat_planner.utils_ui import get_about_program_info, media_path

mimetypes.add_type("application/javascript", ".js")
mimetypes.add_type("text/css", ".css")

_server_lock = threading.Lock()
_server = None

# Same ArcGIS World Imagery template basemap_mixin downloads for the hidden canvas.
IMAGERY_TILE_URL = "https://services.arcgisonline.com/ArcGIS/rest/services/World_Imagery/MapServer/tile/{z}/{y}/{x}"
_NOAA_EXPORT_URL = (
    "https://gis.charttools.noaa.gov/arcgis/rest/services/MCS/NOAAChartDisplay/"
    "MapServer/exts/MaritimeChartService/MapServer/export"
)
_NOAA_TILE_PATH = re.compile(r"^/noaa/(\d+)/(\d+)/(\d+)\.png$")
_NOAA_CACHE = OrderedDict()
_NOAA_CACHE_LOCK = threading.Lock()
_NOAA_CACHE_LIMIT = 128
_MERCATOR_LIMIT = 20037508.342789244
# Bathymetry pictures the map downloads from this server, newest last. A few
# are kept so a download already under way, or a page reload, still finds its
# picture.
_BATHY_PATH = re.compile(r"^/bathymetry/(\d+)\.png$")
_BATHY_IMAGES = OrderedDict()
_BATHY_LOCK = threading.Lock()
_BATHY_KEEP = 3
_bathy_counter = 0
# 1×1 transparent PNG, returned when a chart tile cannot be fetched.
_TRANSPARENT_PNG = base64.b64decode(
    "iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAAC0lEQVQI12NgAAIAAAUAAeImBZsAAAAASUVORK5CYII="
)


logger = logging.getLogger(__name__)


def publish_bathymetry_png(png):
    """Keep a bathymetry PNG for the map to download; returns its number."""
    global _bathy_counter
    with _BATHY_LOCK:
        _bathy_counter += 1
        number = _bathy_counter
        _BATHY_IMAGES[number] = bytes(png)
        while len(_BATHY_IMAGES) > _BATHY_KEEP:
            _BATHY_IMAGES.popitem(last=False)
    return number


def bathymetry_png(number):
    """The published PNG with this number, or None once it has been dropped."""
    with _BATHY_LOCK:
        return _BATHY_IMAGES.get(int(number))


def _asset_dir():
    """Directory that holds index.html and the MapLibre files."""
    if getattr(sys, "frozen", False):
        base = getattr(sys, "_MEIPASS", os.path.dirname(sys.executable))
        return os.path.join(base, "sat_planner", "maplibre")
    return os.path.dirname(os.path.abspath(__file__))


def _qwebchannel_source():
    """Qt's qwebchannel.js, shipped as a Qt resource."""
    qfile = QFile(":/qtwebchannel/qwebchannel.js")
    if not qfile.open(QFile.OpenModeFlag.ReadOnly):
        return b""
    return bytes(qfile.readAll())


def _tile_bbox_3857(z, x, y):
    """Web Mercator bounds of one XYZ tile, as an ArcGIS export bbox string."""
    n = 2 ** z
    west = x / n * 360.0 - 180.0
    east = (x + 1) / n * 360.0 - 180.0
    north = math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * y / n))))
    south = math.degrees(math.atan(math.sinh(math.pi * (1 - 2 * (y + 1) / n))))

    def lon_to_m(lon):
        return lon * _MERCATOR_LIMIT / 180.0

    def lat_to_m(lat):
        lat = max(-85.05112878, min(85.05112878, lat))
        rad = math.radians(lat)
        return math.log(math.tan(math.pi / 4.0 + rad / 2.0)) * _MERCATOR_LIMIT / math.pi

    return f"{lon_to_m(west)},{lat_to_m(south)},{lon_to_m(east)},{lat_to_m(north)}"


def _noaa_tile_png(z, x, y):
    """Fetch one NOAA ENC tile. Returns (png_bytes, ok).

    A failed fetch gives (None, False). Failures are not cached, so the next
    request for that tile tries the chart service again.
    """
    key = (z, x, y)
    with _NOAA_CACHE_LOCK:
        cached = _NOAA_CACHE.get(key)
        if cached is not None:
            _NOAA_CACHE.move_to_end(key)
            return cached, True
    data = None
    try:
        bbox = _tile_bbox_3857(z, x, y)
        query = (
            f"bbox={bbox}&bboxSR=3857&imageSR=3857&size=256,256&format=png"
            "&transparent=true&f=image&layers=show:0,1,2,3,4,5,6,7"
        )
        req = Request(f"{_NOAA_EXPORT_URL}?{query}", headers={"User-Agent": "SAT_Planner"})
        with urlopen(req, timeout=12) as response:
            payload = response.read()
        if payload.startswith(b"\x89PNG"):
            data = payload
    except Exception:
        data = None
    if data is None:
        return None, False
    with _NOAA_CACHE_LOCK:
        _NOAA_CACHE[key] = data
        _NOAA_CACHE.move_to_end(key)
        while len(_NOAA_CACHE) > _NOAA_CACHE_LIMIT:
            _NOAA_CACHE.popitem(last=False)
    return data, True


def _handler_class(directory):
    class _QuietHandler(SimpleHTTPRequestHandler):
        def __init__(self, *args, **kwargs):
            super().__init__(*args, directory=directory, **kwargs)

        def do_GET(self):
            path = self.path.split("?", 1)[0]
            if path == "/qwebchannel.js":
                data = _qwebchannel_source()
                self._send_bytes(data, "application/javascript", data != b"")
                return
            match = _BATHY_PATH.match(path)
            if match:
                data = bathymetry_png(match.group(1))
                if data is None:
                    self._send_bytes(b"Bathymetry picture no longer kept", "text/plain", False, no_store=True)
                else:
                    self._send_bytes(data, "image/png", True, no_store=True)
                return
            match = _NOAA_TILE_PATH.match(path)
            if match:
                z, x, y = (int(part) for part in match.groups())
                limit = 2 ** z
                if z > 18 or x >= limit or y >= limit:
                    self._send_bytes(_TRANSPARENT_PNG, "image/png", True)
                    return
                data, fetched = _noaa_tile_png(z, x, y)
                if fetched:
                    self._send_bytes(data, "image/png", True, cache=True)
                else:
                    # 503, not a blank image: the map marks the tile as failed
                    # and asks for it again (see retryNoaaTile in index.html).
                    # MapLibre treats 404 as "no tile here" and would not retry.
                    self._send_bytes(b"NOAA chart tile unavailable", "text/plain", True,
                                     no_store=True, status=503)
                return
            super().do_GET()

        def _send_bytes(self, data, content_type, ok, cache=False, no_store=False, status=None):
            self.send_response(status if status is not None else (200 if ok else 404))
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(data)))
            if no_store:
                self.send_header("Cache-Control", "no-store")
            elif cache:
                self.send_header("Cache-Control", "public, max-age=86400")
            self.end_headers()
            self.wfile.write(data)

        def log_message(self, format, *args):
            return

    return _QuietHandler


class _AssetServer(threading.Thread):
    """Serve the map page on localhost. One server is shared by the process."""

    def __init__(self, directory):
        super().__init__(name="sat-maplibre", daemon=True)
        self.httpd = ThreadingHTTPServer(("127.0.0.1", 0), _handler_class(directory))
        self.port = self.httpd.server_address[1]

    def run(self):
        self.httpd.serve_forever()


def _startup_logo_data_url():
    """CCOM mark used on the empty-map screen, as a data URL."""
    path = media_path("CCOM.png")
    if not os.path.isfile(path):
        return ""
    try:
        with open(path, "rb") as handle:
            encoded = base64.b64encode(handle.read()).decode("ascii")
    except OSError:
        return ""
    return "data:image/png;base64," + encoded


def _startup_overlay_info():
    """About text and logo shown until a plan or bathymetry grid is on the map."""
    try:
        import sat_planner.app_core as app_core

        about = get_about_program_info(source_path=app_core.__file__)
    except Exception:
        about = get_about_program_info()
    return {
        "title": about.get("title", ""),
        "frozen": about.get("compile_date", ""),
        "logo": _startup_logo_data_url(),
        "author": about.get("author", ""),
        "email": about.get("email", ""),
        "institution": about.get("institution", ""),
        "grant": about.get("grant", ""),
        "license": about.get("license", ""),
        "message": PLANNING_PLACEHOLDER_TEXT,
    }


def map_page_url():
    """Start the asset server if needed and return the map page URL."""
    global _server
    with _server_lock:
        if _server is None:
            directory = _asset_dir()
            if not os.path.isfile(os.path.join(directory, "index.html")):
                raise FileNotFoundError(f"Map page is missing: {directory}")
            _server = _AssetServer(directory)
            _server.start()
    return f"http://127.0.0.1:{_server.port}/index.html"


class _MapPage(QWebEnginePage):
    def javaScriptConsoleMessage(self, level, message, line_number, source_id):
        if level == QWebEnginePage.JavaScriptConsoleMessageLevel.InfoMessageLevel:
            return
        print(f"maplibre: {message} ({source_id}:{line_number})")


class _MapBridge(QObject):
    """Object the map page calls when the user clicks, moves, or finishes a pan."""

    def __init__(self, view):
        super().__init__(view)
        self._view = view

    @pyqtSlot(float, float, float, str)
    def mapClick(self, lon, lat, button, activity):
        self._view.mapClicked.emit(float(lon), float(lat), int(button), str(activity or ""))

    @pyqtSlot(float, float, float)
    def mapPress(self, lon, lat, button):
        self._view.mapPressed.emit(float(lon), float(lat), int(button))

    @pyqtSlot(float, float, float)
    def mapRelease(self, lon, lat, button):
        self._view.mapReleased.emit(float(lon), float(lat), int(button))

    @pyqtSlot(float, float)
    def mapMove(self, lon, lat):
        self._view.mapMoved.emit(float(lon), float(lat))

    @pyqtSlot(float, float, float, float)
    def viewChanged(self, west, south, east, north):
        self._view.viewChanged.emit(float(west), float(south), float(east), float(north))

    @pyqtSlot()
    def homeClicked(self):
        self._view.homeClicked.emit()

    @pyqtSlot(float, float, float)
    def bathymetryTiming(self, arrived_ms, loaded_ms, drawn_ms):
        """How long the map took to receive, load and first draw a bathymetry picture."""
        logger.debug(
            "Map picture on the map: call arrived after %.0f ms, loaded after %.0f ms, drawn after %.0f ms",
            arrived_ms, loaded_ms, drawn_ms,
        )


class MapLibreView(QWebEngineView):
    """MapLibre map with a Qt channel for pointer events and drawing commands."""

    mapClicked = pyqtSignal(float, float, int, str)
    mapMoved = pyqtSignal(float, float)
    mapPressed = pyqtSignal(float, float, int)
    mapReleased = pyqtSignal(float, float, int)
    viewChanged = pyqtSignal(float, float, float, float)
    homeClicked = pyqtSignal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self._startup_applied = False
        self._startup_dismissed = False
        self._pending_plan = None
        self._pending_bathymetry = None
        self._pending_cursor = None
        self._pending_profile_cursor = None
        self._pending_hover = None
        self._pending_colorbar = None
        self._pending_legend = None
        self._pending_measurement = None
        self._measurement_cleared = False
        self._pending_web_layers = None
        self._pending_fit = None
        page = _MapPage(self)
        self._bridge = _MapBridge(self)
        self._channel = QWebChannel(page)
        self._channel.registerObject("bridge", self._bridge)
        page.setWebChannel(self._channel)
        self.setPage(page)
        settings = self.settings()
        settings.setAttribute(QWebEngineSettings.WebAttribute.JavascriptEnabled, True)
        settings.setAttribute(QWebEngineSettings.WebAttribute.LocalContentCanAccessRemoteUrls, True)
        settings.setAttribute(QWebEngineSettings.WebAttribute.WebGLEnabled, True)
        self.loadFinished.connect(self._on_load_finished)
        self.load(QUrl(map_page_url()))

    def _run(self, script):
        if self._startup_applied:
            self.page().runJavaScript(script)

    def _on_load_finished(self, ok):
        if not ok or self._startup_applied:
            return
        self._startup_applied = True
        self._run(
            "if (window.setStartup) window.setStartup({info});".format(
                info=json.dumps(_startup_overlay_info()),
            )
        )
        if self._startup_dismissed:
            self.dismiss_startup()
        if self._pending_web_layers is not None:
            self.set_web_layers(*self._pending_web_layers)
        if self._pending_bathymetry is not None:
            self.show_bathymetry(*self._pending_bathymetry)
        if self._pending_plan is not None:
            collection, bounds = self._pending_plan
            self.show_plan(collection, bounds)
        if self._pending_fit is not None:
            self.fit_bounds(*self._pending_fit)
        if self._pending_cursor is not None:
            self.set_cursor(self._pending_cursor)
        if self._pending_profile_cursor is not None:
            self.set_profile_cursor(*self._pending_profile_cursor)
        if self._pending_hover is not None:
            self.set_hover(self._pending_hover)
        if self._pending_colorbar is not None:
            self.set_colorbar(*self._pending_colorbar)
        if self._pending_legend is not None:
            self.set_legend(*self._pending_legend)
        if self._pending_measurement is not None:
            self.set_measurement(*self._pending_measurement)
        elif getattr(self, "_measurement_cleared", False):
            self.set_measurement(None, None, None, None, False)

    def dismiss_startup(self):
        """Hide the logo and about text, and keep it hidden."""
        self._startup_dismissed = True
        self._run("if (window.dismissStartup) window.dismissStartup();")

    def show_plan(self, collection, bounds=None):
        """Draw a GeoJSON feature collection and optionally fit the view to bounds."""
        self._pending_plan = (collection, bounds)
        self._run(
            "if (window.setPlan) window.setPlan({collection}, {bounds});".format(
                collection=json.dumps(collection),
                bounds=json.dumps(bounds),
            )
        )

    def set_web_layers(self, imagery_on, noaa_on, noaa_opacity):
        """Show or hide World Imagery tiles and the NOAA ENC tile overlay."""
        opacity = max(0.0, min(1.0, float(noaa_opacity)))
        self._pending_web_layers = (bool(imagery_on), bool(noaa_on), opacity)
        self._run(
            "if (window.setWebLayers) window.setWebLayers({imagery}, {noaa}, {opacity}, {tiles});".format(
                imagery="true" if imagery_on else "false",
                noaa="true" if noaa_on else "false",
                opacity=json.dumps(opacity),
                tiles=json.dumps([IMAGERY_TILE_URL]),
            )
        )

    def fit_bounds(self, west, south, east, north):
        """Move the map to a longitude/latitude window without changing the drawing."""
        self._pending_fit = (west, south, east, north)
        self._run(
            "if (window.fitView) window.fitView({west}, {south}, {east}, {north});".format(
                west=json.dumps(west),
                south=json.dumps(south),
                east=json.dumps(east),
                north=json.dumps(north),
            )
        )

    def show_bathymetry(self, data_url, west, south, east, north):
        """Replace the bathymetry image. An empty url removes it."""
        self._pending_bathymetry = (data_url, west, south, east, north)
        self._run(
            "if (window.setBathymetry) window.setBathymetry({url}, {west}, {south}, {east}, {north}, {sent});".format(
                url=json.dumps(data_url or ""),
                west=json.dumps(west),
                south=json.dumps(south),
                east=json.dumps(east),
                north=json.dumps(north),
                sent=json.dumps(time.time() * 1000.0),
            )
        )

    def show_bathymetry_png(self, png, west, south, east, north):
        """Replace the bathymetry image with PNG bytes served from the local server."""
        map_page_url()  # make sure the server is running
        number = publish_bathymetry_png(png)
        url = f"http://127.0.0.1:{_server.port}/bathymetry/{number}.png"
        self.show_bathymetry(url, west, south, east, north)

    def set_cursor(self, css_cursor):
        """Set the map canvas cursor. An empty string restores the default."""
        self._pending_cursor = css_cursor or ""
        self._run("if (window.setCursor) window.setCursor({cursor});".format(cursor=json.dumps(self._pending_cursor)))

    def set_profile_cursor(self, lon, lat):
        """Show or clear the marker for the profile pointer's distance along the line."""
        if lon is None or lat is None:
            self._pending_profile_cursor = None
            self._run("if (window.setProfileCursor) window.setProfileCursor(NaN, NaN);")
            return
        lon = float(lon)
        lat = float(lat)
        self._pending_profile_cursor = (lon, lat)
        self._run(
            "if (window.setProfileCursor) window.setProfileCursor({lon}, {lat});".format(
                lon=json.dumps(lon),
                lat=json.dumps(lat),
            )
        )

    def set_measurement(self, start_lon, start_lat, end_lon, end_lat, dashed=False):
        """Draw or clear the orange measurement line on the overview map."""
        if start_lon is None or start_lat is None or end_lon is None or end_lat is None:
            self._pending_measurement = None
            self._measurement_cleared = True
            self._run("if (window.setMeasurement) window.setMeasurement(NaN, NaN, NaN, NaN, false);")
            return
        self._measurement_cleared = False
        self._pending_measurement = (
            float(start_lon),
            float(start_lat),
            float(end_lon),
            float(end_lat),
            bool(dashed),
        )
        lon1, lat1, lon2, lat2, dashed = self._pending_measurement
        self._run(
            "if (window.setMeasurement) window.setMeasurement({lon1}, {lat1}, {lon2}, {lat2}, {dashed});".format(
                lon1=json.dumps(lon1),
                lat1=json.dumps(lat1),
                lon2=json.dumps(lon2),
                lat2=json.dumps(lat2),
                dashed="true" if dashed else "false",
            )
        )

    def set_hover(self, text):
        """Show or clear the hover readout on the map."""
        self._pending_hover = text or ""
        self._run("if (window.setHover) window.setHover({text});".format(text=json.dumps(self._pending_hover)))

    def set_legend(self, data_url, visible):
        """Show or hide the survey-line legend on the map."""
        self._pending_legend = (data_url or "", bool(visible))
        self._run(
            "if (window.setLegend) window.setLegend({url}, {visible});".format(
                url=json.dumps(data_url or ""),
                visible="true" if visible else "false",
            )
        )

    def set_colorbar(self, data_url, visible):
        """Show or hide the depth/slope colorbar image on the map."""
        self._pending_colorbar = (data_url or "", bool(visible))
        self._run(
            "if (window.setColorbar) window.setColorbar({url}, {visible});".format(
                url=json.dumps(data_url or ""),
                visible="true" if visible else "false",
            )
        )

    def capture_png(self, on_done, timeout_ms=4000):
        """Capture the on-screen map, then call on_done(png_bytes) once it is ready.

        Returns at once: True if a capture started, False if one is already
        running (on_done is then not called). on_done gets None when the page
        is not ready or nothing could be captured. Afterwards
        _last_capture_includes_overlays says whether the picture already shows
        the legend and colorbar (a widget screenshot does; the page canvas does not).
        """
        if getattr(self, "_capturing_png", False):
            return False
        if not self._startup_applied:
            on_done(None)
            return True
        self._capturing_png = True
        state = {"done": False}
        timer = QTimer(self)
        timer.setSingleShot(True)

        def finish(payload):
            if state["done"]:
                return  # the timeout and the page answer can both arrive
            state["done"] = True
            timer.stop()
            timer.deleteLater()
            self._capturing_png = False
            on_done(self._png_from_capture(payload))

        timer.timeout.connect(lambda: finish(None))
        script = (
            "(function(){ try {"
            " if (window.captureMapPngNow) return window.captureMapPngNow();"
            " return '';"
            " } catch (e) { return ''; } })()"
        )
        timer.start(int(timeout_ms))
        self.page().runJavaScript(script, finish)
        return True

    def _png_from_capture(self, payload):
        """PNG bytes from the page's data URL, else a screenshot of the widget."""
        if isinstance(payload, str) and "," in payload and payload.startswith("data:image/png"):
            try:
                data = base64.b64decode(payload.split(",", 1)[1])
            except ValueError:
                logger.debug("Map capture was not valid base64", exc_info=True)
            else:
                self._last_capture_includes_overlays = False
                return data
        self._last_capture_includes_overlays = True
        return self._grab_widget_png()

    def _grab_widget_png(self):
        """Screenshot the map widget when the page canvas cannot be read."""
        from PyQt6.QtCore import QBuffer, QIODevice

        pixmap = self.grab()
        if pixmap.isNull() or pixmap.width() < 2 or pixmap.height() < 2:
            return None
        image = pixmap.toImage()
        if image.isNull():
            return None
        corners = (
            image.pixelColor(0, 0),
            image.pixelColor(image.width() - 1, 0),
            image.pixelColor(0, image.height() - 1),
            image.pixelColor(image.width() // 2, image.height() // 2),
        )
        if len({(color.red(), color.green(), color.blue()) for color in corners}) < 2:
            return None
        buffer = QBuffer()
        buffer.open(QIODevice.OpenModeFlag.WriteOnly)
        if not image.save(buffer, "PNG"):
            return None
        return bytes(buffer.data())
