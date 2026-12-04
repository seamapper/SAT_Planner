"""NOAA chart tiles from the map page's local server (sat_planner.maplibre.map_view)."""
import io
import urllib.error
import urllib.request

import pytest

from sat_planner.maplibre import map_view

PNG = b"\x89PNG\r\n\x1a\n" + b"tile"


@pytest.fixture
def server(monkeypatch):
    """The real local server, with the NOAA chart service replaced by `replies`."""
    replies = []

    def fake_urlopen(request, timeout=None):
        reply = replies.pop(0)
        if isinstance(reply, Exception):
            raise reply
        return io.BytesIO(reply)

    monkeypatch.setattr(map_view, "urlopen", fake_urlopen)
    map_view._NOAA_CACHE.clear()
    srv = map_view._AssetServer(map_view._asset_dir())
    srv.start()
    srv.replies = replies
    yield srv
    srv.httpd.shutdown()
    srv.httpd.server_close()
    map_view._NOAA_CACHE.clear()


def get(srv, path):
    """(status, Cache-Control, body). Error statuses are returned, not raised."""
    try:
        with urllib.request.urlopen(f"http://127.0.0.1:{srv.port}{path}", timeout=5) as resp:
            return resp.status, resp.headers.get("Cache-Control"), resp.read()
    except urllib.error.HTTPError as err:
        return err.code, err.headers.get("Cache-Control"), err.read()


def test_tile_is_served_and_cached(server):
    server.replies.append(PNG)
    assert get(server, "/noaa/5/9/11.png") == (200, "public, max-age=86400", PNG)
    # Second request comes from the server's cache: no reply is queued.
    assert get(server, "/noaa/5/9/11.png")[2] == PNG


@pytest.mark.parametrize("failure", [TimeoutError("slow"), b"<html>service error</html>"])
def test_failed_tile_is_a_503_that_is_not_stored(server, failure):
    """MapLibre retries a 503. A 200 blank image would stay on the map."""
    server.replies.append(failure)
    status, cache_control, _body = get(server, "/noaa/5/9/11.png")
    assert (status, cache_control) == (503, "no-store")


def test_failed_tile_is_fetched_again_on_the_next_request(server):
    server.replies.extend([TimeoutError("slow"), PNG])
    assert get(server, "/noaa/5/9/11.png")[0] == 503
    assert get(server, "/noaa/5/9/11.png") == (200, "public, max-age=86400", PNG)


def test_tile_outside_the_map_is_a_blank_image(server):
    status, _cache, body = get(server, "/noaa/2/9/0.png")
    assert status == 200 and body.startswith(b"\x89PNG")
    assert server.replies == []


def test_bathymetry_picture_is_served_without_caching(server):
    number = map_view.publish_bathymetry_png(PNG + b"bathy")
    assert get(server, f"/bathymetry/{number}.png") == (200, "no-store", PNG + b"bathy")


def test_only_the_newest_bathymetry_pictures_are_kept(server):
    numbers = [map_view.publish_bathymetry_png(PNG + bytes([i])) for i in range(map_view._BATHY_KEEP + 1)]
    assert get(server, f"/bathymetry/{numbers[0]}.png")[0] == 404
    assert get(server, f"/bathymetry/{numbers[-1]}.png")[2] == PNG + bytes([map_view._BATHY_KEEP])
    assert get(server, "/bathymetry/999999.png")[0] == 404
