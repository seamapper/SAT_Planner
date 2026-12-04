"""ADCP calibration profile: the GeoTIFF is sampled once for all circle segments."""
import numpy as np
import pytest
from matplotlib.figure import Figure

from sat_planner.mixins.adcp_mixin import AdcpMixin


pyproj = pytest.importorskip("pyproj")


class FakeCanvas:
    def draw_idle(self):
        pass


class AdcpHost(AdcpMixin):
    def __init__(self):
        self.profile_fig = Figure()
        self.profile_ax = self.profile_fig.add_subplot(111)
        self.profile_canvas = FakeCanvas()
        self.sample_calls = []
        self.track = None
        geod = pyproj.Geod(ellps="WGS84")
        for n, (clat, clon), clockwise in ((1, (43.0, -70.0), True), (2, (43.0, -69.98), False)):
            start = geod.fwd(clon, clat, 0.0, 500.0)
            segments, _ = self._adcp_build_circle_segments((clat, clon), (start[1], start[0]), clockwise=clockwise)
            setattr(self, f"adcp_circle{n}_segments", segments)

    def _adcp_geod(self):
        return pyproj.Geod(ellps="WGS84")

    def _get_profile_data_from_geotiff(self, lats, lons):
        self.sample_calls.append(len(lats))
        lats = np.asarray(lats, dtype=float)
        lons = np.asarray(lons, dtype=float)
        return -1000.0 * lats - lons, lats * 0.0 + 2.0, None

    def _remember_profile_track(self, dists, lats, lons, elevations, slopes):
        self.track = (dists, lats, lons, elevations, slopes)

    def _clear_profile_track(self):
        self.track = None

    def _show_profile_planning_placeholder(self):
        raise AssertionError("plan should be complete")


def test_adcp_profile_samples_once_and_matches_per_segment():
    host = AdcpHost()
    assert host._adcp_plan_complete()
    host._draw_adcp_profile()

    segments = host.adcp_circle1_segments + host.adcp_circle2_segments
    assert host.sample_calls == [25 * len(segments)]

    dists, lats, lons, elevations, slopes = host.track
    expected_lats = np.concatenate([np.linspace(s[0][0], s[1][0], 25) for s in segments])
    expected_lons = np.concatenate([np.linspace(s[0][1], s[1][1], 25) for s in segments])
    np.testing.assert_allclose(lats, expected_lats)
    np.testing.assert_allclose(lons, expected_lons)
    np.testing.assert_allclose(elevations, -1000.0 * expected_lats - expected_lons)
    assert slopes == [2.0] * len(expected_lats)
    assert np.all(np.diff(dists) >= 0)
    assert len(host.profile_ax.get_lines()) == len(segments)


def test_adcp_profile_without_elevation_source_clears_track():
    host = AdcpHost()
    host.track = "old"
    host._get_profile_data_from_geotiff = lambda lats, lons: (None, None, None)
    host._draw_adcp_profile()
    assert host.track is None
    assert host.profile_ax.get_lines() == []
