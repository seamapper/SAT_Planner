"""Overview schedule, transit and save-file logic in sat_planner.overview_planner."""
import json
import xml.etree.ElementTree as ET
from datetime import datetime

import pytest

from sat_planner import overview_planner as op
from sat_planner.overview_planner import Stop

NM = 1852.0


def point(name, lat, lon, minutes=0.0, uid=None):
    stop = Stop(kind="point", name=name, lat=lat, lon=lon, duration_min=minutes)
    if uid:
        stop.uid = uid
    return stop


def write_plan(folder, name, info_text, lines_lonlat):
    info = folder / f"{name}_info.txt"
    info.write_text(info_text, encoding="utf-8")
    features = [
        {"type": "Feature", "properties": {}, "geometry": {"type": "LineString", "coordinates": line}}
        for line in lines_lonlat
    ]
    (folder / f"{name}.geojson").write_text(
        json.dumps({"type": "FeatureCollection", "features": features}), encoding="utf-8"
    )
    return str(info)


class TestInfoText:
    @pytest.mark.parametrize("text, minutes", [
        ("Grand total (speed + turns): 95.5 min\nTotal Time: 10 min", 95.5),
        ("Total Survey Time: 40 min\nTotal Time: 55.0 min", 55.0),
        ("  Estimated Time: 12 min", 12.0),
        ("Nothing useful here", None),
        ("", None),
    ])
    def test_duration(self, text, minutes):
        assert op.duration_minutes_from_info(text) == minutes

    @pytest.mark.parametrize("text, kind", [
        ("ADCP CALIBRATION PLAN", "ADCP"),
        ("Calibration survey", "Calibration"),
        ("Reference Survey", "Accuracy"),
        ("Line plan", "Line"),
        ("", "Test"),
    ])
    def test_test_type(self, text, kind):
        assert op.test_type_from_info(text) == kind

    def test_geojson_beside_info(self, tmp_path):
        info = tmp_path / "SiteA_info.txt"
        assert op.geojson_path_for_info(str(info)) == str(tmp_path / "SiteA.geojson")


class TestLoadPlan:
    def test_complete_plan(self, tmp_path):
        info = write_plan(tmp_path, "SiteA", "CALIBRATION\nTotal Time: 90 min\n",
                          [[[-70.0, 43.0], [-70.1, 43.0]], [[-70.1, 43.1], [-70.2, 43.1]]])
        stop, warning = op.load_plan(info)
        assert warning == ""
        assert (stop.name, stop.test_type, stop.duration_min) == ("SiteA", "Calibration", 90.0)
        assert stop.endpoints() == ((43.0, -70.0), (43.1, -70.2))

    def test_missing_geojson_and_time_are_reported(self, tmp_path):
        info = tmp_path / "SiteB_info.txt"
        info.write_text("Nothing\n")
        stop, warning = op.load_plan(str(info))
        assert "no total time" in warning and "no GeoJSON" in warning
        assert stop.duration_min == 0.0

    def test_missing_info_file(self, tmp_path):
        stop, warning = op.load_plan(str(tmp_path / "Gone_info.txt"))
        assert stop.note == "Info file not found" and "not found" in warning


class TestEndpoints:
    def make_plan(self):
        return Stop(kind="plan", name="P", lines=[[[-70.0, 43.0], [-70.1, 43.0]], [[-70.2, 43.2], [-70.3, 43.2]]])

    def test_swap_and_clear(self):
        plan = self.make_plan()
        assert op.swap_endpoints(plan) is True
        assert plan.endpoints() == ((43.2, -70.3), (43.0, -70.0))
        op.clear_end_overrides(plan)
        assert plan.endpoints() == ((43.0, -70.0), (43.2, -70.3))

    def test_override_replaces_one_end(self):
        plan = self.make_plan()
        plan.arrive_lat, plan.arrive_lon = 43.2, -70.2
        assert plan.endpoints() == ((43.2, -70.2), (43.2, -70.3))

    def test_points_cannot_be_swapped(self):
        assert op.swap_endpoints(point("A", 1, 2)) is False

    def test_nearest_line_end(self):
        end, meters = op.nearest_line_end(self.make_plan(), 43.2001, -70.3)
        assert end == (43.2, -70.3) and meters < 20


class TestTransit:
    def test_one_nautical_mile_at_six_knots_is_ten_minutes(self):
        # One minute of latitude along a meridian is close to one nautical mile.
        distance, minutes = op.transit_between((43.0, -70.0), (43.0 + 1 / 60, -70.0), 6.0)
        assert distance == pytest.approx(NM, rel=0.01)
        assert minutes == pytest.approx(10.0, rel=0.01)

    def test_zero_speed_gives_zero_time(self):
        distance, minutes = op.transit_between((0, 0), (0, 1), 0)
        assert distance > 0 and minutes == 0.0

    def test_missing_end_gives_nothing(self):
        assert op.transit_between(None, (0, 0), 10) == (0.0, 0.0)

    def test_pyproj_and_fallback_distances_agree(self, monkeypatch):
        with_pyproj = op.geodesic_meters(43.0, -70.0, 44.0, -69.0)
        import builtins
        real_import = builtins.__import__

        def no_pyproj(name, *args, **kwargs):
            if name == "pyproj":
                raise ImportError
            return real_import(name, *args, **kwargs)

        monkeypatch.setattr(builtins, "__import__", no_pyproj)
        assert op.geodesic_meters(43.0, -70.0, 44.0, -69.0) == pytest.approx(with_pyproj, rel=0.005)


class TestSchedule:
    def stops(self):
        return [point("A", 43.0, -70.0, 30, "a"), point("B", 43.0 + 1 / 60, -70.0, 15, "b")]

    def test_rows_and_clock(self):
        start = datetime(2026, 12, 3, 8, 0)
        rows = op.build_schedule(self.stops(), 6.0, start)
        assert [r.kind for r in rows] == ["point", "transit", "point"]
        assert rows[0].end == datetime(2026, 12, 3, 8, 30)
        assert rows[1].duration_min == pytest.approx(10.0, rel=0.01)
        # 30 min + about 10 min transit + 15 min. A minute of latitude is not exactly 1 nm.
        assert abs((rows[2].end - datetime(2026, 12, 3, 8, 55)).total_seconds()) < 30

    def test_without_a_start_there_are_no_clock_times(self):
        rows = op.build_schedule(self.stops(), 6.0)
        assert all(r.start is None and r.end is None for r in rows)

    def test_custom_speed_lead_and_duration(self):
        stops = self.stops()
        rows = op.build_schedule(stops, 6.0, transit_speeds={("a", "b"): 12.0})
        assert rows[1].speed_kts == 12.0
        assert rows[1].duration_min == pytest.approx(5.0, rel=0.01)
        rows = op.build_schedule(stops, 6.0, datetime(2026, 1, 1, 8, 0),
                                 transit_leads={("a", "b"): 20}, transit_durations={("a", "b"): 45})
        assert rows[1].lead_min == 20 and rows[1].duration_min == 45
        assert rows[1].start == datetime(2026, 1, 1, 8, 50)

    def test_first_stop_lead_is_ignored(self):
        stops = self.stops()
        stops[0].lead_min = 60
        rows = op.build_schedule(stops, 6.0, datetime(2026, 1, 1, 8, 0))
        assert rows[0].start == datetime(2026, 1, 1, 8, 0)

    def test_occupied_minutes_never_negative(self):
        stop = point("A", 0, 0, 10)
        stop.adjust_min = -30
        assert stop.occupied_minutes() == 0.0

    def test_format_schedule_total_and_day_heading(self):
        start = datetime(2026, 12, 3, 8, 0)
        rows = op.build_schedule(self.stops(), 6.0, start)
        text = op.format_schedule(rows, start)
        assert text.splitlines()[0] == "Thursday 03 Dec 2026"
        assert text.splitlines()[-1] == "Total 55.0 min"

    def test_format_schedule_empty(self):
        assert "Load test plans" in op.format_schedule([])


class TestActivityClock:
    def stops(self):
        return [point("A", 43.0, -70.0, 30, "a"), point("B", 43.0 + 1 / 60, -70.0, 15, "b")]

    def test_without_a_start_typing_a_time_places_the_sequence(self):
        stops = self.stops()
        start, changed = op.apply_activity_clock(stops, "stop", 1, "start", datetime(2026, 1, 1, 9, 0),
                                                 None, 6.0, {}, {}, {})
        assert changed
        rows = op.build_schedule(stops, 6.0, start)
        assert abs((rows[2].start - datetime(2026, 1, 1, 9, 0)).total_seconds()) < 60

    def test_new_end_changes_that_stop_only(self):
        stops = self.stops()
        start = datetime(2026, 1, 1, 8, 0)
        _start, changed = op.apply_activity_clock(stops, "stop", 0, "end", datetime(2026, 1, 1, 9, 0),
                                                  start, 6.0, {}, {}, {})
        assert changed and stops[0].occupied_minutes() == pytest.approx(60.0)

    def test_new_start_on_a_transit_adds_a_lead(self):
        stops = self.stops()
        leads = {}
        op.apply_activity_clock(stops, "transit", 0, "start", datetime(2026, 1, 1, 8, 45),
                                datetime(2026, 1, 1, 8, 0), 6.0, {}, leads, {})
        assert leads == {("a", "b"): pytest.approx(15.0)}

    def test_out_of_range_index_does_nothing(self):
        start = datetime(2026, 1, 1, 8, 0)
        assert op.apply_activity_clock(self.stops(), "stop", 5, "start", start, start, 6, {}, {}, {}) == (start, False)


@pytest.mark.parametrize("text, expected", [
    ("2026-12-03 14:05", datetime(2026, 12, 3, 14, 5)),
    ("2026-12-03T14:05:59", datetime(2026, 12, 3, 14, 5)),
    ("12/03/2026 02:05 PM", datetime(2026, 12, 3, 14, 5)),
    ("14:05", datetime(2026, 1, 2, 14, 5)),
    ("", None),
    ("soon", None),
])
def test_parse_clock(text, expected):
    assert op.parse_clock(text, default=datetime(2026, 1, 2, 8, 0)) == expected


def test_save_and_reload_overview(tmp_path):
    info = write_plan(tmp_path, "SiteA", "Total Time: 90 min\n", [[[-70.0, 43.0], [-70.1, 43.0]]])
    plan, _ = op.load_plan(info)
    plan.uid, plan.extra_min, plan.flipped = "p1", 5.0, True
    stops = [plan, point("Dock", 43.07, -70.71, 20, "d1")]
    start = datetime(2026, 12, 3, 7, 30)
    payload = op.stops_to_document(
        stops, 8.5, start,
        transit_speeds={("p1", "d1"): 11.0, ("p1", "gone"): 3.0},
        transit_leads={("p1", "d1"): 10.0},
        transit_durations={},
    )
    payload = json.loads(json.dumps(payload))
    loaded, speed, when, warnings, speeds, leads, durations = op.document_to_stops(payload)
    assert warnings == []
    assert speed == 8.5 and when == start
    assert [s.uid for s in loaded] == ["p1", "d1"]
    assert loaded[0].extra_min == 5.0 and loaded[0].flipped is True
    assert loaded[0].duration_min == 90.0
    assert (loaded[1].lat, loaded[1].lon, loaded[1].duration_min) == (43.07, -70.71, 20.0)
    assert speeds == {("p1", "d1"): 11.0}
    assert leads == {("p1", "d1"): 10.0} and durations == {}


def test_overview_kml_is_valid_xml(tmp_path):
    plan = Stop(kind="plan", name="Site <A> & B", lines=[[[-70.0, 43.0], [-70.1, 43.0]]])
    stops = [plan, point("Dock", 43.07, -70.71)]
    root = ET.fromstring(op.overview_kml_text(stops, "Trip & Plan"))
    ns = {"k": "http://www.opengis.net/kml/2.2"}
    assert root.find("k:Document/k:name", ns).text == "Trip & Plan"
    folders = [f.find("k:name", ns).text for f in root.findall(".//k:Folder", ns)]
    assert folders == ["Survey lines", "Transits", "Stops"]
    names = [m.find("k:name", ns).text for m in root.findall(".//k:Placemark", ns)]
    assert "1. Site <A> & B" in names


def test_kml_color_is_abgr():
    assert op._kml_color("#1f4e79") == "ff794e1f"
    assert op._kml_color("bad") == "ff000000"
