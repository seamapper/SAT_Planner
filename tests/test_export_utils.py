"""Survey export writers in sat_planner.export_utils, and reading their files back."""
import csv
import xml.etree.ElementTree as ET

import pytest

from sat_planner import export_utils as eu
from sat_planner.utils_geo import lat_lon_decimal_from_survey_csv_row
from tests.conftest import NEAR_ZERO_LINES, SAMPLE_LINES, csv_rows

GPX_NS = {"g": "http://www.topografix.com/GPX/1/1"}
KML_NS = {"k": "http://www.opengis.net/kml/2.2"}


def all_points(lines):
    return [point for _name, points in lines for point in points]


# --- Writers on their own ----------------------------------------------------

def test_ddd_csv_header_and_rows(tmp_path):
    path = tmp_path / "plan_DDD.csv"
    eu.write_ddd_csv(str(path), csv_rows(SAMPLE_LINES))
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    assert rows[0] == ["Line Number", "Line Name", "Point Label", "Latitude", "Longitude"]
    assert len(rows) == 1 + 4
    assert rows[1][:3] == ["1", "Line 1", "L1P1"]


def test_ddd_txt_uses_six_decimal_places(tmp_path):
    path = tmp_path / "plan_DDD.txt"
    eu.write_ddd_txt(str(path), [(1, "L", "A", 43.1, -70.2)])
    assert path.read_text(encoding="utf-8") == "A 43.100000 -70.200000\n"


def test_profile_csv_blanks_non_finite_values(tmp_path):
    path = tmp_path / "profile.csv"
    eu.write_profile_csv(str(path), [0, 10, 20], [-50.0, float("nan"), -52.0], [1.0, 2.0, float("inf")])
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    assert rows == [
        ["Distance", "Elevation", "Slope"],
        ["0.0", "-50.0", "1.0"],
        ["10.0", "", "2.0"],
        ["20.0", "-52.0", ""],
    ]


def test_line_plan_profile_csv_waypoint_column(tmp_path):
    path = tmp_path / "profile.csv"
    eu.write_line_plan_profile_csv(str(path), [0, 5], [-1, -2], [0, 0], ["WP1", None])
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle))
    assert rows[0][-1] == "Waypoint"
    assert rows[1][-1] == "WP1"
    assert rows[2][-1] == ""


def test_gpx_is_valid_xml_with_one_track_per_line(tmp_path):
    path = tmp_path / "plan.gpx"
    lines = SAMPLE_LINES + [("Empty <line>", [])]
    assert eu.write_gpx(str(path), lines, creator="SAT & Planner") is True
    root = ET.parse(path).getroot()
    assert root.get("creator") == "SAT & Planner"
    tracks = root.findall("g:trk", GPX_NS)
    assert [t.find("g:name", GPX_NS).text for t in tracks] == ["Line 1", "Line 2"]
    first = tracks[0].findall("g:trkseg/g:trkpt", GPX_NS)
    assert float(first[0].get("lat")) == pytest.approx(43.071234)
    assert float(first[0].get("lon")) == pytest.approx(-70.711234)


def test_gpx_metadata_time_is_current_utc(tmp_path):
    import datetime

    path = tmp_path / "plan.gpx"
    before = datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0)
    eu.write_gpx(str(path), SAMPLE_LINES)
    after = datetime.datetime.now(datetime.timezone.utc)
    text = ET.parse(path).getroot().find("g:metadata/g:time", GPX_NS).text
    # GPX time is UTC with a Z suffix and no fractional seconds.
    stamp = datetime.datetime.strptime(text, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=datetime.timezone.utc)
    assert before <= stamp <= after


def test_gpx_per_test_files(tmp_path):
    tests = [("Calibration", "Cal", SAMPLE_LINES[0][1]), ("Empty", "None", []), ("a/b", "AB", SAMPLE_LINES[1][1])]
    written = eu.write_gpx_per_test_files(str(tmp_path), "Ship: Site", tests)
    assert written == ["Ship_ Site_Calibration.gpx", "Ship_ Site_a_b.gpx"]
    assert all((tmp_path / name).is_file() for name in written)


def test_kml_is_valid_xml_lon_lat_order_and_escaped_names(tmp_path):
    path = tmp_path / "plan.kml"
    lines = [("A & B", SAMPLE_LINES[0][1]), ("Too short", [(1.0, 2.0)])]
    assert eu.write_kml(str(path), lines) is True
    root = ET.parse(path).getroot()
    assert root.find("k:Document/k:name", KML_NS).text == "plan"
    marks = root.findall(".//k:Placemark", KML_NS)
    assert [m.find("k:name", KML_NS).text for m in marks] == ["A & B"]
    first = marks[0].find(".//k:coordinates", KML_NS).text.split()[0]
    lon, lat, _alt = (float(v) for v in first.split(","))
    assert (lat, lon) == pytest.approx(SAMPLE_LINES[0][1][0])


def test_kml_with_no_usable_line_writes_nothing(tmp_path):
    path = tmp_path / "plan.kml"
    assert eu.write_kml(str(path), [("One point", [(1.0, 2.0)])]) is False
    assert not path.exists()


def test_asciiplan_lines(tmp_path):
    path = tmp_path / "plan.asciiplan"
    eu.write_asciiplan(str(path), SAMPLE_LINES)
    text = path.read_text(encoding="utf-8").splitlines()
    assert text[:3] == ["DEG", "", "0 0 0 0"]
    assert text[3].startswith("_LINE Line 1 0 ")
    assert "43.071234 -70.711234 43.081234 -70.701234" in text[3]
    assert text[3].endswith('"')


@pytest.mark.parametrize("points, expected", [
    ([], (18, "North")),
    ([(43.0, -70.7)], (19, "North")),
    ([(-33.9, 151.2)], (56, "South")),
    ([(0.0, 179.99)], (60, "North")),
    ([(0.0, -180.0)], (1, "North")),
])
def test_utm_zone_from_points(points, expected):
    assert eu.compute_utm_zone_from_points(points) == expected


@pytest.mark.parametrize("name, expected", [
    ('Site: A/B', "Site_ A_B"),
    ("  plan.  ", "plan"),
    ('a<b>c"d|e?f*g\\h', "a_b_c_d_e_f_g_h"),
])
def test_sanitize_export_basename(name, expected):
    assert eu.sanitize_export_basename(name) == expected


@pytest.mark.parametrize("path, expected", [
    ("map.png", "map_low.png"),
    ("map_low.png", "map_low.png"),
    ("map", "map_low.png"),
])
def test_low_resolution_png_path(path, expected):
    assert eu.low_resolution_png_path(path) == expected


def test_remove_export_file_clears_shapefile_sidecars_only(tmp_path):
    for ext in (".shp", ".shx", ".dbf", ".prj", ".geojson"):
        (tmp_path / f"plan{ext}").write_text("x")
    eu.remove_export_file(str(tmp_path / "plan.shp"))
    assert sorted(p.name for p in tmp_path.iterdir()) == ["plan.geojson"]


# --- Export, then import ------------------------------------------------------

@pytest.mark.parametrize("writer", [eu.write_ddd_csv, eu.write_dmm_csv, eu.write_dms_csv])
def test_csv_round_trip(tmp_path, writer):
    path = tmp_path / "plan.csv"
    writer(str(path), csv_rows(SAMPLE_LINES))
    with open(path, newline="", encoding="utf-8") as handle:
        read = [lat_lon_decimal_from_survey_csv_row(row) for row in csv.DictReader(handle)]
    assert read == [pytest.approx(p, abs=1e-9) for p in all_points(SAMPLE_LINES)]


@pytest.mark.parametrize("writer, reader", [
    (eu.write_ddd_txt, "_parse_ddd_txt_file"),
    (eu.write_dmm_txt, "_parse_dmm_txt_file"),
    (eu.write_dms_txt, "_parse_dms_txt_file"),
])
def test_txt_round_trip(tmp_path, parsers, writer, reader):
    path = tmp_path / "plan.txt"
    writer(str(path), csv_rows(SAMPLE_LINES))
    lines = getattr(parsers, reader)(str(path))
    assert parsers.messages == []
    expected = [points for _name, points in SAMPLE_LINES]
    assert len(lines) == len(expected)
    for got, want in zip(lines, expected):
        assert got == [pytest.approx(p, abs=1e-6) for p in want]


def test_lnw_round_trip(tmp_path, parsers):
    path = tmp_path / "plan.lnw"
    lines = [SAMPLE_LINES[0]]
    assert eu.write_lnw(str(path), lines) is True
    text = path.read_text(encoding="utf-8").splitlines()
    assert text[0] == "LNW 1.0"
    assert text[1] == "LIN 2"
    assert text[-2:] == ["LNN Line 1", "EOL"]
    zone, hemisphere = eu.compute_utm_zone_from_points(all_points(lines))
    read = parsers._parse_lnw_file(str(path), zone, hemisphere)
    assert parsers.messages == []
    assert read == [[pytest.approx(p, abs=1e-7) for p in lines[0][1]]]


# Points between 0 and -1 degrees: the whole degrees are 0, so the sign has to
# be written as "-0" or the point comes back on the wrong side of Greenwich or
# the equator.

def test_dmm_txt_writes_minus_zero_degrees(tmp_path):
    path = tmp_path / "plan.txt"
    eu.write_dmm_txt(str(path), [(1, "L", "A", -0.25, 0.5), (1, "L", "B", 43.5, -70.25)])
    assert path.read_text(encoding="utf-8").splitlines() == [
        "A -0 15.0 0 30.0",
        "B 43 30.0 -70 15.0",
    ]


def test_dms_csv_writes_minus_zero_degrees(tmp_path):
    path = tmp_path / "plan.csv"
    eu.write_dms_csv(str(path), [(1, "L", "A", -0.5, -70.5)])
    with open(path, newline="", encoding="utf-8") as handle:
        row = list(csv.reader(handle))[1]
    assert row[3:] == ["-0", "30", "0.0", "-70", "30", "0.0"]


@pytest.mark.parametrize("writer", [eu.write_dmm_csv, eu.write_dms_csv])
def test_csv_round_trip_near_zero(tmp_path, writer):
    path = tmp_path / "plan.csv"
    writer(str(path), csv_rows(NEAR_ZERO_LINES))
    with open(path, newline="", encoding="utf-8") as handle:
        read = [lat_lon_decimal_from_survey_csv_row(row) for row in csv.DictReader(handle)]
    assert read == [pytest.approx(p, abs=1e-9) for p in all_points(NEAR_ZERO_LINES)]


@pytest.mark.parametrize("writer, reader", [
    (eu.write_dmm_txt, "_parse_dmm_txt_file"),
    (eu.write_dms_txt, "_parse_dms_txt_file"),
])
def test_txt_round_trip_near_zero(tmp_path, parsers, writer, reader):
    path = tmp_path / "plan.txt"
    writer(str(path), csv_rows(NEAR_ZERO_LINES))
    lines = getattr(parsers, reader)(str(path))
    assert parsers.messages == []
    expected = [points for _name, points in NEAR_ZERO_LINES]
    assert len(lines) == len(expected)
    for got, want in zip(lines, expected):
        assert got == [pytest.approx(p, abs=1e-6) for p in want]


def test_ddd_round_trip_near_zero(tmp_path, parsers):
    """Decimal degrees keep the sign, so DDD is not affected."""
    path = tmp_path / "plan.txt"
    eu.write_ddd_txt(str(path), csv_rows(NEAR_ZERO_LINES))
    lines = parsers._parse_ddd_txt_file(str(path))
    assert [p for line in lines for p in line] == [pytest.approx(p) for p in all_points(NEAR_ZERO_LINES)]
