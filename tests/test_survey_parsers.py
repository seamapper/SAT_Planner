"""Survey file readers in sat_planner.mixins.survey_parsers_mixin."""
import pytest

from sat_planner.mixins.survey_parsers_mixin import parse_utm_zone_from_filename


@pytest.mark.parametrize("name, expected", [
    ("Survey_UTM18N.lnw", (18, "North")),
    ("survey-utm5s_2024.lnw", (5, "South")),
    (r"C:\data\foo_UTM01N_bar.lnw", (1, "North")),
    ("Survey_UTM18North.lnw", (None, None)),
    ("Survey_UTM61N.lnw", (None, None)),
    ("Survey_UTM0N.lnw", (None, None)),
    ("Survey.lnw", (None, None)),
    ("", (None, None)),
    (None, (None, None)),
])
def test_utm_zone_from_filename(name, expected):
    assert parse_utm_zone_from_filename(name) == expected


def write(tmp_path, text, name="plan.txt"):
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return str(path)


class TestTxtLineParsers:
    def test_ddd_pairs_form_lines(self, tmp_path, parsers):
        path = write(tmp_path, "A 1.0 2.0\nB 3.0 4.0\nC 5.0 6.0\nD 7.0 8.0\n")
        assert parsers._parse_ddd_txt_file(path) == [[(1.0, 2.0), (3.0, 4.0)], [(5.0, 6.0), (7.0, 8.0)]]

    def test_windows_and_old_mac_line_endings_and_blank_lines(self, tmp_path, parsers):
        path = tmp_path / "plan.txt"
        path.write_bytes(b"A 1 2\r\n\r\nB 3 4\rC 5 6\nD 7 8")
        assert parsers._parse_ddd_txt_file(str(path)) == [[(1, 2), (3, 4)], [(5, 6), (7, 8)]]

    def test_dmm_negative_degrees(self, tmp_path, parsers):
        path = write(tmp_path, "A 43 15 -70 30\nB 43 30 -70 45\n")
        line = parsers._parse_dmm_txt_file(path)[0]
        assert line == [pytest.approx((43.25, -70.5)), pytest.approx((43.5, -70.75))]

    def test_minus_zero_degrees_keep_the_sign(self, tmp_path, parsers):
        path = write(tmp_path, "A -0 30 -0 15\nB 0 30 0 15\n")
        line = parsers._parse_dmm_txt_file(path)[0]
        assert line == [pytest.approx((-0.5, -0.25)), pytest.approx((0.5, 0.25))]

    def test_dms(self, tmp_path, parsers):
        path = write(tmp_path, "A 43 15 36 -70 30 18\nB 43 0 0 -70 0 0\n")
        line = parsers._parse_dms_txt_file(path)[0]
        assert line[0] == pytest.approx((43.26, -70.505))

    @pytest.mark.parametrize("reader, text, phrase", [
        ("_parse_ddd_txt_file", "A 1 2\n", "at least 2"),
        ("_parse_ddd_txt_file", "A 1 2\nB 3 4\nC 5 6\n", "even number"),
        ("_parse_ddd_txt_file", "A 1\nB 3 4\n", "3 columns"),
        ("_parse_ddd_txt_file", "A x 2\nB 3 4\n", "invalid latitude/longitude"),
        ("_parse_dmm_txt_file", "A 1 2 3\nB 1 2 3 4\n", "5 columns"),
        ("_parse_dms_txt_file", "A 1 2 3 4 5\nB 1 2 3 4 5 6\n", "7 columns"),
    ])
    def test_bad_files_report_an_error_and_return_none(self, tmp_path, parsers, reader, text, phrase):
        assert getattr(parsers, reader)(write(tmp_path, text)) is None
        assert len(parsers.messages) == 1
        kind, _title, message = parsers.messages[0]
        assert kind == "error"
        assert phrase in message

    def test_missing_file(self, tmp_path, parsers):
        assert parsers._parse_ddd_txt_file(str(tmp_path / "nope.txt")) is None
        assert "File not found" in parsers.messages[0][2]


class TestTxtPolylineParsers:
    def test_ddd_polyline_keeps_every_point_in_order(self, tmp_path, parsers):
        path = write(tmp_path, "A 1 2\nB 3 4\nC 5 6\n")
        assert parsers._parse_ddd_txt_file_as_polyline(path) == [(1, 2), (3, 4), (5, 6)]

    def test_dmm_polyline(self, tmp_path, parsers):
        path = write(tmp_path, "A 10 30 -20 30\nB 11 0 -21 0\nC 12 0 -22 0\n")
        assert parsers._parse_dmm_txt_file_as_polyline(path) == [
            pytest.approx((10.5, -20.5)), pytest.approx((11.0, -21.0)), pytest.approx((12.0, -22.0)),
        ]

    def test_polyline_needs_two_points(self, tmp_path, parsers):
        assert parsers._parse_ddd_txt_file_as_polyline(write(tmp_path, "A 1 2\n")) is None
        assert "at least 2 points" in parsers.messages[0][2]


class TestLnw:
    # Two points 1 km apart in UTM zone 19 North, near Portsmouth, NH.
    LNW = (
        "LNW 1.0\n"
        "LIN 3\n"
        "PTS 350000.0 4770000.0\n"
        "PTS 350500.0 4770000.0\n"
        "PTS 351000.0 4770000.0\n"
        "LNN First\n"
        "EOL\n"
        "LIN 2\n"
        "PTS 350000.0 4771000.0\n"
        "PTS 351000.0 4771000.0\n"
        "EOL\n"
    )

    def test_lines_use_first_and_last_point(self, tmp_path, parsers):
        lines = parsers._parse_lnw_file(write(tmp_path, self.LNW, "plan.lnw"), 19, "North")
        assert parsers.messages == []
        assert len(lines) == 2
        (lat1, lon1), (lat2, lon2) = lines[0]
        assert 43.0 < lat1 < 43.2 and -70.9 < lon1 < -70.8
        assert lat2 == pytest.approx(lat1, abs=1e-3)
        assert lon2 > lon1

    def test_polyline_reads_the_first_block_only(self, tmp_path, parsers):
        points = parsers._parse_lnw_file_as_polyline(write(tmp_path, self.LNW, "plan.lnw"), 19, "N")
        assert parsers.messages == []
        assert len(points) == 3

    def test_file_with_no_lines(self, tmp_path, parsers):
        assert parsers._parse_lnw_file(write(tmp_path, "LNW 1.0\n", "plan.lnw"), 19, "North") is None
        assert "No valid lines" in parsers.messages[0][2]

    def test_south_hemisphere_gives_southern_latitudes(self, tmp_path, parsers):
        text = "LIN 2\nPTS 330000 6250000\nPTS 331000 6250000\nEOL\n"
        lines = parsers._parse_lnw_file(write(tmp_path, text, "plan.lnw"), 56, "South")
        assert lines[0][0][0] < 0
