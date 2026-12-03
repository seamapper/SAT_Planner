"""Coordinate formatting and parsing in sat_planner.utils_geo."""
import pytest

from sat_planner.utils_geo import (
    decimal_degrees_to_ddm,
    decimal_degrees_to_dms_string,
    lat_lon_decimal_from_survey_csv_row,
)


class TestDecimalDegreesToDdm:
    def test_north_latitude(self):
        assert decimal_degrees_to_ddm(43.5) == "43°30.000'N"

    def test_south_latitude(self):
        assert decimal_degrees_to_ddm(-43.5) == "43°30.000'S"

    def test_west_longitude_pads_degrees_to_three_digits(self):
        assert decimal_degrees_to_ddm(-70.25, is_latitude=False) == "070°15.000'W"

    def test_east_longitude(self):
        assert decimal_degrees_to_ddm(5.1, is_latitude=False) == "005°06.000'E"

    def test_rounding_up_to_sixty_minutes_is_capped(self):
        # 59.9996 min rounds to 60.000 at three places. The function never prints
        # 60 minutes; it caps at 59.999 instead of carrying into the next degree.
        assert decimal_degrees_to_ddm(10 + 59.9996 / 60.0) == "10°59.999'N"

    def test_fraction_carries_into_the_next_minute(self):
        # 12.9996 min rounds to 13.000, not "12.1000".
        assert decimal_degrees_to_ddm(20 + 12.9996 / 60.0) == "20°13.000'N"

    def test_decimal_places(self):
        assert decimal_degrees_to_ddm(43.5, decimal_places=1) == "43°30.0'N"


class TestDecimalDegreesToDms:
    def test_north_latitude(self):
        assert decimal_degrees_to_dms_string(42.5125) == "42°30'45.0\"N"

    def test_west_longitude(self):
        assert decimal_degrees_to_dms_string(-71.25, is_latitude=False) == "071°15'0.0\"W"

    def test_whole_seconds(self):
        assert decimal_degrees_to_dms_string(42.5125, decimals_seconds=0) == "42°30'45\"N"


class TestLatLonFromSurveyCsvRow:
    def test_ddd_row(self):
        row = {"Latitude": "43.25", "Longitude": "-70.5"}
        assert lat_lon_decimal_from_survey_csv_row(row) == (43.25, -70.5)

    def test_dmm_row(self):
        row = {
            "Latitude (Deg)": "43", "Latitude (Min)": "15",
            "Longitude (Deg)": "-70", "Longitude (Min)": "30",
        }
        assert lat_lon_decimal_from_survey_csv_row(row) == pytest.approx((43.25, -70.5))

    def test_dms_row(self):
        row = {
            "Latitude (Deg)": "43", "Latitude (Min)": "15", "Latitude (Sec)": "36",
            "Longitude (Deg)": "-70", "Longitude (Min)": "30", "Longitude (Sec)": "18",
        }
        lat, lon = lat_lon_decimal_from_survey_csv_row(row)
        assert lat == pytest.approx(43.26)
        assert lon == pytest.approx(-70.505)

    def test_minus_zero_degrees_keep_the_sign(self):
        row = {
            "Latitude (Deg)": "-0", "Latitude (Min)": "30",
            "Longitude (Deg)": "0", "Longitude (Min)": "15",
        }
        assert lat_lon_decimal_from_survey_csv_row(row) == pytest.approx((-0.5, 0.25))

    def test_empty_seconds_column_is_read_as_dmm(self):
        row = {
            "Latitude (Deg)": "43", "Latitude (Min)": "15", "Latitude (Sec)": "",
            "Longitude (Deg)": "-70", "Longitude (Min)": "30", "Longitude (Sec)": "",
        }
        assert lat_lon_decimal_from_survey_csv_row(row) == pytest.approx((43.25, -70.5))

    @pytest.mark.parametrize("row", [
        {},
        {"Latitude": "abc", "Longitude": "1"},
        {"Latitude (Deg)": "43", "Latitude (Min)": "15"},
        "not a dict",
    ])
    def test_unrecognised_rows_raise_value_error(self, row):
        with pytest.raises(ValueError):
            lat_lon_decimal_from_survey_csv_row(row)
