"""Shared helpers in the config and reference mixins, run without the main window."""
import json
import os

import pytest

from sat_planner.mixins.config_mixin import ConfigMixin
from sat_planner.mixins.reference_mixin import ReferenceMixin


class FakeCheckbox:
    def __init__(self):
        self.checked = None
        self.signals_blocked = False
        self.calls = []

    def blockSignals(self, blocked):
        self.signals_blocked = blocked
        self.calls.append(("block", blocked))

    def setChecked(self, value):
        assert self.signals_blocked, "checkbox must be set with signals blocked"
        self.checked = value


class FakeEntry:
    def __init__(self, text=""):
        self._text = text

    def setText(self, text):
        self._text = text

    def clear(self):
        self._text = ""

    def text(self):
        return self._text

    def setStyleSheet(self, _style):
        pass


class ConfigHost(ConfigMixin):
    def __init__(self, path):
        self.CONFIG_FILENAME = str(path)


@pytest.fixture
def host(tmp_path):
    return ConfigHost(tmp_path / "config.json")


def read(host):
    with open(host.CONFIG_FILENAME, encoding="utf-8") as handle:
        return json.load(handle)


def test_save_config_value_keeps_other_settings(host):
    host._write_config({"other": 1})
    host._save_config_value("show_map_legend", True)
    assert read(host) == {"other": 1, "show_map_legend": True}


def test_dir_setting_round_trip(host, tmp_path):
    host.last_export_dir = str(tmp_path)
    host._save_last_export_dir()
    assert read(host)["last_export_dir"] == str(tmp_path)
    host.last_export_dir = "unchanged"
    host._load_last_export_dir()
    assert host.last_export_dir == str(tmp_path)


def test_dir_setting_ignores_missing_folder(host, tmp_path):
    host._write_config({"last_geotiff_dir": str(tmp_path / "gone"), "last_used_dir": ""})
    host.last_geotiff_dir = "home"
    host.last_used_dir = "home"
    host._load_last_geotiff_dir()
    host._load_last_used_dir()
    assert host.last_geotiff_dir == "home"
    assert host.last_used_dir == "home"


def test_save_dir_setting_without_attribute_writes_nothing(host):
    host._save_dir_setting("last_shapefile_dir")
    assert not os.path.exists(host.CONFIG_FILENAME)


@pytest.mark.parametrize("saved, expected", [(None, True), (False, False), (True, True)])
def test_bool_setting_load_uses_default_when_missing(host, saved, expected):
    if saved is not None:
        host._write_config({"high_res_display": saved})
    host.high_res_screenshot_checkbox = FakeCheckbox()
    host._load_high_res_display()
    assert host.high_res_screenshot_var is expected
    assert host.high_res_screenshot_checkbox.checked is expected
    assert host.high_res_screenshot_checkbox.signals_blocked is False


def test_bool_setting_unreadable_config_gives_default(host, monkeypatch):
    def fail():
        raise OSError("locked")
    monkeypatch.setattr(host, "_read_config", fail)
    host._load_show_point_labels()
    assert host.show_point_labels_var is True


def test_bool_setting_save_uses_attribute_or_default(host):
    host._save_show_line_labels()
    assert read(host)["show_line_labels"] is False
    host.show_line_labels_var = 1
    host._save_show_line_labels()
    assert read(host)["show_line_labels"] is True


def test_contour_params_set_checkbox_and_entry(host):
    host.show_contours_checkbox = FakeCheckbox()
    host.contour_interval_entry = FakeEntry()
    host._apply_contour_params_from_params({"show_contours_var": 1, "contour_interval_m": "25.0"})
    assert host.show_contours_var is True
    assert host.show_contours_checkbox.checked is True
    assert host.contour_interval_entry.text() == "25"


def test_contour_params_missing_keys_change_nothing(host):
    host.show_contours_var = "untouched"
    host.contour_interval_entry = FakeEntry("10")
    host._apply_contour_params_from_params({})
    assert host.show_contours_var == "untouched"
    assert host.contour_interval_entry.text() == "10"


def test_contour_params_custom_setter_and_bad_value(host):
    written = []
    host._apply_contour_params_from_params({"contour_interval_m": 0.5}, written.append)
    host._apply_contour_params_from_params({"contour_interval_m": "not a number"}, written.append)
    assert written == ["0.5"]


def test_contour_params_without_entry_is_skipped(host):
    host._apply_contour_params_from_params({"contour_interval_m": 5})


class ReferenceHost(ReferenceMixin, ConfigMixin):
    FIELDS = ("central_lat_entry", "central_lon_entry", "line_length_entry", "heading_entry",
              "dist_between_lines_entry", "num_lines_entry", "bisect_lead_entry",
              "survey_speed_entry", "crossline_passes_entry", "export_name_entry")

    def __init__(self):
        for name in self.FIELDS:
            setattr(self, name, FakeEntry())
        self.central_pt_depth_value_label = FakeEntry()
        self.survey_lines_data = []
        self.cross_line_data = []
        self.multiplier_labels = []

    def _update_multiplier_label_len(self, value):
        self.multiplier_labels.append(("len", value))

    def _update_multiplier_label_dist(self, value):
        self.multiplier_labels.append(("dist", value))

    def _apply_geotiff_viz_params_from_params(self, params):
        self.viz_params = params


def test_apply_reference_params_fills_fields():
    ref = ReferenceHost()
    params = {
        "central_lat": 43.07, "central_lon": -70.71, "line_length": 1200, "heading": 45,
        "dist_between_lines": 300, "num_lines": 4, "survey_speed": 8,
        "export_name": "survey_a", "offset_direction": "South",
        "line_length_multiplier": 8, "dist_between_lines_multiplier": "2",
        "central_point_depth_m": 150,
    }
    ref._apply_reference_params_to_fields(params)
    assert ref.central_lat_entry.text() == "43.07"
    assert ref.heading_entry.text() == "45"
    assert ref.num_lines_entry.text() == "4"
    assert ref.bisect_lead_entry.text() == ""
    assert ref.export_name_entry.text() == "survey_a"
    assert ref.offset_direction_var == "South"
    assert ref.multiplier_labels == [("len", 8.0), ("dist", 2.0)]
    assert ref._depth_at_picked_point == 150.0
    assert ref.central_pt_depth_value_label.text() == "150.0"
    assert ref.viz_params is params


def test_apply_reference_params_bad_depth_clears_label():
    ref = ReferenceHost()
    ref.central_pt_depth_value_label.setText("12.0")
    ref._apply_reference_params_to_fields({"central_point_depth_m": "deep"})
    assert ref._depth_at_picked_point is None
    assert ref.central_pt_depth_value_label.text() == "-"


def test_estimate_reference_fields_from_lines():
    pyproj = pytest.importorskip("pyproj")
    ref = ReferenceHost()
    ref.survey_lines_data = [[(43.0, -70.0), (43.01, -70.0)], [(43.0, -69.99), (43.01, -69.99)]]
    ref._estimate_reference_fields_from_lines(pyproj.Geod(ellps="WGS84"))
    assert ref.central_lat_entry.text() == "43.005000"
    assert ref.central_lon_entry.text() == "-69.995000"
    assert ref.heading_entry.text() == "0.0"
    assert float(ref.line_length_entry.text()) == pytest.approx(1111, abs=2)
    assert ref.num_lines_entry.text() == "2"
    assert float(ref.dist_between_lines_entry.text()) == pytest.approx(815, abs=3)
