"""The application log (sat_planner.app_log) and the handlers that write to it."""
import logging

import pytest

from sat_planner import app_log, export_utils


@pytest.fixture
def log_file(tmp_path):
    """Log to a temporary file; restore the sat_planner logger afterwards."""
    logger = logging.getLogger("sat_planner")
    saved = (logger.handlers[:], logger.level, logger.propagate,
             getattr(logger, "_sat_planner_configured", False))
    logger.handlers = []
    logger._sat_planner_configured = False
    path = tmp_path / "sat_planner.log"
    app_log.setup_logging(str(path))
    yield path
    for handler in logger.handlers:
        handler.close()
    logger.handlers, logger.level, logger.propagate, logger._sat_planner_configured = saved


def test_ignored_error_is_logged_with_its_traceback(log_file, tmp_path):
    # Not an image: the page writer gives up and returns None, as before.
    assert export_utils.write_png_fitted_to_page(str(tmp_path / "map.png"), b"not a png") is None
    text = log_file.read_text(encoding="utf-8")
    assert "DEBUG sat_planner.export_utils.write_png_fitted_to_page:" in text
    assert "Error ignored" in text
    assert "UnidentifiedImageError" in text


def test_ignored_error_stays_out_of_the_console(log_file, tmp_path, capsys):
    export_utils.write_png_fitted_to_page(str(tmp_path / "map.png"), b"not a png")
    assert "Error ignored" not in capsys.readouterr().err


def test_setup_is_done_once(log_file):
    logger = logging.getLogger("sat_planner")
    count = len(logger.handlers)
    app_log.setup_logging(str(log_file))
    assert len(logger.handlers) == count


def test_color_names_are_not_logged(log_file):
    """Plan colors are converted many times per redraw, so normal input must stay out of the log."""
    from sat_planner.mixins.plotting_mixin import PlottingMixin

    assert PlottingMixin._css_color("red") == "#ff0000"
    assert PlottingMixin._css_color([[0.0, 0.0, 1.0, 1.0]]) == "#0000ff"
    assert PlottingMixin._css_color("not a color") == "#1f4e79"
    text = log_file.read_text(encoding="utf-8") if log_file.exists() else ""
    assert text.count("Error ignored") == 1  # only the bad color
