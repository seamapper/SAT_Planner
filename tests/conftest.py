"""Shared test helpers."""
import pytest

from sat_planner.mixins.survey_parsers_mixin import SurveyParsersMixin


class ParserHost(SurveyParsersMixin):
    """The survey parsers without the main window: messages are recorded, not shown."""

    def __init__(self):
        self.messages = []

    def _show_message(self, msg_type, title, message):
        self.messages.append((msg_type, title, message))


@pytest.fixture
def parsers():
    return ParserHost()


# Points used by the export/import round trips. They cover all four
# hemispheres and the band between 0 and -1 degrees, where the degree part
# alone cannot carry the sign.
SAMPLE_LINES = [
    ("Line 1", [(43.071234, -70.711234), (43.081234, -70.701234)]),
    ("Line 2", [(-33.856789, 151.215678), (-33.866789, 151.225678)]),
]
NEAR_ZERO_LINES = [
    ("Greenwich", [(51.477, -0.25), (51.478, 0.25)]),
    ("Equator", [(-0.5, 10.0), (0.5, 10.0)]),
]


def csv_rows(lines):
    """Rows in the (line_num, line_name, point_label, lat, lon) form the writers take.

    Point labels have no spaces, like the app's own (L1S, L1E, CLS): the TXT
    formats separate columns with spaces.
    """
    rows = []
    for number, (name, points) in enumerate(lines, start=1):
        for index, (lat, lon) in enumerate(points, start=1):
            rows.append((number, name, f"L{number}P{index}", lat, lon))
    return rows
