"""
Calibration tab: pitch/roll/heading lines, pick/edit modes, handle events,
export/import cal survey files, set_cal_info_text, reset, statistics.
"""
import logging
import os
import csv
import json
import re
import datetime
import xml.etree.ElementTree as ET

from PyQt6.QtWidgets import (QFileDialog, QDialog, QVBoxLayout, QHBoxLayout, 
                             QLabel, QComboBox, QPushButton, QWidget, QLineEdit, QSpinBox, QCheckBox)
from PyQt6.QtCore import Qt
from PyQt6.QtGui import QTextCursor, QColor, QTextCharFormat

import numpy as np
from sat_planner.constants import GEOSPATIAL_LIBS_AVAILABLE, pyproj
from sat_planner.maplibre.assignment_preview import AssignmentMapPreview
from sat_planner import decimal_degrees_to_ddm, export_utils
from sat_planner.utils_geo import lat_lon_decimal_from_survey_csv_row
from sat_planner.utils_ui import show_statistics_dialog

try:
    from .survey_parsers_mixin import UTMZoneDialog
except ImportError:
    UTMZoneDialog = None

# Combo index to assignment type: 0=unset, 1=pitch, 2=roll, 3=heading1, 4=heading2
_CAL_ASSIGNMENT_TO_COMBO = {'pitch': 1, 'roll': 2, 'heading1': 3, 'heading2': 4}


logger = logging.getLogger(__name__)


def _suggest_calibration_assignments_from_metadata(file_path, file_basename, num_lines):
    """If the file has point labels (PLS/PLE, RLS/RLE, H1S/H1E, H2S/H2E), return suggested {line_idx: role} or None.
    Only for *_DDD.txt, *_DMM.txt, *_DMS.txt. Supports 3 lines (pitch+headings; no roll) or 4 lines."""
    if num_lines not in (3, 4):
        return None
    file_basename_lower = file_basename.lower()
    if not (file_basename_lower.endswith('_ddd.txt') or file_basename_lower.endswith('_dmm.txt') or file_basename_lower.endswith('_dms.txt')):
        return None
    try:
        with open(file_path, 'r', encoding='utf-8') as f:
            content = f.read()
    except Exception:
        logger.debug("Error ignored", exc_info=True)
        return None
    lines = [line.strip() for line in content.replace('\r\n', '\n').replace('\r', '\n').split('\n') if line.strip()]
    # Each calibration line = 2 rows. First row's first token is start label (PLS, RLS, H1S, H2S).
    if len(lines) < num_lines * 2:
        return None
    def label_to_role(first_token):
        t = (first_token or '').upper()
        if t in ('PLS', 'PLE'):
            return 'pitch'
        if t in ('RLS', 'RLE'):
            return 'roll'
        if t in ('H1S', 'H1E'):
            return 'heading1'
        if t in ('H2S', 'H2E'):
            return 'heading2'
        return None
    suggestion = {}
    for line_idx in range(num_lines):
        row_idx = line_idx * 2
        if row_idx >= len(lines):
            return None
        parts = lines[row_idx].split()
        if not parts:
            return None
        role = label_to_role(parts[0])
        if role is None:
            return None
        suggestion[line_idx] = role
    roles = set(suggestion.values())
    if len(suggestion) != num_lines or len(roles) != num_lines:
        return None
    if num_lines == 4 and roles != {'pitch', 'roll', 'heading1', 'heading2'}:
        return None
    if num_lines == 3 and roles != {'pitch', 'heading1', 'heading2'}:
        return None
    return suggestion


def _suggest_calibration_assignments_from_geometry(imported_lines):
    """Suggest calibration line roles from geometry.

    4 lines: 3 parallel (Pitch + Heading1 + Heading2) and 1 Roll.
    3 lines: Pitch + Heading1 + Heading2 (pitch and roll runs share the same line).
    Pitch = spatially in the middle between the two heading lines. Heading1 vs Heading2 = file order.
    Returns {line_idx: 'pitch'|'roll'|'heading1'|'heading2'} or None.
    """
    if not imported_lines or len(imported_lines) not in (3, 4) or not GEOSPATIAL_LIBS_AVAILABLE or pyproj is None:
        return None
    try:
        geod = pyproj.Geod(ellps="WGS84")
    except Exception:
        logger.debug("Error ignored", exc_info=True)
        return None
    # Compute for each line: length (m), orientation (0-180), midpoint (lat, lon)
    orientations = []
    midpoints = []
    for line in imported_lines:
        if len(line) != 2:
            return None
        (lat1, lon1), (lat2, lon2) = line[0], line[1]
        fwd_az, _, _ = geod.inv(lon1, lat1, lon2, lat2)
        orient = fwd_az % 180.0
        mid = ((lat1 + lat2) / 2.0, (lon1 + lon2) / 2.0)
        orientations.append(orient)
        midpoints.append(mid)
    orientations = np.array(orientations)
    n = len(imported_lines)

    if n == 4:
        # Roll = the line whose orientation differs most from the median (the one not parallel to the other 3)
        median_orient = np.median(orientations)
        diffs = np.abs(orientations - median_orient)
        diffs = np.minimum(diffs, 180.0 - diffs)
        roll_idx = int(np.argmax(diffs))
        parallel_indices = [i for i in range(4) if i != roll_idx]
        if len(parallel_indices) != 3:
            return None
    else:
        # 3-line survey: treat all three as the parallel pitch/heading set (no separate roll).
        parallel_indices = list(range(3))
        roll_idx = None

    # Common orientation of the parallel lines (average)
    theta = float(np.mean(orientations[parallel_indices]))
    theta_rad = np.deg2rad(theta)
    # Across direction = perpendicular to line direction (theta + 90)
    across_rad = theta_rad + np.pi / 2.0
    across_lat = np.cos(across_rad)
    across_lon = np.sin(across_rad)
    centroid_lat = np.mean([midpoints[i][0] for i in parallel_indices])
    centroid_lon = np.mean([midpoints[i][1] for i in parallel_indices])
    # Across position: project each midpoint onto the across direction (approx for ordering)
    across_positions = []
    for i in parallel_indices:
        lat, lon = midpoints[i]
        pos = (lat - centroid_lat) * across_lat + (lon - centroid_lon) * across_lon * np.cos(np.deg2rad(centroid_lat))
        across_positions.append((i, pos))
    across_positions.sort(key=lambda x: x[1])
    # Middle (index 1) = Pitch, outer two = Heading1 and Heading2 by file order
    pitch_idx = across_positions[1][0]
    heading_indices = [across_positions[0][0], across_positions[2][0]]
    heading_indices.sort()
    heading1_idx, heading2_idx = heading_indices[0], heading_indices[1]
    suggestion = {
        pitch_idx: 'pitch',
        heading1_idx: 'heading1',
        heading2_idx: 'heading2',
    }
    if roll_idx is not None:
        suggestion[roll_idx] = 'roll'
    return suggestion


class ReverseLineDirectionDialog(QDialog):
    """Dialog to choose which calibration line(s) to reverse (flip start/end points)."""
    LINE_KEYS = ['pitch', 'roll', 'heading1', 'heading2']
    LINE_LABELS = {'pitch': 'Pitch Line', 'roll': 'Roll Line', 'heading1': 'Heading Line 1', 'heading2': 'Heading Line 2'}

    def __init__(self, parent, available_lines):
        super().__init__(parent)
        self.setWindowTitle("Reverse Line Direction")
        self.setModal(True)
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Select which line(s) to reverse (start and end points will be swapped):"))
        self.checkboxes = {}
        for key in self.LINE_KEYS:
            if key not in available_lines:
                continue
            cb = QCheckBox(self.LINE_LABELS[key])
            self.checkboxes[key] = cb
            layout.addWidget(cb)
        if not self.checkboxes:
            layout.addWidget(QLabel("No calibration lines available to reverse."))
        btn_layout = QHBoxLayout()
        btn_layout.addStretch()
        cancel_btn = QPushButton("Cancel")
        cancel_btn.clicked.connect(self.reject)
        btn_layout.addWidget(cancel_btn)
        ok_btn = QPushButton("Reverse")
        ok_btn.clicked.connect(self._on_reverse)
        btn_layout.addWidget(ok_btn)
        layout.addLayout(btn_layout)

    def _on_reverse(self):
        from PyQt6.QtWidgets import QMessageBox
        if not any(cb.isChecked() for cb in self.checkboxes.values()):
            QMessageBox.warning(self, "Reverse Line Direction", "Select at least one line to reverse.")
            return
        self.accept()

    def get_selected_lines(self):
        """Return list of line keys that are checked."""
        return [key for key, cb in self.checkboxes.items() if cb.isChecked()]


class LineAssignmentDialog(QDialog):
    """Dialog for assigning imported lines to calibration line types (pitch, roll, heading)."""
    
    def __init__(self, parent, imported_lines, suggested_assignments=None):
        """
        Args:
            parent: Parent widget
            imported_lines: List of 3 or 4 lines, each as [(lat1, lon1), (lat2, lon2)]
            suggested_assignments: Optional dict {line_idx: 'pitch'|'roll'|'heading1'|'heading2'} to pre-fill combos
        """
        super().__init__(parent)
        self.setWindowTitle("Assign Calibration Lines")
        self.setMinimumSize(900, 700)
        self.setModal(True)
        
        self.imported_lines = imported_lines
        self.assignments = {}  # Will store {line_idx: assignment_type}
        self._suggested_assignments = suggested_assignments
        
        # Create main layout
        main_layout = QVBoxLayout(self)
        main_layout.setContentsMargins(10, 10, 10, 10)
        main_layout.setSpacing(10)
        
        # Instructions label
        if len(imported_lines) == 3:
            instructions = QLabel(
                "Assign Pitch, Heading 1, and Heading 2 "
                "(3-line survey: pitch and roll runs share the same line):"
            )
        else:
            instructions = QLabel("Assign each imported line to a calibration line type:")
        instructions.setStyleSheet("font-weight: bold;")
        main_layout.addWidget(instructions)
        
        line_colors = ['red', 'blue', 'green', 'purple', 'orange', 'cyan', 'magenta', 'yellow']
        self.map_preview = AssignmentMapPreview(
            imported_lines,
            line_colors,
            lambda index: "Line {0}".format(index + 1),
            self,
        )
        main_layout.addWidget(self.map_preview, 1)
        
        # Assignment controls
        assignment_widget = QWidget()
        assignment_layout = QVBoxLayout(assignment_widget)
        assignment_layout.setContentsMargins(5, 5, 5, 5)
        
        assignment_label = QLabel("Line Assignments:")
        assignment_label.setStyleSheet("font-weight: bold;")
        assignment_layout.addWidget(assignment_label)
        
        # Create dropdowns for each line
        self.comboboxes = []
        line_colors = ['red', 'blue', 'green', 'purple', 'orange', 'cyan', 'magenta', 'yellow']
        num_lines = len(imported_lines)
        for i in range(num_lines):
            line_widget = QWidget()
            line_layout = QHBoxLayout(line_widget)
            line_layout.setContentsMargins(0, 0, 0, 0)
            
            line_label = QLabel(f"Line {i+1}:")
            line_label.setMinimumWidth(60)
            line_layout.addWidget(line_label)
            
            combo = QComboBox()
            combo.addItems(["", "Pitch Line", "Roll Line", "Heading Line 1", "Heading Line 2"])
            # Use a closure to properly capture the line index
            def make_handler(line_idx):
                return lambda idx: self._on_assignment_changed(line_idx, idx)
            combo.currentIndexChanged.connect(make_handler(i))
            self.comboboxes.append(combo)
            line_layout.addWidget(combo)
            
            # Color indicator
            color_label = QLabel("●")
            color_style = line_colors[i % len(line_colors)]  # Cycle through colors if more than 4 lines
            color_label.setStyleSheet(f"color: {color_style}; font-size: 16pt;")
            color_label.setMinimumWidth(30)
            line_layout.addWidget(color_label)
            
            assignment_layout.addWidget(line_widget)
        
        # Apply suggestion if provided (pre-fill combos)
        if self._suggested_assignments:
            for line_idx, role in self._suggested_assignments.items():
                if 0 <= line_idx < len(self.comboboxes) and role in _CAL_ASSIGNMENT_TO_COMBO:
                    self.comboboxes[line_idx].setCurrentIndex(_CAL_ASSIGNMENT_TO_COMBO[role])
                    self.assignments[line_idx] = role
        
        main_layout.addWidget(assignment_widget)
        
        # Buttons
        button_layout = QHBoxLayout()
        button_layout.addStretch()
        
        cancel_btn = QPushButton("Cancel")
        cancel_btn.clicked.connect(self.reject)
        button_layout.addWidget(cancel_btn)
        
        ok_btn = QPushButton("OK")
        ok_btn.clicked.connect(self._on_ok_clicked)
        button_layout.addWidget(ok_btn)
        
        main_layout.addLayout(button_layout)
    
    def _on_assignment_changed(self, line_idx, combo_idx):
        """Handle assignment change (optional: could highlight line on map)."""
        # Map combo index to assignment type
        assignment_map = {
            0: None,
            1: 'pitch',
            2: 'roll',
            3: 'heading1',
            4: 'heading2'
        }
        self.assignments[line_idx] = assignment_map.get(combo_idx)
    
    def _on_ok_clicked(self):
        """Validate assignments and accept dialog if valid."""
        assigned_types = []
        for i, combo in enumerate(self.comboboxes):
            if combo.currentIndex() == 0:  # Empty selection
                continue
            assignment_type = ['', 'pitch', 'roll', 'heading1', 'heading2'][combo.currentIndex()]
            if assignment_type in assigned_types:
                self._show_error(f"Each line type can only be assigned once. '{assignment_type}' is assigned multiple times.")
                return
            assigned_types.append(assignment_type)
            self.assignments[i] = assignment_type

        required = {'pitch', 'heading1', 'heading2'}
        if len(self.imported_lines) >= 4:
            required.add('roll')

        missing = required - set(assigned_types)
        if missing:
            if len(self.imported_lines) == 3:
                self._show_error(
                    "For a 3-line survey, assign Pitch Line, Heading Line 1, and Heading Line 2. "
                    "Pitch and roll runs are done on the same line, so Roll will use Pitch."
                )
            else:
                self._show_error(
                    "Please assign all required line types: Pitch Line, Roll Line, "
                    "Heading Line 1, and Heading Line 2."
                )
            return

        self.accept()
    
    def _show_error(self, message):
        """Show error message to user."""
        from PyQt6.QtWidgets import QMessageBox
        msg = QMessageBox(self)
        msg.setIcon(QMessageBox.Icon.Warning)
        msg.setWindowTitle("Assignment Error")
        msg.setText(message)
        msg.exec()
    
    def get_assignments(self):
        """Return the assignments as a dict mapping line indices to assignment types."""
        return self.assignments.copy()


class CalibrationMixin:
    """Mixin for calibration: set_cal_info_text, toggle pick/edit pitch/roll,
    pitch/roll handle events, _export_cal_survey_files, _import_cal_survey_files,
    _load_last_cal_import_dir, _save_last_cal_import_dir, _clear_calibration_lines,
    _update_pitch_line_button_states, _update_roll_line_button_states,
    _update_cal_line_times, _reset_calibration_tab,
    _calculate_calibration_survey_statistics, _show_calibration_statistics."""

    def set_cal_info_text(self, message, append=False):
        """Add a message to the Activity Log with [Calibration] prefix. Maintains up to 200 lines of history."""
        if not hasattr(self, 'activity_log_text'):
            return
        prefixed_message = f"[Calibration] {message}"
        self.activity_log_text.setReadOnly(False)
        if append:
            current_text = self.activity_log_text.toPlainText().rstrip('\n')
            new_text = prefixed_message + "\n" + current_text if current_text else prefixed_message + "\n"
            lines = new_text.splitlines()
            if len(lines) > 200:
                lines = lines[:200]
            self.activity_log_text.setPlainText("\n".join(lines) + "\n")
            cursor = self.activity_log_text.textCursor()
            cursor.movePosition(QTextCursor.MoveOperation.Start)
            self.activity_log_text.setTextCursor(cursor)
        else:
            self.activity_log_text.append(prefixed_message)
            num_lines = self.activity_log_text.document().blockCount()
            if num_lines > 200:
                cursor = self.activity_log_text.textCursor()
                cursor.movePosition(QTextCursor.MoveOperation.Start)
                cursor.movePosition(QTextCursor.MoveOperation.Down, QTextCursor.MoveMode.MoveAnchor, num_lines - 200)
                cursor.movePosition(QTextCursor.MoveOperation.Start, QTextCursor.MoveMode.KeepAnchor)
                cursor.removeSelectedText()
            cursor = self.activity_log_text.textCursor()
            cursor.movePosition(QTextCursor.MoveOperation.End)
            self.activity_log_text.setTextCursor(cursor)
        self.activity_log_text.ensureCursorVisible()
        self.activity_log_text.setReadOnly(True)

    def _cal_import_line_count_ok(self, imported_lines):
        """True when import has 3 (shared pitch/roll) or 4 calibration lines."""
        return len(imported_lines) in (3, 4)

    def _ensure_cal_roll_from_pitch_if_missing(self):
        """When roll is absent, reuse pitch (3-line surveys run pitch and roll together)."""
        if len(getattr(self, "pitch_line_points", []) or []) != 2:
            return False
        if len(getattr(self, "roll_line_points", []) or []) == 2:
            return False
        self.roll_line_points = [
            (float(self.pitch_line_points[0][0]), float(self.pitch_line_points[0][1])),
            (float(self.pitch_line_points[1][0]), float(self.pitch_line_points[1][1])),
        ]
        return True

    def _apply_cal_line_assignments(self, assignments, imported_lines):
        """Map assignment dialog results onto pitch/roll/heading structures."""
        self.pitch_line_points = []
        self.roll_line_points = []
        self.heading_lines = []
        for line_idx, assignment_type in (assignments or {}).items():
            if assignment_type == "pitch":
                self.pitch_line_points = imported_lines[line_idx]
            elif assignment_type == "roll":
                self.roll_line_points = imported_lines[line_idx]
            elif assignment_type == "heading1":
                if len(self.heading_lines) < 1:
                    self.heading_lines.append([])
                self.heading_lines[0] = imported_lines[line_idx]
            elif assignment_type == "heading2":
                while len(self.heading_lines) < 2:
                    self.heading_lines.append([])
                self.heading_lines[1] = imported_lines[line_idx]
        if self._ensure_cal_roll_from_pitch_if_missing():
            self.set_cal_info_text(
                "3-line calibration: pitch and roll share the same line.",
                append=True,
            )

    def _toggle_pick_pitch_line_mode(self):
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning","Disabled Feature", "Geospatial libraries not loaded. Cannot pick pitch line.")
            return
        if self.geotiff_dataset_original is None:
            self._show_message("warning","No GeoTIFF", "Load a GeoTIFF first to pick a pitch line.")
            return
        self.pick_pitch_line_mode = not self.pick_pitch_line_mode
        # Same orange+bold convention used for "Click to Stop Editing" on
        # the pitch/roll edit toggles (see ``_toggle_edit_pitch_line_mode``).
        active_style = "QPushButton { color: rgb(255, 165, 0); font-weight: bold; }"
        if self.pick_pitch_line_mode:
            self.pitch_line_points = []
            # User is drawing a brand-new pitch line, so any prior import-
            # locked offset value no longer makes sense -- fall back to
            # depth-driven recommendation mode.
            self._clear_imported_cal_line_offset_lock()
            self.pick_pitch_line_btn.setText("Click Pitch Start Point")
            self.pick_pitch_line_btn.setStyleSheet(active_style)
            if hasattr(self, 'calibration_frame'):
                self.calibration_frame.setFocus()
            self.canvas_widget.setCursor(Qt.CursorShape.CrossCursor)
            self.set_cal_info_text("Click the start point, and then the end point of the pitch line on the plot.")
            if hasattr(self, 'activity_log_text'):
                self.activity_log_text.setReadOnly(False)
                cursor = self.activity_log_text.textCursor()
                cursor.movePosition(QTextCursor.MoveOperation.End)
                char_format = QTextCharFormat()
                char_format.setForeground(QColor(255, 165, 0))
                cursor.setCharFormat(char_format)
                cursor.insertText("[Calibration] Left click the starting and ending points of the pitch line on the plot.\n")
                char_format.setForeground(QColor(224, 224, 224))  # Light gray for dark mode; never black
                cursor.setCharFormat(char_format)
                self.activity_log_text.setTextCursor(cursor)
                self.activity_log_text.setReadOnly(True)
            if hasattr(self, 'pitch_line_info_text') and self.pitch_line_info_text is not None:
                self.pitch_line_info_text.set_visible(False)
                self.pitch_line_info_text = None
                self.canvas.draw_idle()
        else:
            # Cancelling drawing mid-pick -- drop the orange/bold styling
            # so the button reads neutrally as "Draw Pitch Line" again.
            self.pick_pitch_line_btn.setText("Draw Pitch Line")
            self.pick_pitch_line_btn.setStyleSheet("")
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            if hasattr(self, 'pitch_line_info_text') and self.pitch_line_info_text is not None:
                self.pitch_line_info_text.set_visible(False)
                self.pitch_line_info_text = None
                self.canvas.draw_idle()
        self._update_cal_line_times()

    def _toggle_edit_pitch_line_mode(self):
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning","Disabled Feature", "Geospatial libraries not loaded. Cannot edit pitch line.")
            return
        if self.geotiff_dataset_original is None:
            self._show_message("warning","No GeoTIFF", "Load a GeoTIFF first to edit a pitch line.")
            return
        if len(self.pitch_line_points) < 2:
            self._show_message("warning","No Pitch Line", "Draw a pitch line first before editing it.")
            return

        self.edit_pitch_line_mode = not self.edit_pitch_line_mode
        # Style used elsewhere in the app for the "next logical action" button.
        # Keep this constant in one place so the in/out paths stay symmetric.
        active_style = "QPushButton { color: rgb(255, 165, 0); font-weight: bold; }"
        if self.edit_pitch_line_mode:
            self.heading_lines = []
            self._plot_survey_plan()

            start_lat, start_lon = self.pitch_line_points[0]
            end_lat, end_lon = self.pitch_line_points[1]

            self.pitch_line_start_handle = self.ax.scatter([start_lon], [start_lat],
                                                         color='red', s=100, marker='o',
                                                         edgecolors='black', linewidth=2,
                                                         zorder=10, picker=5)
            self.pitch_line_end_handle = self.ax.scatter([end_lon], [end_lat],
                                                       color='blue', s=100, marker='o',
                                                       edgecolors='black', linewidth=2,
                                                       zorder=10, picker=5)

            self.pitch_line_pick_cid = self.canvas.mpl_connect('pick_event', self._on_pitch_line_handle_pick)
            self.pitch_line_motion_cid = self.canvas.mpl_connect('motion_notify_event', self._on_pitch_line_handle_motion)
            self.pitch_line_release_cid = self.canvas.mpl_connect('button_release_event', self._on_pitch_line_handle_release)

            self.edit_pitch_line_btn.setText("Click to Stop Editing")
            self.edit_pitch_line_btn.setStyleSheet(active_style)
            # While we're in edit mode, any "next logical action"
            # highlighting on the heading/roll buttons is no longer
            # accurate (heading lines were just cleared, and a roll
            # line drawn against the old pitch line would now be wrong).
            # Snapshot whatever styles those buttons had so we can
            # restore them when the user stops editing.
            self._cal_edit_pre_style_add_heading = (
                self.add_heading_lines_btn.styleSheet()
                if hasattr(self, 'add_heading_lines_btn') else ""
            )
            self._cal_edit_pre_style_pick_roll = (
                self.pick_roll_line_btn.styleSheet()
                if hasattr(self, 'pick_roll_line_btn') else ""
            )
            if hasattr(self, 'add_heading_lines_btn'):
                self.add_heading_lines_btn.setStyleSheet("")
            if hasattr(self, 'pick_roll_line_btn'):
                self.pick_roll_line_btn.setStyleSheet("")
            self.canvas_widget.setCursor(Qt.CursorShape.SizeAllCursor)
            self.set_cal_info_text("You can drag the red (start) and blue (end) points to edit the pitch line. Heading lines have been cleared.")
            self._publish_drag_handles()
        else:
            if self.pitch_line_start_handle or self.pitch_line_end_handle:
                self._plot_survey_plan()
                self.pitch_line_start_handle = None
                self.pitch_line_end_handle = None

            if hasattr(self, 'pitch_line_pick_cid'):
                self.canvas.mpl_disconnect(self.pitch_line_pick_cid)
            if hasattr(self, 'pitch_line_motion_cid'):
                self.canvas.mpl_disconnect(self.pitch_line_motion_cid)
            if hasattr(self, 'pitch_line_release_cid'):
                self.canvas.mpl_disconnect(self.pitch_line_release_cid)

            self.edit_pitch_line_btn.setText("Edit Pitch Line")
            self.edit_pitch_line_btn.setStyleSheet("")
            # Restore the heading/roll button styles to whatever they
            # were before we entered edit mode (typically orange + bold,
            # since they were the next logical actions after the pitch
            # line was originally drawn).
            if hasattr(self, 'add_heading_lines_btn'):
                self.add_heading_lines_btn.setStyleSheet(
                    getattr(self, "_cal_edit_pre_style_add_heading", "") or ""
                )
            if hasattr(self, 'pick_roll_line_btn'):
                self.pick_roll_line_btn.setStyleSheet(
                    getattr(self, "_cal_edit_pre_style_pick_roll", "") or ""
                )
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            self.dragging_pitch_line_handle = None

            self._plot_survey_plan()
            # Editing the pitch line returns the offset to depth-driven
            # recommendation mode, releasing any prior import-locked value.
            self._clear_imported_cal_line_offset_lock()
            self._update_cal_line_offset_from_pitch_line()
            if hasattr(self, "_draw_current_profile"):
                self._draw_current_profile()
            elif hasattr(self, "_draw_pitch_line_profile"):
                self._draw_pitch_line_profile()
            self._update_cal_export_name_from_pitch_line()
            self._update_cal_line_times()

            self.set_cal_info_text("Pitch line editing completed.")

    def _toggle_pick_roll_line_mode(self):
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning","Disabled Feature", "Geospatial libraries not loaded. Cannot pick roll line.")
            return
        if self.geotiff_dataset_original is None:
            self._show_message("warning","No GeoTIFF", "Load a GeoTIFF first to pick a roll line.")
            return
        self.pick_roll_line_mode = not self.pick_roll_line_mode
        # Same orange+bold convention as the Draw Pitch Line drawing
        # mode (see ``_toggle_pick_pitch_line_mode``).
        active_style = "QPushButton { color: rgb(255, 165, 0); font-weight: bold; }"
        if self.pick_roll_line_mode:
            self.roll_line_points = []
            self.pick_roll_line_btn.setText("Click Roll Line Start Point")
            self.pick_roll_line_btn.setStyleSheet(active_style)
            if hasattr(self, 'calibration_frame'):
                self.calibration_frame.setFocus()
            self.canvas_widget.setCursor(Qt.CursorShape.CrossCursor)
            self.set_cal_info_text("Click the start point, and then the end point of the roll line on the plot.")
            if hasattr(self, 'activity_log_text'):
                self.activity_log_text.setReadOnly(False)
                cursor = self.activity_log_text.textCursor()
                cursor.movePosition(QTextCursor.MoveOperation.End)
                char_format = QTextCharFormat()
                char_format.setForeground(QColor(255, 165, 0))
                cursor.setCharFormat(char_format)
                cursor.insertText("[Calibration] Left click the starting and ending points of the roll line on the plot.\n")
                char_format.setForeground(QColor(224, 224, 224))  # Light gray for dark mode; never black
                cursor.setCharFormat(char_format)
                self.activity_log_text.setTextCursor(cursor)
                self.activity_log_text.setReadOnly(True)
        else:
            # Cancelling drawing mid-pick -- drop the orange/bold styling
            # so the button reads neutrally as "Draw Roll Line" again.
            self.pick_roll_line_btn.setText("Draw Roll Line")
            self.pick_roll_line_btn.setStyleSheet("")
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
        self._update_cal_line_times()

    def _toggle_edit_roll_line_mode(self):
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning","Disabled Feature", "Geospatial libraries not loaded. Cannot edit roll line.")
            return
        if self.geotiff_dataset_original is None:
            self._show_message("warning","No GeoTIFF", "Load a GeoTIFF first to edit a roll line.")
            return
        if len(self.roll_line_points) < 2:
            self._show_message("warning","No Roll Line", "Draw a roll line first before editing it.")
            return

        self.edit_roll_line_mode = not self.edit_roll_line_mode
        # Same orange-bold convention as the Pitch line "Click to Stop
        # Editing" toggle (see ``_toggle_edit_pitch_line_mode``).
        active_style = "QPushButton { color: rgb(255, 165, 0); font-weight: bold; }"
        if self.edit_roll_line_mode:
            (lat1, lon1), (lat2, lon2) = self.roll_line_points
            self.roll_line_start_handle = self.ax.scatter([lon1], [lat1], c='red', s=100, zorder=10, picker=True)
            self.roll_line_end_handle = self.ax.scatter([lon2], [lat2], c='blue', s=100, zorder=10, picker=True)

            self.roll_line_pick_cid = self.canvas.mpl_connect('pick_event', self._on_roll_line_handle_pick)
            self.roll_line_motion_cid = self.canvas.mpl_connect('motion_notify_event', self._on_roll_line_handle_motion)
            self.roll_line_release_cid = self.canvas.mpl_connect('button_release_event', self._on_roll_line_handle_release)

            self.edit_roll_line_btn.setText("Click to Stop Editing")
            self.edit_roll_line_btn.setStyleSheet(active_style)
            # Mirror the pitch-edit behavior: while we're in roll-edit
            # mode, snapshot the "next logical action" highlighting on the
            # other action buttons and reset them to neutral so the
            # active "Editing" indicator is the only highlight on screen.
            # Restored on exit.
            self._cal_roll_edit_pre_style_pick_pitch = (
                self.pick_pitch_line_btn.styleSheet()
                if hasattr(self, 'pick_pitch_line_btn') else ""
            )
            self._cal_roll_edit_pre_style_add_heading = (
                self.add_heading_lines_btn.styleSheet()
                if hasattr(self, 'add_heading_lines_btn') else ""
            )
            self._cal_roll_edit_pre_style_pick_roll = (
                self.pick_roll_line_btn.styleSheet()
                if hasattr(self, 'pick_roll_line_btn') else ""
            )
            if hasattr(self, 'pick_pitch_line_btn'):
                self.pick_pitch_line_btn.setStyleSheet("")
            if hasattr(self, 'add_heading_lines_btn'):
                self.add_heading_lines_btn.setStyleSheet("")
            if hasattr(self, 'pick_roll_line_btn'):
                self.pick_roll_line_btn.setStyleSheet("")
            self.canvas_widget.setCursor(Qt.CursorShape.SizeAllCursor)
            self.set_cal_info_text("You can drag the red (start) and blue (end) points to edit the roll line.")
            self._publish_drag_handles()
        else:
            if self.roll_line_start_handle or self.roll_line_end_handle:
                self._plot_survey_plan()
                self.roll_line_start_handle = None
                self.roll_line_end_handle = None

            if hasattr(self, 'roll_line_pick_cid'):
                self.canvas.mpl_disconnect(self.roll_line_pick_cid)
            if hasattr(self, 'roll_line_motion_cid'):
                self.canvas.mpl_disconnect(self.roll_line_motion_cid)
            if hasattr(self, 'roll_line_release_cid'):
                self.canvas.mpl_disconnect(self.roll_line_release_cid)

            self.edit_roll_line_btn.setText("Edit Roll Line")
            self.edit_roll_line_btn.setStyleSheet("")
            # Restore the styles that were in place when the user
            # entered roll-edit mode (typically all neutral by this
            # point in the workflow, but defensive against any other
            # action button that was still highlighted).
            if hasattr(self, 'pick_pitch_line_btn'):
                self.pick_pitch_line_btn.setStyleSheet(
                    getattr(self, "_cal_roll_edit_pre_style_pick_pitch", "") or ""
                )
            if hasattr(self, 'add_heading_lines_btn'):
                self.add_heading_lines_btn.setStyleSheet(
                    getattr(self, "_cal_roll_edit_pre_style_add_heading", "") or ""
                )
            if hasattr(self, 'pick_roll_line_btn'):
                self.pick_roll_line_btn.setStyleSheet(
                    getattr(self, "_cal_roll_edit_pre_style_pick_roll", "") or ""
                )
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            self.dragging_roll_line_handle = None

            self._update_cal_line_times()

            self.set_cal_info_text("Roll line editing completed.")

    def _on_pitch_line_handle_pick(self, event):
        if not self.edit_pitch_line_mode:
            return
        if event.mouseevent.button != 1:
            return
        if event.artist == self.pitch_line_start_handle:
            self.dragging_pitch_line_handle = 'start'
        elif event.artist == self.pitch_line_end_handle:
            self.dragging_pitch_line_handle = 'end'

    def _on_pitch_line_handle_motion(self, event):
        if not self.edit_pitch_line_mode or not self.dragging_pitch_line_handle:
            return
        if event.inaxes != self.ax:
            return
        if event.xdata is None or event.ydata is None:
            return

        if self.dragging_pitch_line_handle == 'start' and self.pitch_line_start_handle is not None:
            self.pitch_line_start_handle.set_offsets([[event.xdata, event.ydata]])
            self.pitch_line_points[0] = (event.ydata, event.xdata)
        elif self.dragging_pitch_line_handle == 'end' and self.pitch_line_end_handle is not None:
            self.pitch_line_end_handle.set_offsets([[event.xdata, event.ydata]])
            self.pitch_line_points[1] = (event.ydata, event.xdata)

        if hasattr(self, 'pitch_line_edit_line') and self.pitch_line_edit_line is not None:
            self.pitch_line_edit_line.set_data(
                [self.pitch_line_points[0][1], self.pitch_line_points[1][1]],
                [self.pitch_line_points[0][0], self.pitch_line_points[1][0]]
            )
        else:
            (lat1, lon1), (lat2, lon2) = self.pitch_line_points
            self.pitch_line_edit_line, = self.ax.plot([lon1, lon2], [lat1, lat2], color='orange', linewidth=2, zorder=9)

        if hasattr(self, 'pitch_line_tooltip') and self.pitch_line_tooltip is not None:
            depth = self._get_depth_at_point(event.ydata, event.xdata)
            slope = self._calculate_slope_at_point(event.ydata, event.xdata)[1]
            if depth is not None and slope is not None:
                tooltip_text = f"Depth: {depth:.1f} m\nSlope: {slope:.1f}°"
                if self.pitch_line_tooltip_text is not None:
                    self.pitch_line_tooltip_text.set_text(tooltip_text)

        self.canvas.draw_idle()

    def _on_pitch_line_handle_release(self, event):
        if not self.edit_pitch_line_mode:
            return

        if self.dragging_pitch_line_handle:
            if hasattr(self, 'pitch_line_edit_line') and self.pitch_line_edit_line is not None:
                self.pitch_line_edit_line.remove()
                self.pitch_line_edit_line = None
            self._plot_survey_plan(preserve_view_limits=True)

            start_lat, start_lon = self.pitch_line_points[0]
            end_lat, end_lon = self.pitch_line_points[1]

            self.pitch_line_start_handle = self.ax.scatter([start_lon], [start_lat],
                                                         color='red', s=100, marker='o',
                                                         edgecolors='black', linewidth=2,
                                                         zorder=10, picker=5)
            self.pitch_line_end_handle = self.ax.scatter([end_lon], [end_lat],
                                                       color='blue', s=100, marker='o',
                                                       edgecolors='black', linewidth=2,
                                                       zorder=10, picker=5)

            # Dragging the pitch line handles returns the offset to depth-
            # driven recommendation mode, releasing any prior import lock.
            self._clear_imported_cal_line_offset_lock()
            self._update_cal_line_offset_from_pitch_line()
            if hasattr(self, "_draw_current_profile"):
                self._draw_current_profile()
            elif hasattr(self, "_draw_pitch_line_profile"):
                self._draw_pitch_line_profile()
            self._update_cal_export_name_from_pitch_line()
            self._update_cal_line_times()

            try:
                if pyproj is not None:
                    geod = pyproj.Geod(ellps="WGS84")
                    (lat1, lon1), (lat2, lon2) = self.pitch_line_points
                    az12, az21, dist_m = geod.inv(lon1, lat1, lon2, lat2)
                    dist_nm = dist_m / 1852.0
                    speed_knots = float(self.cal_survey_speed_entry.text()) if self.cal_survey_speed_entry.text() else 8.0
                    speed_m_per_h = speed_knots * 1852
                    time_hours = dist_m / speed_m_per_h if speed_m_per_h > 0 else 0
                    time_minutes = time_hours * 60
                    summary = (
                        f"Updated Pitch Line:\n"
                        f"Length: {dist_m:.1f} m ({dist_nm:.3f} nm)\n"
                        f"Azimuth: {az12:.1f}°\n"
                        f"Survey Time: {time_minutes:.1f} min"
                    )
                    self.set_cal_info_text(summary)
            except Exception as e:
                self.set_cal_info_text(f"Error calculating updated pitch line summary: {e}")

            self.dragging_pitch_line_handle = None
            self._publish_drag_handles()

    def _on_roll_line_handle_pick(self, event):
        if not self.edit_roll_line_mode:
            return
        if event.mouseevent.button != 1:
            return
        if event.artist == self.roll_line_start_handle:
            self.dragging_roll_line_handle = 'start'
        elif event.artist == self.roll_line_end_handle:
            self.dragging_roll_line_handle = 'end'

    def _on_roll_line_handle_motion(self, event):
        if not self.edit_roll_line_mode or not self.dragging_roll_line_handle:
            return
        if event.inaxes != self.ax:
            return
        if event.xdata is None or event.ydata is None:
            return

        if self.dragging_roll_line_handle == 'start' and self.roll_line_start_handle is not None:
            self.roll_line_start_handle.set_offsets([[event.xdata, event.ydata]])
            self.roll_line_points[0] = (event.ydata, event.xdata)
        elif self.dragging_roll_line_handle == 'end' and self.roll_line_end_handle is not None:
            self.roll_line_end_handle.set_offsets([[event.xdata, event.ydata]])
            self.roll_line_points[1] = (event.ydata, event.xdata)

        if hasattr(self, 'roll_line_edit_line') and self.roll_line_edit_line is not None:
            self.roll_line_edit_line.set_data(
                [self.roll_line_points[0][1], self.roll_line_points[1][1]],
                [self.roll_line_points[0][0], self.roll_line_points[1][0]]
            )
        else:
            (lat1, lon1), (lat2, lon2) = self.roll_line_points
            self.roll_line_edit_line, = self.ax.plot([lon1, lon2], [lat1, lat2], color='purple', linewidth=2, zorder=9)

        self.canvas.draw_idle()

    def _on_roll_line_handle_release(self, event):
        if not self.edit_roll_line_mode:
            return

        if self.dragging_roll_line_handle:
            if hasattr(self, 'roll_line_edit_line') and self.roll_line_edit_line is not None:
                self.roll_line_edit_line.remove()
                self.roll_line_edit_line = None
            self._plot_survey_plan(preserve_view_limits=True)

            start_lat, start_lon = self.roll_line_points[0]
            end_lat, end_lon = self.roll_line_points[1]

            self.roll_line_start_handle = self.ax.scatter([start_lon], [start_lat],
                                                        color='red', s=100, marker='o',
                                                        edgecolors='black', linewidth=2,
                                                        zorder=10, picker=5)
            self.roll_line_end_handle = self.ax.scatter([end_lon], [end_lat],
                                                      color='blue', s=100, marker='o',
                                                      edgecolors='black', linewidth=2,
                                                      zorder=10, picker=5)

            self._update_cal_line_times()

            try:
                if pyproj is not None:
                    geod = pyproj.Geod(ellps="WGS84")
                    (lat1, lon1), (lat2, lon2) = self.roll_line_points
                    az12, az21, dist_m = geod.inv(lon1, lat1, lon2, lat2)
                    dist_nm = dist_m / 1852.0
                    speed_knots = float(self.cal_survey_speed_entry.text()) if self.cal_survey_speed_entry.text() else 8.0
                    speed_m_per_h = speed_knots * 1852
                    time_hours = dist_m / speed_m_per_h if speed_m_per_h > 0 else 0
                    time_minutes = time_hours * 60
                    summary = (
                        f"Updated Roll Line:\n"
                        f"Length: {dist_m:.1f} m ({dist_nm:.3f} nm)\n"
                        f"Azimuth: {az12:.1f}°\n"
                        f"Survey Time: {time_minutes:.1f} min"
                    )
                    self.set_cal_info_text(summary)
            except Exception as e:
                    self.set_cal_info_text(f"Error calculating updated roll line summary: {e}")

            self.dragging_roll_line_handle = None
            if hasattr(self, "_draw_current_profile"):
                self._draw_current_profile()
            if hasattr(self, "_update_roll_line_info_labels"):
                self._update_roll_line_info_labels()
            self._publish_drag_handles()

    def _load_last_cal_import_dir(self):
        try:
            config = self._read_config()
            if config:
                if 'last_cal_import_dir' in config and os.path.isdir(config['last_cal_import_dir']):
                    self.last_cal_import_dir = config['last_cal_import_dir']
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _save_last_cal_import_dir(self):
        try:
            config = self._read_config()
            config['last_cal_import_dir'] = self.last_cal_import_dir
            self._write_config(config)
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _clear_calibration_lines(self):
        self.pitch_line_points = []
        self.heading_lines = []
        self.roll_line_points = []

        if hasattr(self, 'pitch_shallowest_depth_label'):
            self.pitch_shallowest_depth_label.setText("-")
        if hasattr(self, 'pitch_max_depth_label'):
            self.pitch_max_depth_label.setText("-")
        if hasattr(self, 'pitch_mean_depth_label'):
            self.pitch_mean_depth_label.setText("-")
        if hasattr(self, 'pitch_median_depth_label'):
            self.pitch_median_depth_label.setText("-")
        if hasattr(self, 'pitch_min_slope_label'):
            self.pitch_min_slope_label.setText("-")
        if hasattr(self, 'pitch_max_slope_label'):
            self.pitch_max_slope_label.setText("-")
        if hasattr(self, "roll_shallowest_depth_label"):
            self.roll_shallowest_depth_label.setText("-")
        if hasattr(self, "roll_max_depth_label"):
            self.roll_max_depth_label.setText("-")
        if hasattr(self, "roll_min_slope_label"):
            self.roll_min_slope_label.setText("-")
        if hasattr(self, "roll_max_slope_label"):
            self.roll_max_slope_label.setText("-")

        self._plot_survey_plan(preserve_view_limits=True)
        if hasattr(self, "_draw_current_profile"):
            self._draw_current_profile()
        elif hasattr(self, "_draw_pitch_line_profile"):
            self._draw_pitch_line_profile()
        self._update_cal_line_times()
        self._update_cal_export_name_from_pitch_line()
        self._update_pitch_line_button_states()
        self._update_roll_line_button_states()
        self._update_line_planning_button_states()
        if hasattr(self, 'geotiff_dataset_original') and self.geotiff_dataset_original is not None:
            if hasattr(self, 'pick_pitch_line_btn'):
                self.pick_pitch_line_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
        else:
            if hasattr(self, 'pick_pitch_line_btn'):
                self.pick_pitch_line_btn.setStyleSheet("")
        if hasattr(self, 'add_heading_lines_btn'):
            self.add_heading_lines_btn.setStyleSheet("")
        if hasattr(self, 'pick_roll_line_btn'):
            self.pick_roll_line_btn.setStyleSheet("")

    def _update_pitch_line_button_states(self):
        has_pitch_line = hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2
        if hasattr(self, 'edit_pitch_line_btn'):
            self.edit_pitch_line_btn.setEnabled(has_pitch_line)
        if hasattr(self, 'add_heading_lines_btn'):
            self.add_heading_lines_btn.setEnabled(has_pitch_line)
        self._update_reverse_line_button_states()

    def _update_roll_line_button_states(self):
        has_roll_line = hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2
        if hasattr(self, 'edit_roll_line_btn'):
            self.edit_roll_line_btn.setEnabled(has_roll_line)
        self._update_reverse_line_button_states()
        if hasattr(self, "_update_roll_line_info_labels"):
            self._update_roll_line_info_labels()

    def _update_reverse_line_button_states(self):
        has_pitch = hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2
        has_roll = hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2
        has_h1 = hasattr(self, 'heading_lines') and len(self.heading_lines) >= 1
        has_h2 = hasattr(self, 'heading_lines') and len(self.heading_lines) >= 2
        if hasattr(self, 'reverse_line_direction_btn'):
            self.reverse_line_direction_btn.setEnabled(has_pitch or has_roll or has_h1 or has_h2)

    def _on_reverse_line_direction_clicked(self):
        available = []
        if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
            available.append('pitch')
        if hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2:
            available.append('roll')
        if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 1:
            available.append('heading1')
        if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 2:
            available.append('heading2')
        if not available:
            self._show_message("info", "Reverse Line Direction", "No calibration lines to reverse.")
            return
        dialog = ReverseLineDirectionDialog(self, available)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return
        selected = dialog.get_selected_lines()
        if not selected:
            return
        for line_type in selected:
            self._reverse_calibration_line(line_type, redraw=False)
        self._plot_survey_plan(preserve_view_limits=True)
        if hasattr(self, "_draw_current_profile"):
            self._draw_current_profile()
        elif hasattr(self, "_draw_pitch_line_profile"):
            self._draw_pitch_line_profile()
        if hasattr(self, '_update_cal_line_times'):
            self._update_cal_line_times()
        stats = self._calculate_calibration_survey_statistics()
        labels = [ReverseLineDirectionDialog.LINE_LABELS.get(k, k) for k in selected]
        if stats:
            self.set_cal_info_text(
                f"Reversed: {', '.join(labels)}. Calibration Test Info has been updated (travel and total time may have changed).",
                append=False
            )
        else:
            self.set_cal_info_text(f"Reversed: {', '.join(labels)}.", append=False)

    def _reverse_calibration_line(self, line_type, *, redraw=True):
        """Swap start and end points for the given calibration line. If redraw is True, redraws plot and updates info."""
        if line_type == 'pitch':
            if getattr(self, 'edit_pitch_line_mode', False):
                self._toggle_edit_pitch_line_mode()
            if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
                self.pitch_line_points = [self.pitch_line_points[1], self.pitch_line_points[0]]
                self._clear_imported_cal_line_offset_lock()
                if hasattr(self, "_update_cal_export_name_from_pitch_line"):
                    self._update_cal_export_name_from_pitch_line()
        elif line_type == 'roll':
            if getattr(self, 'edit_roll_line_mode', False):
                self._toggle_edit_roll_line_mode()
            if hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2:
                self.roll_line_points = [self.roll_line_points[1], self.roll_line_points[0]]
        elif line_type == 'heading1' and hasattr(self, 'heading_lines') and len(self.heading_lines) >= 1:
            self.heading_lines[0] = [self.heading_lines[0][1], self.heading_lines[0][0]]
        elif line_type == 'heading2' and hasattr(self, 'heading_lines') and len(self.heading_lines) >= 2:
            self.heading_lines[1] = [self.heading_lines[1][1], self.heading_lines[1][0]]
        else:
            return
        if redraw:
            self._plot_survey_plan(preserve_view_limits=True)
            if hasattr(self, "_draw_current_profile"):
                self._draw_current_profile()
            elif hasattr(self, "_draw_pitch_line_profile"):
                self._draw_pitch_line_profile()
            if hasattr(self, '_update_cal_line_times'):
                self._update_cal_line_times()
            label = ReverseLineDirectionDialog.LINE_LABELS.get(line_type, line_type)
            stats = self._calculate_calibration_survey_statistics()
            if stats:
                self.set_cal_info_text(
                    f"{label} direction reversed. Calibration Test Info has been updated (travel and total time may have changed).",
                    append=False
                )
            else:
                self.set_cal_info_text(f"{label} direction reversed.", append=False)

    def _update_cal_line_times(self):
        try:
            if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
                (lat1, lon1), (lat2, lon2) = self.pitch_line_points
                if pyproj is not None:
                    geod = pyproj.Geod(ellps="WGS84")
                    _, _, dist = geod.inv(lon1, lat1, lon2, lat2)
                    speed_knots = float(self.cal_survey_speed_entry.text()) if self.cal_survey_speed_entry.text() else 8.0
                    speed_m_per_h = speed_knots * 1852
                    time_hours = dist / speed_m_per_h if speed_m_per_h > 0 else 0
                    time_minutes = time_hours * 60
        except Exception:
            logger.debug("Error ignored", exc_info=True)
        try:
            if hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2:
                (lat1, lon1), (lat2, lon2) = self.roll_line_points
                if pyproj is not None:
                    geod = pyproj.Geod(ellps="WGS84")
                    _, _, dist = geod.inv(lon1, lat1, lon2, lat2)
                    speed_knots = float(self.cal_survey_speed_entry.text()) if self.cal_survey_speed_entry.text() else 8.0
                    speed_m_per_h = speed_knots * 1852
                    time_hours = dist / speed_m_per_h if speed_m_per_h > 0 else 0
                    time_minutes = time_hours * 60
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _reset_calibration_tab(self):
        self.pitch_line_points = []
        self.heading_lines = []
        self.roll_line_points = []

        self.pick_pitch_line_mode = False
        self.edit_pitch_line_mode = False
        self.pick_roll_line_mode = False
        self.edit_roll_line_mode = False

        self.pitch_line_start_handle = None
        self.pitch_line_end_handle = None
        self.dragging_pitch_line_handle = None
        self.pitch_line_temp_line = None
        self.pitch_line_annotation = None
        self.pitch_line_tooltip = None
        self.pitch_line_tooltip_text = None
        self.pitch_line_edit_line = None
        self.roll_line_start_handle = None
        self.roll_line_end_handle = None
        self.dragging_roll_line_handle = None
        self.roll_line_edit_line = None

        if hasattr(self, 'cal_survey_speed_entry'):
            self.cal_survey_speed_entry.setText("8")
        if hasattr(self, 'cal_lead_in_entry'):
            self.cal_lead_in_entry.setText("0")
        if hasattr(self, 'cal_line_offset_entry'):
            self.cal_line_offset_entry.clear()
        if hasattr(self, 'cal_export_name_entry'):
            self.cal_export_name_entry.clear()
        self._clear_imported_cal_line_offset_lock()

        self._update_pitch_line_button_states()
        self._update_roll_line_button_states()

        if hasattr(self, 'geotiff_dataset_original') and self.geotiff_dataset_original is not None:
            if hasattr(self, 'pick_pitch_line_btn'):
                self.pick_pitch_line_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
        else:
            if hasattr(self, 'pick_pitch_line_btn'):
                self.pick_pitch_line_btn.setStyleSheet("")
        if hasattr(self, 'add_heading_lines_btn'):
            self.add_heading_lines_btn.setStyleSheet("")
        if hasattr(self, 'pick_roll_line_btn'):
            self.pick_roll_line_btn.setStyleSheet("")

        self._plot_survey_plan(preserve_view_limits=True)
        if hasattr(self, "_draw_current_profile"):
            self._draw_current_profile()
        elif hasattr(self, "_draw_pitch_line_profile"):
            self._draw_pitch_line_profile()
        if hasattr(self, '_update_cal_line_times'):
            self._update_cal_line_times()

    def _get_cal_lead_in_m(self):
        """Return calibration lead distance (meters), clamped to >= 0."""
        try:
            lead_in_m = float(self.cal_lead_in_entry.text()) if hasattr(self, "cal_lead_in_entry") and self.cal_lead_in_entry.text() else 0.0
        except Exception:
            lead_in_m = 0.0
        return max(0.0, lead_in_m)

    def _on_cal_lead_in_changed(self):
        """Legacy hook; lead-in uses deferred commit (Enter / blur)."""
        self._apply_cal_lead_in_change()

    def _apply_cal_lead_in_change(self):
        """Refresh calibration plan and stats after lead-in edit settles."""
        try:
            self._plot_survey_plan(preserve_view_limits=True)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
        try:
            self._update_cal_line_times()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _build_calibration_export_points(self, line_key, pts, geod, lead_in_m):
        """Return list of points with lead-in/out points inserted for export."""
        if not pts or len(pts) < 2 or geod is None or lead_in_m <= 0:
            return list(pts)
        start = pts[0]
        end = pts[1]
        try:
            az12, _az21, _ = geod.inv(start[1], start[0], end[1], end[0])
            li_lon, li_lat, _ = geod.fwd(start[1], start[0], (az12 + 180.0) % 360.0, lead_in_m)
            lo_lon, lo_lat = end[1], end[0]
            if line_key in ("pitch", "roll"):
                lo_lon, lo_lat, _ = geod.fwd(end[1], end[0], az12 % 360.0, lead_in_m)
            points = [(li_lat, li_lon), start, end]
            if line_key in ("pitch", "roll"):
                points.append((lo_lat, lo_lon))
            return points
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return list(pts)

    def _export_cal_survey_files(self):
        if hasattr(self, "_commit_all_deferred_line_edits"):
            self._commit_all_deferred_line_edits()
        export_shapefile = self._export_type_enabled("esri_shapefile") if hasattr(self, "_export_type_enabled") else True
        export_gpkg = self._export_type_enabled("gpkg") if hasattr(self, "_export_type_enabled") else False
        export_sis = self._export_type_enabled("sis_asciiplan") if hasattr(self, "_export_type_enabled") else True
        export_gpx = self._export_type_enabled("gpx") if hasattr(self, "_export_type_enabled") else True
        export_text_csv = self._export_type_enabled("text_csv") if hasattr(self, "_export_type_enabled") else True
        export_text_txt = self._export_type_enabled("text_txt") if hasattr(self, "_export_type_enabled") else True
        export_hypack = self._export_type_enabled("hypack_lnw") if hasattr(self, "_export_type_enabled") else True
        export_kml = self._export_type_enabled("kml") if hasattr(self, "_export_type_enabled") else True
        export_map_png = self._export_map_png_enabled() if hasattr(self, "_export_map_png_enabled") else True
        export_profiles_png = self._export_profiles_png_enabled() if hasattr(self, "_export_profiles_png_enabled") else True
        fiona = None
        LineString = None
        mapping = None
        if export_shapefile or export_gpkg:
            try:
                import fiona
                from shapely.geometry import LineString
                from shapely.geometry import mapping
            except ImportError:
                self._show_message("warning","Missing Libraries", "fiona and shapely are required for shapefile/GeoPackage export.")
                return
        lines = []
        line_num = 1
        if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
            lines.append((line_num, 'Pitch', self.pitch_line_points))
            line_num += 1
        if hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2:
            lines.append((line_num, 'Roll', self.roll_line_points))
            line_num += 1
        if hasattr(self, 'heading_lines') and len(self.heading_lines) == 2:
            lines.append((line_num, 'Heading1', self.heading_lines[0]))
            line_num += 1
            lines.append((line_num, 'Heading2', self.heading_lines[1]))
            line_num += 1
        if not lines:
            self._show_message("warning","No Data", "No calibration lines to export. Define at least one line.")
            return
        export_name = self.cal_export_name_entry.text().strip() or "calibration_survey"
        export_dir = self._select_export_directory(self.last_export_dir)
        if not export_dir:
            return
        self.last_export_dir = export_dir
        self._save_last_export_dir()
        try:
            exported_geotiff_path = (
                self._maybe_export_survey_geotiff(export_dir, export_name)
                if hasattr(self, "_maybe_export_survey_geotiff")
                else None
            )
            _cal_geotiff = (
                self._resolve_export_params_geotiff_path(
                    exported_geotiff_path, export_dir=export_dir
                )
                if hasattr(self, "_resolve_export_params_geotiff_path")
                else (
                    self.current_geotiff_path
                    if hasattr(self, "current_geotiff_path") and self.current_geotiff_path
                    else None
                )
            )
            geod = pyproj.Geod(ellps="WGS84") if pyproj is not None else None
            lead_in_m = self._get_cal_lead_in_m()
            # --- Build common rows and write DDD/DMM/DMS CSV and TXT via export_utils ---
            cal_rows = []
            export_lines = []
            for num, name, pts in lines:
                role_key = name.lower()
                export_pts = self._build_calibration_export_points(role_key, pts, geod, lead_in_m)
                if name.lower().startswith('pitch'):
                    line_name = 'Pitch'
                    waypoint_labels = ['PLLI', 'PLS', 'PLE', 'PLLO'] if len(export_pts) >= 4 else ['PLS', 'PLE']
                elif name.lower().startswith('roll'):
                    line_name = 'Roll'
                    waypoint_labels = ['RLLI', 'RLS', 'RLE', 'RLLO'] if len(export_pts) >= 4 else ['RLS', 'RLE']
                elif name.lower().startswith('heading'):
                    m = re.search(r'(\d+)', name)
                    n = m.group(1) if m else '1'
                    line_name = f'Heading{n}'
                    waypoint_labels = [f'H{n}LI', f'H{n}S', f'H{n}E'] if len(export_pts) >= 3 else [f'H{n}S', f'H{n}E']
                else:
                    line_name = name
                    waypoint_labels = ['START', 'END']
                if len(waypoint_labels) != len(export_pts):
                    waypoint_labels = ['START', 'END'] if len(export_pts) == 2 else [f"WP{i + 1}" for i in range(len(export_pts))]
                for label, point in zip(waypoint_labels, export_pts):
                    cal_rows.append((num, line_name, label, point[0], point[1]))
                export_lines.append((num, name, export_pts))

            csv_file_path = os.path.join(export_dir, f"{export_name}_DDD.csv")
            ddm_file_path = os.path.join(export_dir, f"{export_name}_DMM.csv")
            dms_file_path = os.path.join(export_dir, f"{export_name}_DMS.csv")
            ddm_txt_file_path = os.path.join(export_dir, f"{export_name}_DMM.txt")
            dms_txt_file_path = os.path.join(export_dir, f"{export_name}_DMS.txt")
            if export_text_csv:
                export_utils.write_ddd_csv(csv_file_path, cal_rows)
                export_utils.write_dmm_csv(ddm_file_path, cal_rows)
                export_utils.write_dms_csv(dms_file_path, cal_rows)
            if export_text_txt:
                export_utils.write_dmm_txt(ddm_txt_file_path, cal_rows)
                export_utils.write_dms_txt(dms_txt_file_path, cal_rows)

            shapefile_path = os.path.join(export_dir, f"{export_name}.shp")
            if (export_shapefile or export_gpkg) and fiona is not None and LineString is not None and mapping is not None:
                schema = {'geometry': 'LineString', 'properties': {'line_num': 'int', 'line_name': 'str'}}
                crs_epsg = 'EPSG:4326'
                features = []
                for num, name, pts in export_lines:
                    shapely_line = LineString([(p[1], p[0]) for p in pts])
                    features.append({'geometry': mapping(shapely_line), 'properties': {'line_num': num, 'line_name': name}})
                if export_shapefile:
                    export_utils.remove_export_file(shapefile_path)
                    with fiona.open(shapefile_path, 'w', driver='ESRI Shapefile', crs=crs_epsg, schema=schema) as collection:
                        collection.writerecords(features)
                self._write_gpkg_if_enabled(shapefile_path, schema, features, crs=crs_epsg)
            geojson_file_path = os.path.join(export_dir, f"{export_name}.geojson")
            geojson_features = []
            for num, name, pts in export_lines:
                geojson_features.append({
                    "type": "Feature",
                    "geometry": {"type": "LineString", "coordinates": [[p[1], p[0]] for p in pts]},
                    "properties": {"line_num": num, "line_name": name},
                })
            export_utils.remove_export_file(geojson_file_path)
            cal_geojson = {
                "type": "FeatureCollection",
                "properties": {
                    "geotiff_path": _cal_geotiff,
                    "geotiff_nan_value": float(getattr(self, "geotiff_nan_value", -99999.0)),
                    "show_contours_var": bool(getattr(self, "show_contours_var", False)),
                    "contour_interval_m": (
                        float(self.contour_interval_entry.text())
                        if hasattr(self, "contour_interval_entry") and self.contour_interval_entry.text()
                        else 200.0
                    ),
                },
                "features": geojson_features,
            }
            if hasattr(self, "_stamp_topography_export_path"):
                self._stamp_topography_export_path(cal_geojson["properties"], export_dir)
            with open(geojson_file_path, 'w', encoding='utf-8') as f:
                json.dump(cal_geojson, f, indent=2)
            lnw_file_path = None
            lnw_lines = [(name, list(pts)) for _num, name, pts in export_lines]
            if export_hypack and lnw_lines:
                all_pts = [p for _name, pts in lnw_lines for p in pts]
                zone, hem = export_utils.compute_utm_zone_from_points(all_pts)
                utm_suffix = f"_UTM{zone}{'N' if hem == 'North' else 'S'}"
                lnw_file_path = os.path.join(export_dir, f"{export_name}{utm_suffix}.lnw")
                if not export_utils.write_lnw(lnw_file_path, lnw_lines):
                    lnw_file_path = None
            sis_file_path = os.path.join(export_dir, f"{export_name}.asciiplan")
            cal_ascii_lines = [(name, list(pts)) for _num, name, pts in export_lines]
            if export_sis:
                export_utils.write_asciiplan(sis_file_path, cal_ascii_lines)
            gpx_file_path = os.path.join(export_dir, f"{export_name}.gpx")
            gpx_written = False
            gpx_per_test_names = []
            if export_gpx:
                gpx_written = export_utils.write_gpx(gpx_file_path, cal_ascii_lines)
                cal_gpx_tests = [(_name, _name, list(pts)) for _num, _name, pts in export_lines]
                gpx_per_test_names = export_utils.write_gpx_per_test_files(
                    export_dir, export_name, cal_gpx_tests, creator="SAT Planner Calibration"
                )
            kml_file_path = os.path.join(export_dir, f"{export_name}.kml")
            kml_written = False
            if export_kml:
                kml_written = export_utils.write_kml(
                    kml_file_path, cal_ascii_lines, document_name=export_name
                )
            txt_file_path = os.path.join(export_dir, f"{export_name}_DDD.txt")
            if export_text_txt:
                export_utils.write_ddd_txt(txt_file_path, cal_rows)
            stats_file_path = os.path.join(export_dir, f"{export_name}_info.txt")
            export_utils.remove_export_file(stats_file_path)
            stats = self._calculate_calibration_survey_statistics()
            if stats:
                stats_text = self._format_calibration_statistics_text(stats, include_export_date=True, export_name=export_name)
                if stats_text:
                    with open(stats_file_path, 'w', encoding='utf-8') as f:
                        f.write(stats_text)
                else:
                    with open(stats_file_path, 'w', encoding='utf-8') as f:
                        f.write("Calibration survey info.\nNo statistics available for this export.\n")
            else:
                with open(stats_file_path, 'w', encoding='utf-8') as f:
                    f.write("Calibration survey info.\nNo statistics available for this export.\n")
            try:
                params = {}
                try:
                    params['line_offset'] = float(self.cal_line_offset_entry.text())
                except Exception:
                    params['line_offset'] = None
                try:
                    params['export_name'] = self.cal_export_name_entry.text().strip()
                except Exception:
                    params['export_name'] = export_name
                try:
                    params['survey_speed'] = float(self.cal_survey_speed_entry.text()) if self.cal_survey_speed_entry.text() else 8.0
                except Exception:
                    params['survey_speed'] = 8.0
                try:
                    params['lead_in_m'] = self._get_cal_lead_in_m()
                except Exception:
                    params['lead_in_m'] = 0.0
                try:
                    params['turn_time'] = (
                        float(self.cal_turn_time_entry.text())
                        if hasattr(self, "cal_turn_time_entry") and self.cal_turn_time_entry.text()
                        else 5.0
                    )
                except Exception:
                    params['turn_time'] = 5.0
                params['geotiff_path'] = _cal_geotiff
                if hasattr(self, "_stamp_topography_export_path"):
                    self._stamp_topography_export_path(params, export_dir)
                params['geotiff_nan_value'] = float(getattr(self, "geotiff_nan_value", -99999.0))
                params['show_contours_var'] = bool(getattr(self, "show_contours_var", False))
                params['contour_interval_m'] = (
                    float(self.contour_interval_entry.text())
                    if hasattr(self, "contour_interval_entry") and self.contour_interval_entry.text()
                    else 200.0
                )
                params['visualization_shapefile_paths'] = list(getattr(self, 'visualization_shapefile_paths', []) or [])
                self._add_geotiff_viz_params_to_params(params)
                json_metadata_path = os.path.join(export_dir, f"{export_name}_params.json")
                export_utils.remove_export_file(json_metadata_path)
                with open(json_metadata_path, 'w', encoding='utf-8') as f:
                    json.dump(params, f, indent=2)
            except Exception as e:
                print(f"Warning: Could not export metadata: {e}")
                json_metadata_path = None
            map_png_path = os.path.join(export_dir, f"{export_name}_map.png")
            if export_map_png:
                if hasattr(self, "_hide_map_hover_tooltip_for_export"):
                    self._hide_map_hover_tooltip_for_export()
                self._save_export_map_png(
                    map_png_path, dpi=300, bbox_inches='tight', facecolor='white'
                )
            pitch_profile_png_path = None
            pitch_profile_csv_path = None
            roll_profile_png_path = None
            roll_profile_csv_path = None
            if hasattr(self, "profile_fig") and self.profile_fig is not None:
                if hasattr(self, "pitch_line_points") and len(self.pitch_line_points) == 2:
                    if hasattr(self, "_draw_pitch_line_profile"):
                        self._draw_pitch_line_profile()
                    if export_profiles_png:
                        pitch_profile_png_path = os.path.join(export_dir, f"{export_name}_pitch_profile.png")
                        self._save_export_profile_png(
                            pitch_profile_png_path, dpi=300, bbox_inches="tight", facecolor="white"
                        )
                    p0, p1 = self.pitch_line_points
                    prof_p = self._profile_arrays_along_segment_endpoints(p0[0], p0[1], p1[0], p1[1]) if export_text_csv else (None, None, None)
                    if export_text_csv and prof_p[0] is not None:
                        pitch_profile_csv_path = os.path.join(export_dir, f"{export_name}_pitch_profile.csv")
                        export_utils.write_profile_csv(
                            pitch_profile_csv_path, prof_p[0], prof_p[1], prof_p[2]
                        )
                if hasattr(self, "roll_line_points") and len(self.roll_line_points) == 2:
                    if hasattr(self, "_draw_roll_line_profile"):
                        self._draw_roll_line_profile()
                    if export_profiles_png:
                        roll_profile_png_path = os.path.join(export_dir, f"{export_name}_roll_profile.png")
                        self._save_export_profile_png(
                            roll_profile_png_path, dpi=300, bbox_inches="tight", facecolor="white"
                        )
                    r0, r1 = self.roll_line_points
                    prof_r = self._profile_arrays_along_segment_endpoints(r0[0], r0[1], r1[0], r1[1]) if export_text_csv else (None, None, None)
                    if export_text_csv and prof_r[0] is not None:
                        roll_profile_csv_path = os.path.join(export_dir, f"{export_name}_roll_profile.csv")
                        export_utils.write_profile_csv(
                            roll_profile_csv_path, prof_r[0], prof_r[1], prof_r[2]
                        )
            if hasattr(self, "_draw_current_profile"):
                self._draw_current_profile()
            success_msg = f"Survey exported successfully to:\n- {os.path.basename(geojson_file_path)}\n"
            if export_text_csv:
                success_msg += f"- {os.path.basename(csv_file_path)}\n"
                success_msg += f"- {os.path.basename(ddm_file_path)}\n"
                success_msg += f"- {os.path.basename(dms_file_path)}\n"
            if export_text_txt:
                success_msg += f"- {os.path.basename(txt_file_path)}\n"
                success_msg += f"- {os.path.basename(ddm_txt_file_path)}\n"
                success_msg += f"- {os.path.basename(dms_txt_file_path)}\n"
            if export_shapefile:
                success_msg += f"- {os.path.basename(shapefile_path)}\n"
            if lnw_file_path:
                success_msg += f"- {os.path.basename(lnw_file_path)}\n"
            if export_sis:
                success_msg += f"- {os.path.basename(sis_file_path)}\n"
            if gpx_written:
                success_msg += f"- {os.path.basename(gpx_file_path)}\n"
            if kml_written:
                success_msg += f"- {os.path.basename(kml_file_path)}\n"
            for bn in gpx_per_test_names:
                success_msg += f"- {bn}\n"
            success_msg += f"- {os.path.basename(stats_file_path)}\n"
            if json_metadata_path:
                success_msg += f"- {os.path.basename(json_metadata_path)}\n"
            if export_map_png:
                for bn in self._map_png_export_basenames(map_png_path):
                    success_msg += f"- {bn}\n"
            if pitch_profile_png_path:
                for bn in self._profile_png_export_basenames(pitch_profile_png_path):
                    success_msg += f"- {bn}\n"
            if pitch_profile_csv_path and os.path.isfile(pitch_profile_csv_path):
                success_msg += f"- {os.path.basename(pitch_profile_csv_path)}\n"
            if roll_profile_png_path:
                for bn in self._profile_png_export_basenames(roll_profile_png_path):
                    success_msg += f"- {bn}\n"
            if roll_profile_csv_path and os.path.isfile(roll_profile_csv_path):
                success_msg += f"- {os.path.basename(roll_profile_csv_path)}\n"
            if exported_geotiff_path and os.path.isfile(exported_geotiff_path):
                success_msg += f"- {os.path.basename(exported_geotiff_path)}\n"
            success_msg += f"in directory: {export_dir}"

            status_lines = []
            def _add_status(path):
                if not path:
                    return
                status_lines.append(
                    f"{'OK' if os.path.exists(path) else 'FAILED'}: {os.path.basename(path)}"
                )
            _add_status(geojson_file_path)
            if export_text_csv:
                _add_status(csv_file_path)
                _add_status(ddm_file_path)
                _add_status(dms_file_path)
            if export_text_txt:
                _add_status(txt_file_path)
                _add_status(ddm_txt_file_path)
                _add_status(dms_txt_file_path)
            if export_shapefile:
                _add_status(shapefile_path)
            _add_status(lnw_file_path)
            if export_sis:
                _add_status(sis_file_path)
            if gpx_written:
                _add_status(gpx_file_path)
            if kml_written:
                _add_status(kml_file_path)
            _add_status(stats_file_path)
            _add_status(json_metadata_path)
            if export_map_png:
                _add_status(map_png_path)
            _add_status(pitch_profile_png_path)
            _add_status(pitch_profile_csv_path)
            _add_status(roll_profile_png_path)
            _add_status(roll_profile_csv_path)
            if exported_geotiff_path:
                _add_status(exported_geotiff_path)
            if status_lines:
                self.set_cal_info_text(
                    "Calibration export results:\n" + "\n".join(status_lines),
                    append=True,
                )

            self.set_cal_info_text(success_msg, append=False)
        except Exception as e:
            self._show_message("error","Export Error", f"Failed to export calibration survey files: {e}")

    def _calibration_role_from_name(self, line_name):
        """Infer calibration role from a line/track name."""
        normalized = re.sub(r'[^a-z0-9]+', '', (line_name or '').lower())
        if not normalized:
            return None
        if normalized.startswith('pitch') or normalized in ('pl', 'plsple'):
            return 'pitch'
        if normalized.startswith('roll') or normalized in ('rl', 'rlsrle'):
            return 'roll'
        m = re.search(r'heading([12])', normalized)
        if m:
            return f"heading{m.group(1)}"
        m = re.search(r'h([12])', normalized)
        if m:
            return f"heading{m.group(1)}"
        return None

    def _parse_gpx_segments_for_calibration(self, file_path):
        """Parse GPX tracks/routes into 2-point line segments for calibration import.
        Returns (imported_lines, suggested_assignments)."""
        try:
            tree = ET.parse(file_path)
            root = tree.getroot()
        except Exception as e:
            self._show_message("error", "Import Error", f"Could not parse GPX file: {e}")
            return None, None

        named_lines = []

        track_idx = 1
        for trk in root.findall('.//{*}trk'):
            trk_name_elem = trk.find('{*}name')
            trk_name = trk_name_elem.text.strip() if trk_name_elem is not None and trk_name_elem.text else f"Track{track_idx}"
            trksegs = trk.findall('{*}trkseg')
            for seg_idx, seg in enumerate(trksegs):
                pts = []
                for trkpt in seg.findall('{*}trkpt'):
                    try:
                        lat = float(trkpt.attrib.get('lat'))
                        lon = float(trkpt.attrib.get('lon'))
                        pts.append((lat, lon))
                    except (TypeError, ValueError):
                        continue
                if len(pts) >= 2:
                    seg_name = trk_name if len(trksegs) == 1 else f"{trk_name}_seg{seg_idx + 1}"
                    named_lines.append((seg_name, [pts[0], pts[-1]]))
            track_idx += 1

        route_idx = 1
        for rte in root.findall('.//{*}rte'):
            rte_name_elem = rte.find('{*}name')
            rte_name = rte_name_elem.text.strip() if rte_name_elem is not None and rte_name_elem.text else f"Route{route_idx}"
            pts = []
            for rtept in rte.findall('{*}rtept'):
                try:
                    lat = float(rtept.attrib.get('lat'))
                    lon = float(rtept.attrib.get('lon'))
                    pts.append((lat, lon))
                except (TypeError, ValueError):
                    continue
            if len(pts) >= 2:
                named_lines.append((rte_name, [pts[0], pts[-1]]))
            route_idx += 1

        imported_lines = [line for _name, line in named_lines]
        if not imported_lines:
            return [], {}

        suggested = {}
        used_roles = set()
        for idx, (line_name, _line) in enumerate(named_lines):
            role = self._calibration_role_from_name(line_name)
            if role and role not in used_roles:
                suggested[idx] = role
                used_roles.add(role)

        return imported_lines, suggested

    def _import_cal_survey_files(self):
        """Import calibration survey lines from CSV, GeoJSON, GPX, LNW, DMS, DMM, DDD text file, or shapefile/GeoPackage."""
        # If a GMRT download kicked off by a previous import is still in flight,
        # the import button is showing "Downloading GMRT" -- a click means "cancel".
        if hasattr(self, "_gmrt_is_downloading") and self._gmrt_is_downloading():
            self._gmrt_cancel_active_download()
            return
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "Select Survey File to Import",
            self.last_cal_import_dir,
            "Known Calibration Files (*_DMS.txt *_DMM.txt *_DDD.txt *_DDD.csv *_DMM.csv *_DMS.csv *.csv *.geojson *.json *.gpx *.lnw *.shp *.gpkg);;GPX files (*.gpx);;Hypack LNW files (*.lnw);;Shapefile (*.shp);;GeoPackage (*.gpkg);;Degrees Minutes Seconds Text files (*_DMS.txt);;Degrees Decimal Minutes Text files (*_DMM.txt);;Decimal Degrees Text files (*_DDD.txt);;Decimal Degree CSV files (*_DDD.csv);;DMM CSV files (*_DMM.csv);;DMS CSV files (*_DMS.csv);;CSV files (*.csv);;GeoJSON files (*.geojson);;JSON files (*.json)"
        )
        if not file_path:
            return
        import_dir = os.path.dirname(file_path)
        if import_dir and os.path.isdir(import_dir):
            self.last_cal_import_dir = import_dir
            self._save_last_cal_import_dir()
        try:
            self.pitch_line_points = []
            self.heading_lines = []
            self.roll_line_points = []
            file_ext = os.path.splitext(file_path)[1].lower()
            file_basename = os.path.basename(file_path)
            file_processed = False
            imported_geojson_geotiff_path = None
            imported_geojson_nan_cutoff = None
            imported_geojson_topography_path = None

            # Handle *.lnw format (Hypack LNW)
            if file_ext == '.lnw':
                # Show UTM zone dialog (auto-fill zone/hemisphere from filename when possible)
                utm_dialog = UTMZoneDialog.for_file(self, file_path)
                if utm_dialog.exec() != QDialog.DialogCode.Accepted:
                    return  # User cancelled
                
                utm_zone, hemisphere = utm_dialog.get_utm_info()
                
                imported_lines = self._parse_lnw_file(file_path, utm_zone, hemisphere)
                if imported_lines is None:
                    return  # Error already shown
                if not self._cal_import_line_count_ok(imported_lines):
                    self._show_message(
                        "error",
                        "Calibration Import",
                        f"Calibration survey requires 3 or 4 lines "
                        f"(pitch+headings with shared pitch/roll, or pitch+roll+headings). "
                        f"This file has {len(imported_lines)} lines.",
                    )
                    return
                suggested = _suggest_calibration_assignments_from_geometry(imported_lines)
                dialog = LineAssignmentDialog(self, imported_lines, suggested)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return  # User cancelled
                
                assignments = dialog.get_assignments()
                self._apply_cal_line_assignments(assignments, imported_lines)
                file_processed = True

            # Handle *.shp / *.gpkg (Shapefile or GeoPackage)
            if not file_processed and file_ext in ('.shp', '.gpkg'):
                imported_lines = self._parse_vector_file_as_line_list(file_path)
                if imported_lines is None:
                    return
                if not self._cal_import_line_count_ok(imported_lines):
                    self._show_message(
                        "error",
                        "Calibration Import",
                        f"Calibration survey requires 3 or 4 lines "
                        f"(pitch+headings with shared pitch/roll, or pitch+roll+headings). "
                        f"This file has {len(imported_lines)} lines.",
                    )
                    return
                suggested = _suggest_calibration_assignments_from_geometry(imported_lines)
                dialog = LineAssignmentDialog(self, imported_lines, suggested)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                assignments = dialog.get_assignments()
                self._apply_cal_line_assignments(assignments, imported_lines)
                file_processed = True

            # Handle *_DMS.txt format (Degrees Minutes Seconds)
            if not file_processed and file_basename.lower().endswith('_dms.txt'):
                imported_lines = self._parse_dms_txt_file(file_path)
                if imported_lines is None:
                    return  # Error already shown
                if not self._cal_import_line_count_ok(imported_lines):
                    self._show_message(
                        "error",
                        "Calibration Import",
                        f"Calibration survey requires 3 or 4 lines "
                        f"(pitch+headings with shared pitch/roll, or pitch+roll+headings). "
                        f"This file has {len(imported_lines)} lines.",
                    )
                    return
                file_basename = os.path.basename(file_path)
                suggested = _suggest_calibration_assignments_from_metadata(file_path, file_basename, len(imported_lines))
                if suggested is None:
                    suggested = _suggest_calibration_assignments_from_geometry(imported_lines)
                dialog = LineAssignmentDialog(self, imported_lines, suggested)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return  # User cancelled
                
                assignments = dialog.get_assignments()
                self._apply_cal_line_assignments(assignments, imported_lines)
                file_processed = True
            
            # Handle *_DMM.txt format (Degrees and decimal minutes)
            if not file_processed and file_basename.lower().endswith('_dmm.txt'):
                imported_lines = self._parse_dmm_txt_file(file_path)
                if imported_lines is None:
                    return  # Error already shown
                if not self._cal_import_line_count_ok(imported_lines):
                    self._show_message(
                        "error",
                        "Calibration Import",
                        f"Calibration survey requires 3 or 4 lines "
                        f"(pitch+headings with shared pitch/roll, or pitch+roll+headings). "
                        f"This file has {len(imported_lines)} lines.",
                    )
                    return
                file_basename = os.path.basename(file_path)
                suggested = _suggest_calibration_assignments_from_metadata(file_path, file_basename, len(imported_lines))
                if suggested is None:
                    suggested = _suggest_calibration_assignments_from_geometry(imported_lines)
                dialog = LineAssignmentDialog(self, imported_lines, suggested)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return  # User cancelled
                
                assignments = dialog.get_assignments()
                self._apply_cal_line_assignments(assignments, imported_lines)
                file_processed = True
            
            # Handle *_DDD.txt format (Decimal Degrees)
            if not file_processed and file_basename.lower().endswith('_ddd.txt'):
                imported_lines = self._parse_ddd_txt_file(file_path)
                if imported_lines is None:
                    return  # Error already shown
                if not self._cal_import_line_count_ok(imported_lines):
                    self._show_message(
                        "error",
                        "Calibration Import",
                        f"Calibration survey requires 3 or 4 lines "
                        f"(pitch+headings with shared pitch/roll, or pitch+roll+headings). "
                        f"This file has {len(imported_lines)} lines.",
                    )
                    return
                file_basename = os.path.basename(file_path)
                suggested = _suggest_calibration_assignments_from_metadata(file_path, file_basename, len(imported_lines))
                if suggested is None:
                    suggested = _suggest_calibration_assignments_from_geometry(imported_lines)
                dialog = LineAssignmentDialog(self, imported_lines, suggested)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return  # User cancelled
                
                assignments = dialog.get_assignments()
                self._apply_cal_line_assignments(assignments, imported_lines)
                file_processed = True
            elif not file_processed and file_ext == '.csv':
                with open(file_path, 'r', encoding='utf-8') as csvfile:
                    csv_reader = csv.DictReader(csvfile)
                    lines_data = {}
                    for row in csv_reader:
                        line_name = row.get('Line Name', '').strip()
                        point_label = row.get('Point Label', '').strip()
                        try:
                            lat, lon = lat_lon_decimal_from_survey_csv_row(row)
                        except (ValueError, TypeError):
                            continue
                        if not line_name:
                            continue
                        if line_name not in lines_data:
                            lines_data[line_name] = {}
                        lines_data[line_name][point_label] = (lat, lon)
                    for line_name, points in lines_data.items():
                        line_name_lower = line_name.lower()
                        if line_name_lower.startswith('pitch'):
                            if 'PLS' in points and 'PLE' in points:
                                self.pitch_line_points = [points['PLS'], points['PLE']]
                        elif line_name_lower.startswith('roll'):
                            if 'RLS' in points and 'RLE' in points:
                                self.roll_line_points = [points['RLS'], points['RLE']]
                        elif line_name_lower.startswith('heading'):
                            match = re.search(r'heading\s*(\d+)', line_name_lower)
                            if match:
                                heading_num = int(match.group(1))
                                start_label = f'H{heading_num}S'
                                end_label = f'H{heading_num}E'
                                heading_idx = min(heading_num - 1, 1)
                            else:
                                start_labels = [p for p in points.keys() if p.endswith('S')]
                                end_labels = [p for p in points.keys() if p.endswith('E')]
                                if start_labels and end_labels:
                                    start_label, end_label = start_labels[0], end_labels[0]
                                    heading_idx = 0
                                else:
                                    continue
                            if start_label in points and end_label in points:
                                while len(self.heading_lines) < 2:
                                    self.heading_lines.append([])
                                if heading_idx < 2:
                                    self.heading_lines[heading_idx] = [points[start_label], points[end_label]]
            elif file_ext in ['.geojson', '.json']:
                with open(file_path, 'r', encoding='utf-8') as f:
                    geojson_data = json.load(f)
                if not isinstance(geojson_data, dict):
                    self._show_message("error","Import Error", "Invalid GeoJSON format.")
                    return
                if geojson_data.get('type') == 'FeatureCollection':
                    features = geojson_data.get('features', [])
                    fc_props = geojson_data.get('properties') or {}
                    imported_geojson_geotiff_path = fc_props.get('geotiff_path')
                    imported_geojson_nan_cutoff = fc_props.get('geotiff_nan_value')
                    imported_geojson_topography_path = fc_props.get('topography_geotiff_path')
                    if hasattr(self, "_apply_layer_visibility_from_document"):
                        self._apply_layer_visibility_from_document(fc_props, overview=False)
                elif geojson_data.get('type') == 'Feature':
                    features = [geojson_data]
                else:
                    features = []
                for feature in features:
                    if not isinstance(feature, dict) or feature.get('type') != 'Feature':
                        continue
                    geometry = feature.get('geometry', {})
                    if not isinstance(geometry, dict) or geometry.get('type') != 'LineString':
                        continue
                    coordinates = geometry.get('coordinates', [])
                    if not isinstance(coordinates, list) or len(coordinates) < 2:
                        continue
                    point1 = (coordinates[0][1], coordinates[0][0])
                    point2 = (coordinates[-1][1], coordinates[-1][0])
                    properties = feature.get('properties', {}) or {}
                    if imported_geojson_geotiff_path is None:
                        imported_geojson_geotiff_path = properties.get('geotiff_path')
                    if imported_geojson_topography_path is None:
                        imported_geojson_topography_path = properties.get('topography_geotiff_path')
                    if imported_geojson_nan_cutoff is None:
                        imported_geojson_nan_cutoff = properties.get('geotiff_nan_value')
                    line_name = str(properties.get('line_name', '')).strip().lower()
                    if line_name.startswith('pitch'):
                        self.pitch_line_points = [point1, point2]
                    elif line_name.startswith('roll'):
                        self.roll_line_points = [point1, point2]
                    elif line_name.startswith('heading'):
                        match = re.search(r'heading\s*(\d+)', line_name)
                        heading_idx = min(int(match.group(1)) - 1, 1) if match else 0
                        while len(self.heading_lines) < 2:
                            self.heading_lines.append([])
                        if heading_idx < 2:
                            self.heading_lines[heading_idx] = [point1, point2]
                file_processed = True
            elif file_ext == '.gpx':
                imported_lines, suggested = self._parse_gpx_segments_for_calibration(file_path)
                if imported_lines is None:
                    return
                if not imported_lines:
                    self._show_message("warning", "Import Warning", "No valid GPX track/route segments found.")
                    return
                if len(imported_lines) in (3, 4) and (not suggested or len(suggested) < len(imported_lines)):
                    geom_suggest = _suggest_calibration_assignments_from_geometry(imported_lines)
                    if geom_suggest:
                        for idx, role in geom_suggest.items():
                            if idx not in suggested and role not in suggested.values():
                                suggested[idx] = role
                dialog = LineAssignmentDialog(self, imported_lines, suggested if suggested else None)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                assignments = dialog.get_assignments()
                self._apply_cal_line_assignments(assignments, imported_lines)
                file_processed = True
            elif not file_processed:
                self._show_message("error","Import Error", f"Unsupported file format: {file_ext}")
                return
            if self._ensure_cal_roll_from_pitch_if_missing():
                self.set_cal_info_text(
                    "3-line calibration: pitch and roll share the same line.",
                    append=True,
                )
            params = None
            imported_line_offset = None
            base_name = os.path.splitext(os.path.basename(file_path))[0]
            dir_name = os.path.dirname(file_path)
            base_name_candidates = [base_name]
            for suffix in ("_DDD", "_DMM", "_DMS", "_DD", "_DM"):
                if base_name.endswith(suffix):
                    base_name_candidates.append(base_name[: -len(suffix)])

            for candidate in base_name_candidates:
                metadata_path = os.path.join(dir_name, f"{candidate}_params.json")
                if not os.path.exists(metadata_path):
                    continue
                try:
                    with open(metadata_path, "r", encoding="utf-8") as f:
                        params = json.load(f)
                    break
                except Exception:
                    params = None
            if params and isinstance(params, dict):
                try:
                    if params.get('line_offset') is not None:
                        imported_line_offset = params.get('line_offset')
                        self._set_deferred_field_by_attr(
                            'cal_line_offset_entry', params['line_offset']
                        )
                    if params.get('export_name'):
                        self._set_deferred_field_by_attr(
                            'cal_export_name_entry', params['export_name']
                        )
                        self._cal_export_name_locked_to_params = True
                    else:
                        self._cal_export_name_locked_to_params = False
                    if params.get('survey_speed') is not None:
                        self._set_deferred_field_by_attr(
                            'cal_survey_speed_entry', params['survey_speed']
                        )
                    if params.get('lead_in_m') is not None:
                        self._set_deferred_field_by_attr(
                            'cal_lead_in_entry', params['lead_in_m']
                        )
                    if params.get('turn_time') is not None:
                        self._set_deferred_field_by_attr(
                            'cal_turn_time_entry', params['turn_time']
                        )
                    if params.get('geotiff_nan_value') is not None and hasattr(self, '_set_geotiff_nan_cutoff'):
                        self._set_geotiff_nan_cutoff(params.get('geotiff_nan_value'), update_entry=True)
                    if 'show_contours_var' in params:
                        self.show_contours_var = bool(params.get('show_contours_var'))
                        if hasattr(self, 'show_contours_checkbox'):
                            self.show_contours_checkbox.blockSignals(True)
                            self.show_contours_checkbox.setChecked(self.show_contours_var)
                            self.show_contours_checkbox.blockSignals(False)
                    if params.get('contour_interval_m') is not None:
                        try:
                            self._set_deferred_field_by_attr(
                                'contour_interval_entry',
                                f"{float(params.get('contour_interval_m')):g}",
                            )
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                    self._apply_geotiff_viz_params_from_params(params)
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            elif imported_geojson_nan_cutoff is not None and hasattr(self, '_set_geotiff_nan_cutoff'):
                self._set_geotiff_nan_cutoff(imported_geojson_nan_cutoff, update_entry=True)
            if imported_geojson_geotiff_path and hasattr(self, "_resolve_import_sidecar_path"):
                imported_geojson_geotiff_path = self._resolve_import_sidecar_path(
                    imported_geojson_geotiff_path, dir_name
                )
            if imported_geojson_geotiff_path and hasattr(self, '_load_geotiff_from_path'):
                if os.path.exists(imported_geojson_geotiff_path):
                    self._load_geotiff_from_path(imported_geojson_geotiff_path)
                else:
                    self.set_cal_info_text(f"Saved GeoTIFF not found: {imported_geojson_geotiff_path}. Continuing without GeoTIFF.", append=True)
            topo_stored = imported_geojson_topography_path
            if params and isinstance(params, dict) and params.get("topography_geotiff_path"):
                topo_stored = params.get("topography_geotiff_path")
            if hasattr(self, "_maybe_load_topography_geotiff"):
                self._maybe_load_topography_geotiff(topo_stored, dir_name)
            # Resolve the heading-line offset to display.
            #
            # Order of preference for an *imported* calibration plan:
            #   1) ``line_offset`` from the ``*_params.json`` sidecar, if present.
            #   2) Geometric perpendicular distance from the imported pitch
            #      line to the imported heading lines (the actual offset
            #      embedded in the imported geometry).
            #   3) GeoTIFF-derived median depth along the pitch line (the
            #      "recommended" offset shown when drawing a new plan).
            #
            # Cases (1) and (2) lock the field so a later GeoTIFF / GMRT
            # load won't overwrite it with the depth-based recommendation;
            # the lock releases as soon as the user edits or picks a new
            # pitch line, at which point depth-based behavior resumes.
            self._cal_line_offset_locked_to_import = False
            if hasattr(self, '_update_cal_line_offset_from_pitch_line'):
                self._update_cal_line_offset_from_pitch_line()
                if imported_line_offset is not None:
                    self._apply_imported_cal_line_offset(imported_line_offset)
                else:
                    geom_offset = self._estimate_cal_line_offset_from_imported_geometry()
                    if geom_offset is not None:
                        self._apply_imported_cal_line_offset(geom_offset)
                        if hasattr(self, "set_cal_info_text"):
                            self.set_cal_info_text(
                                f"Heading Line Offset taken from imported geometry: {geom_offset:.2f} m.",
                                append=True,
                            )
            # Suggested export name: from params, else from loaded GeoTIFF, else defer if GMRT download, else pitch-line or generic
            imported_geotiff_path = imported_geojson_geotiff_path
            if params and isinstance(params, dict):
                if params.get("geotiff_path"):
                    imported_geotiff_path = params.get("geotiff_path")
                    if hasattr(self, "_resolve_import_sidecar_path"):
                        imported_geotiff_path = self._resolve_import_sidecar_path(
                            imported_geotiff_path, dir_name
                        )
                if (
                    imported_geotiff_path
                    and os.path.exists(imported_geotiff_path)
                    and hasattr(self, "_load_geotiff_from_path")
                    and self.geotiff_data_array is None
                ):
                    self._load_geotiff_from_path(imported_geotiff_path)
            if hasattr(self, '_deferred_sync_all_bound_params'):
                self._deferred_sync_all_bound_params()
            self._update_pitch_line_button_states()
            self._update_roll_line_button_states()
            if hasattr(self, 'add_heading_lines_btn'):
                has_heading_lines = any(len(line) == 2 for line in self.heading_lines)
                self.add_heading_lines_btn.setEnabled(has_heading_lines)
            for btn_attr in ('pick_pitch_line_btn', 'add_heading_lines_btn', 'pick_roll_line_btn'):
                if hasattr(self, btn_attr):
                    getattr(self, btn_attr).setStyleSheet("")
            self._update_cal_line_times()
            self._plot_survey_plan(preserve_view_limits=True)
            if hasattr(self, "_zoom_to_any_lines"):
                self._zoom_to_any_lines()
            try:
                self._last_user_xlim = self.ax.get_xlim()
                self._last_user_ylim = self.ax.get_ylim()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            if hasattr(self, '_draw_current_profile'):
                self._draw_current_profile()
            elif hasattr(self, '_draw_pitch_line_profile'):
                self._draw_pitch_line_profile()
            imported_lines = []
            if len(self.pitch_line_points) == 2:
                imported_lines.append("Pitch line")
            if len(self.roll_line_points) == 2:
                imported_lines.append("Roll line")
            for i, heading_line in enumerate(self.heading_lines):
                if len(heading_line) == 2:
                    imported_lines.append(f"Heading line {i+1}")
            if imported_lines:
                self.set_cal_info_text(f"Successfully imported: {', '.join(imported_lines)}")
                gmrt_started = self._maybe_prompt_gmrt_download_after_import(
                    geotiff_path=imported_geotiff_path,
                    download_callback=self._download_and_load_gmrt_after_import,
                )
                if not params or not isinstance(params, dict) or not params.get('export_name'):
                    if not gmrt_started:
                        self._set_cal_export_name_after_import()
            else:
                self._show_message("warning","Import Warning", "No valid calibration lines found in the selected file.")
        except Exception as e:
            self._show_message("error","Import Error", f"Failed to import calibration survey files: {e}")
            import traceback
            traceback.print_exc()

    def _download_and_load_gmrt_after_import(self):
        """Compute extent from calibration lines (1° buffer), then use GMRT mixin to download and load."""
        all_points = []
        if len(self.pitch_line_points) == 2:
            all_points.extend(self.pitch_line_points)
        if len(self.roll_line_points) == 2:
            all_points.extend(self.roll_line_points)
        for line in self.heading_lines:
            if len(line) == 2:
                all_points.extend(line)
        if not all_points:
            self._show_message("warning", "GMRT Download", "No calibration line points to compute extent.")
            return
        west, east, south, north = self._gmrt_download_extent_from_points(all_points, prefix="cal")
        split_topo_depths = self._gmrt_split_topo_depths_for_prefix("cal")
        self._download_gmrt_and_load(
            west, east, south, north,
            resolution=self._gmrt_import_resolution_meters("cal"),
            layer="topo",
            default_filename_prefix="GMRT_Bathy",
            log_func=lambda msg, append=True: self.set_cal_info_text(msg, append=append),
            default_directory=getattr(self, "last_cal_import_dir", None),
            split_topo_depths=split_topo_depths,
            gmrt_button=self._active_import_button(),
        )

    def _calculate_calibration_survey_statistics(self):
        """Calculate comprehensive calibration survey statistics including pitch, roll, heading lines and travel distances."""
        try:
            if pyproj is None:
                return None
            geod = pyproj.Geod(ellps="WGS84")
            speed_knots = float(self.cal_survey_speed_entry.text()) if self.cal_survey_speed_entry.text() else 8.0
            speed_m_per_h = speed_knots * 1852
            lead_in_m = self._get_cal_lead_in_m()
            turn_time_min = float(self.cal_turn_time_entry.text()) if hasattr(self, 'cal_turn_time_entry') and self.cal_turn_time_entry.text() else 5.0

            stats = {
                'pitch_line_distance_m': 0.0,
                'pitch_line_time_min': 0.0,
                'roll_line_distance_m': 0.0,
                'roll_line_time_min': 0.0,
                'heading1_distance_m': 0.0,
                'heading1_time_min': 0.0,
                'heading2_distance_m': 0.0,
                'heading2_time_min': 0.0,
                'lead_in_m': lead_in_m,
                'travel_pitch_to_roll_m': 0.0,
                'travel_pitch_to_roll_min': 0.0,
                'travel_roll_to_heading1_m': 0.0,
                'travel_roll_to_heading1_min': 0.0,
                'travel_heading1_to_heading2_m': 0.0,
                'travel_heading1_to_heading2_min': 0.0,
                'total_distance_m': 0.0,
                'total_time_min': 0.0,
                'total_time_hours': 0.0
            }

            if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
                (lat1, lon1), (lat2, lon2) = self.pitch_line_points
                _, _, pitch_distance = geod.inv(lon1, lat1, lon2, lat2)
                stats['pitch_line_distance_m'] = pitch_distance
                # Per pass, count one lead segment: the far-end "lead-out" is the reciprocal run lead-in.
                pitch_pass_distance = pitch_distance + lead_in_m
                pitch_time_hours = pitch_pass_distance / speed_m_per_h if speed_m_per_h > 0 else 0
                # 2 passes + 1 turn time between passes
                stats['pitch_line_time_min'] = pitch_time_hours * 60 * 2 + turn_time_min

            if hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2:
                (lat1, lon1), (lat2, lon2) = self.roll_line_points
                _, _, roll_distance = geod.inv(lon1, lat1, lon2, lat2)
                stats['roll_line_distance_m'] = roll_distance
                # Per pass, count one lead segment: the far-end "lead-out" is the reciprocal run lead-in.
                roll_pass_distance = roll_distance + lead_in_m
                roll_time_hours = roll_pass_distance / speed_m_per_h if speed_m_per_h > 0 else 0
                # 2 passes + 1 turn time between passes
                stats['roll_line_time_min'] = roll_time_hours * 60 * 2 + turn_time_min

            if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 1:
                (lat1, lon1), (lat2, lon2) = self.heading_lines[0]
                _, _, heading1_distance = geod.inv(lon1, lat1, lon2, lat2)
                stats['heading1_distance_m'] = heading1_distance
                heading1_pass_distance = heading1_distance + lead_in_m
                heading1_time_hours = heading1_pass_distance / speed_m_per_h if speed_m_per_h > 0 else 0
                stats['heading1_time_min'] = heading1_time_hours * 60

            if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 2:
                (lat1, lon1), (lat2, lon2) = self.heading_lines[1]
                _, _, heading2_distance = geod.inv(lon1, lat1, lon2, lat2)
                stats['heading2_distance_m'] = heading2_distance
                heading2_pass_distance = heading2_distance + lead_in_m
                heading2_time_hours = heading2_pass_distance / speed_m_per_h if speed_m_per_h > 0 else 0
                stats['heading2_time_min'] = heading2_time_hours * 60

            if (hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2 and
                hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2):
                pitch_start_lat, pitch_start_lon = self.pitch_line_points[0]
                roll_start_lat, roll_start_lon = self.roll_line_points[0]
                _, _, travel_distance = geod.inv(pitch_start_lon, pitch_start_lat, roll_start_lon, roll_start_lat)
                stats['travel_pitch_to_roll_m'] = travel_distance
                travel_time_hours = travel_distance / speed_m_per_h if speed_m_per_h > 0 else 0
                # Travel time + turn time
                stats['travel_pitch_to_roll_min'] = travel_time_hours * 60 + turn_time_min

            if (hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2 and
                hasattr(self, 'heading_lines') and len(self.heading_lines) >= 1):
                roll_start_lat, roll_start_lon = self.roll_line_points[0]
                heading1_start_lat, heading1_start_lon = self.heading_lines[0][0]
                _, _, travel_distance = geod.inv(roll_start_lon, roll_start_lat, heading1_start_lon, heading1_start_lat)
                stats['travel_roll_to_heading1_m'] = travel_distance
                travel_time_hours = travel_distance / speed_m_per_h if speed_m_per_h > 0 else 0
                # Travel time + turn time
                stats['travel_roll_to_heading1_min'] = travel_time_hours * 60 + turn_time_min

            if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 2:
                heading1_end_lat, heading1_end_lon = self.heading_lines[0][1]
                heading2_start_lat, heading2_start_lon = self.heading_lines[1][0]
                _, _, travel_distance = geod.inv(heading1_end_lon, heading1_end_lat, heading2_start_lon, heading2_start_lat)
                stats['travel_heading1_to_heading2_m'] = travel_distance
                travel_time_hours = travel_distance / speed_m_per_h if speed_m_per_h > 0 else 0
                # Travel time + turn time
                stats['travel_heading1_to_heading2_min'] = travel_time_hours * 60 + turn_time_min

            stats['total_distance_m'] = (
                (stats['pitch_line_distance_m'] + lead_in_m) * 2 +
                (stats['roll_line_distance_m'] + lead_in_m) * 2 +
                (stats['heading1_distance_m'] + lead_in_m) +
                (stats['heading2_distance_m'] + lead_in_m) +
                stats['travel_pitch_to_roll_m'] +
                stats['travel_roll_to_heading1_m'] +
                stats['travel_heading1_to_heading2_m']
            )
            stats['total_time_min'] = (
                stats['pitch_line_time_min'] +
                stats['roll_line_time_min'] +
                stats['heading1_time_min'] +
                stats['heading2_time_min'] +
                stats['travel_pitch_to_roll_min'] +
                stats['travel_roll_to_heading1_min'] +
                stats['travel_heading1_to_heading2_min']
            )
            stats['total_time_hours'] = stats['total_time_min'] / 60.0
            
            # Calculate Total Survey Time (2 pitch passes + 2 roll passes + 2 heading passes, without turn times)
            total_survey_time_min = 0.0
            if stats['pitch_line_time_min'] > 0:
                total_survey_time_min += stats['pitch_line_time_min'] - turn_time_min  # Remove 1 turn time from pitch (between passes)
            if stats['roll_line_time_min'] > 0:
                total_survey_time_min += stats['roll_line_time_min'] - turn_time_min  # Remove 1 turn time from roll (between passes)
            total_survey_time_min += stats['heading1_time_min'] + stats['heading2_time_min']
            stats['total_survey_time_min'] = total_survey_time_min
            stats['total_survey_time_hours'] = total_survey_time_min / 60.0
            
            # Calculate Total Transit Time (transit times without turn times)
            total_transit_time_min = 0.0
            if stats['travel_pitch_to_roll_min'] > 0:
                total_transit_time_min += stats['travel_pitch_to_roll_min'] - turn_time_min
            if stats['travel_roll_to_heading1_min'] > 0:
                total_transit_time_min += stats['travel_roll_to_heading1_min'] - turn_time_min
            if stats['travel_heading1_to_heading2_min'] > 0:
                total_transit_time_min += stats['travel_heading1_to_heading2_min'] - turn_time_min
            stats['total_transit_time_min'] = total_transit_time_min
            stats['total_transit_time_hours'] = total_transit_time_min / 60.0
            stats['total_distance_km'] = stats['total_distance_m'] / 1000.0
            stats['total_distance_nm'] = stats['total_distance_m'] / 1852.0
            stats['pitch_line_distance_km'] = stats['pitch_line_distance_m'] / 1000.0
            stats['pitch_line_distance_nm'] = stats['pitch_line_distance_m'] / 1852.0
            stats['roll_line_distance_km'] = stats['roll_line_distance_m'] / 1000.0
            stats['roll_line_distance_nm'] = stats['roll_line_distance_m'] / 1852.0
            stats['heading1_distance_km'] = stats['heading1_distance_m'] / 1000.0
            stats['heading1_distance_nm'] = stats['heading1_distance_m'] / 1852.0
            stats['heading2_distance_km'] = stats['heading2_distance_m'] / 1000.0
            stats['heading2_distance_nm'] = stats['heading2_distance_m'] / 1852.0
            stats['travel_pitch_to_roll_km'] = stats['travel_pitch_to_roll_m'] / 1000.0
            stats['travel_pitch_to_roll_nm'] = stats['travel_pitch_to_roll_m'] / 1852.0
            stats['travel_roll_to_heading1_km'] = stats['travel_roll_to_heading1_m'] / 1000.0
            stats['travel_roll_to_heading1_nm'] = stats['travel_roll_to_heading1_m'] / 1852.0
            stats['travel_heading1_to_heading2_km'] = stats['travel_heading1_to_heading2_m'] / 1000.0
            stats['travel_heading1_to_heading2_nm'] = stats['travel_heading1_to_heading2_m'] / 1852.0

            return stats

        except Exception as e:
            print(f"Error calculating calibration survey statistics: {e}")
            return None

    def _format_calibration_statistics_text(self, stats, include_export_date=False, export_name=None):
        """Format comprehensive calibration survey statistics as text string."""
        if not stats:
            return None
        
        stats_text = "CALIBRATION SURVEY INFORMATION\n"
        stats_text += "=" * 50 + "\n\n"
        if include_export_date and export_name:
            stats_text += f"Calibration Survey: {export_name}\n"
            stats_text += f"Export Date: {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n\n"
        try:
            speed_knots = float(self.cal_survey_speed_entry.text()) if self.cal_survey_speed_entry.text() else 8.0
            stats_text += f"Survey Speed: {speed_knots} knots\n"
        except Exception:
            stats_text += "Survey Speed: 8.0 knots (default)\n"
        lead_in_m = stats.get('lead_in_m', 0.0)
        stats_text += f"Lead-In (per segment): {lead_in_m:.1f} m\n"
        try:
            turn_time_min = float(self.cal_turn_time_entry.text()) if hasattr(self, 'cal_turn_time_entry') and self.cal_turn_time_entry.text() else 5.0
            stats_text += f"Turn Time (per turn): {turn_time_min} min\n\n"
        except Exception:
            turn_time_min = 5.0
            stats_text += f"Turn Time (per turn): {turn_time_min} min (default)\n\n"

        stats_text += "SURVEY LINE DISTANCES, TIMES, DEPTHS, & SLOPES\n"
        stats_text += "-" * 35 + "\n"
        if stats['pitch_line_distance_m'] > 0:
            stats_text += f"Pitch Line (2 passes):\n"
            if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2 and pyproj is not None:
                try:
                    geod = pyproj.Geod(ellps="WGS84")
                    (lat1, lon1), (lat2, lon2) = self.pitch_line_points
                    fwd_az, back_az, _ = geod.inv(lon1, lat1, lon2, lat2)
                    stats_text += f"  Heading: {fwd_az % 360:.1f}°\n"
                    stats_text += f"  Reciprocal Heading: {back_az % 360:.1f}°\n"
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            pitch_pass_m = stats['pitch_line_distance_m'] + lead_in_m
            stats_text += f"  Distance (per pass incl. lead-in): {pitch_pass_m:.1f} m ({pitch_pass_m/1000.0:.3f} km, {pitch_pass_m/1852.0:.3f} nm)\n"
            stats_text += f"  Time (total): {stats['pitch_line_time_min']:.1f} min\n"
            pitch_depths = self._pitch_line_depth_stats_abs_m()
            if pitch_depths:
                stats_text += f"  Minimum Depth (m): {pitch_depths['shallowest']:.2f}\n"
                stats_text += f"  Maximum Depth (m): {pitch_depths['maximum']:.2f}\n"
                stats_text += f"  Minimum Slope (deg): {pitch_depths['min_slope']:.2f}\n" if pitch_depths.get('min_slope') is not None else "  Minimum Slope (deg): -\n"
                stats_text += f"  Maximum Slope (deg): {pitch_depths['max_slope']:.2f}\n" if pitch_depths.get('max_slope') is not None else "  Maximum Slope (deg): -\n"
            else:
                stats_text += "  Minimum Depth (m): -\n"
                stats_text += "  Maximum Depth (m): -\n"
                stats_text += "  Minimum Slope (deg): -\n"
                stats_text += "  Maximum Slope (deg): -\n"
            stats_text += "\n"
        if stats['roll_line_distance_m'] > 0:
            stats_text += f"Roll Line (2 passes):\n"
            if hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2 and pyproj is not None:
                try:
                    geod = pyproj.Geod(ellps="WGS84")
                    (lat1, lon1), (lat2, lon2) = self.roll_line_points
                    fwd_az, back_az, _ = geod.inv(lon1, lat1, lon2, lat2)
                    stats_text += f"  Heading: {fwd_az % 360:.1f}°\n"
                    stats_text += f"  Reciprocal Heading: {back_az % 360:.1f}°\n"
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            roll_pass_m = stats['roll_line_distance_m'] + lead_in_m
            stats_text += f"  Distance (per pass incl. lead-in): {roll_pass_m:.1f} m ({roll_pass_m/1000.0:.3f} km, {roll_pass_m/1852.0:.3f} nm)\n"
            stats_text += f"  Time (total): {stats['roll_line_time_min']:.1f} min\n"
            roll_depths = self._roll_line_depth_stats_abs_m()
            if roll_depths:
                stats_text += f"  Minimum Depth (m): {roll_depths['shallowest']:.2f}\n"
                stats_text += f"  Maximum Depth (m): {roll_depths['maximum']:.2f}\n"
                stats_text += f"  Minimum Slope (deg): {roll_depths['min_slope']:.2f}\n" if roll_depths.get('min_slope') is not None else "  Minimum Slope (deg): -\n"
                stats_text += f"  Maximum Slope (deg): {roll_depths['max_slope']:.2f}\n" if roll_depths.get('max_slope') is not None else "  Maximum Slope (deg): -\n"
            else:
                stats_text += "  Minimum Depth (m): -\n"
                stats_text += "  Maximum Depth (m): -\n"
                stats_text += "  Minimum Slope (deg): -\n"
                stats_text += "  Maximum Slope (deg): -\n"
            stats_text += "\n"
        if stats['heading1_distance_m'] > 0:
            stats_text += "Heading Line 1:\n"
            if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 1 and pyproj is not None:
                try:
                    geod = pyproj.Geod(ellps="WGS84")
                    (lat1, lon1), (lat2, lon2) = self.heading_lines[0]
                    fwd_az, _back_az, _ = geod.inv(lon1, lat1, lon2, lat2)
                    stats_text += f"  Heading: {fwd_az % 360:.1f}°\n"
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            heading1_pass_m = stats['heading1_distance_m'] + lead_in_m
            stats_text += (
                f"  Distance (one pass incl. lead-in): {heading1_pass_m:.1f} m "
                f"({heading1_pass_m/1000.0:.3f} km, {heading1_pass_m/1852.0:.3f} nm)\n"
            )
            stats_text += f"  Time (total): {stats['heading1_time_min']:.1f} min\n\n"
        if stats['heading2_distance_m'] > 0:
            stats_text += "Heading Line 2:\n"
            if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 2 and pyproj is not None:
                try:
                    geod = pyproj.Geod(ellps="WGS84")
                    (lat1, lon1), (lat2, lon2) = self.heading_lines[1]
                    fwd_az, _back_az, _ = geod.inv(lon1, lat1, lon2, lat2)
                    stats_text += f"  Heading: {fwd_az % 360:.1f}°\n"
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            heading2_pass_m = stats['heading2_distance_m'] + lead_in_m
            stats_text += (
                f"  Distance (one pass incl. lead-in): {heading2_pass_m:.1f} m "
                f"({heading2_pass_m/1000.0:.3f} km, {heading2_pass_m/1852.0:.3f} nm)\n"
            )
            stats_text += f"  Time (total): {stats['heading2_time_min']:.1f} min\n\n"
        stats_text += "TRANSIT DISTANCES AND TIMES\n"
        stats_text += "-" * 30 + "\n"
        if stats['travel_pitch_to_roll_m'] > 0:
            stats_text += (
                f"Pitch → Roll: {stats['travel_pitch_to_roll_m']:.1f} m "
                f"({stats['travel_pitch_to_roll_km']:.3f} km, {stats['travel_pitch_to_roll_nm']:.3f} nm), "
                f"{stats['travel_pitch_to_roll_min']:.1f} min\n\n"
            )
        if stats['travel_roll_to_heading1_m'] > 0:
            stats_text += (
                f"Roll → Heading1: {stats['travel_roll_to_heading1_m']:.1f} m "
                f"({stats['travel_roll_to_heading1_km']:.3f} km, {stats['travel_roll_to_heading1_nm']:.3f} nm), "
                f"{stats['travel_roll_to_heading1_min']:.1f} min\n\n"
            )
        if stats['travel_heading1_to_heading2_m'] > 0:
            stats_text += (
                f"Heading1 → Heading2: {stats['travel_heading1_to_heading2_m']:.1f} m "
                f"({stats['travel_heading1_to_heading2_km']:.3f} km, {stats['travel_heading1_to_heading2_nm']:.3f} nm), "
                f"{stats['travel_heading1_to_heading2_min']:.1f} min\n\n"
            )
        # Calculate total turn time
        num_turns = 0
        if stats['pitch_line_distance_m'] > 0:
            num_turns += 1  # Turn between pitch passes
        if stats['roll_line_distance_m'] > 0:
            num_turns += 1  # Turn between roll passes
        if stats['travel_pitch_to_roll_m'] > 0:
            num_turns += 1  # Turn between pitch and roll
        if stats['travel_roll_to_heading1_m'] > 0:
            num_turns += 1  # Turn between roll and heading1
        if stats['travel_heading1_to_heading2_m'] > 0:
            num_turns += 1  # Turn between heading1 and heading2
        
        total_turn_time_min = num_turns * turn_time_min
        
        stats_text += "TOTAL SURVEY SUMMARY\n"
        stats_text += "-" * 25 + "\n"
        stats_text += f"Total Distance: {stats['total_distance_m']:.1f} m ({stats['total_distance_km']:.3f} km, {stats['total_distance_nm']:.3f} nm)\n"
        stats_text += f"Total Survey Time: {stats['total_survey_time_min']:.1f} min ({stats['total_survey_time_hours']:.2f} hr)\n"
        stats_text += f"Total Transit Time: {stats['total_transit_time_min']:.1f} min ({stats['total_transit_time_hours']:.2f} hr)\n"
        stats_text += f"Total Turn Time: {total_turn_time_min:.1f} min ({num_turns} turns × {turn_time_min:.1f} min)\n"
        stats_text += f"Total Time: {stats['total_time_min']:.1f} min ({stats['total_time_hours']:.2f} hr)\n"

        # Calibration Waypoints (DMM)
        dmm_heading = "Calibration Waypoints (DMM)"
        stats_text += f"\n{dmm_heading}\n"
        stats_text += "-" * len(dmm_heading) + "\n"
        if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
            pitch_start = self.pitch_line_points[0]
            pitch_end = self.pitch_line_points[1]
            pitch_pts = self._build_calibration_export_points('pitch', [pitch_start, pitch_end], pyproj.Geod(ellps="WGS84") if pyproj is not None else None, lead_in_m)
            pitch_labels = ['PLLI', 'PLS', 'PLE', 'PLLO'] if len(pitch_pts) >= 4 else ['PLS', 'PLE']
            for label, point in zip(pitch_labels, pitch_pts):
                stats_text += f"{label}: {decimal_degrees_to_ddm(point[0], True)}, {decimal_degrees_to_ddm(point[1], False)}\n"
        if hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2:
            roll_start = self.roll_line_points[0]
            roll_end = self.roll_line_points[1]
            roll_pts = self._build_calibration_export_points('roll', [roll_start, roll_end], pyproj.Geod(ellps="WGS84") if pyproj is not None else None, lead_in_m)
            roll_labels = ['RLLI', 'RLS', 'RLE', 'RLLO'] if len(roll_pts) >= 4 else ['RLS', 'RLE']
            for label, point in zip(roll_labels, roll_pts):
                stats_text += f"{label}: {decimal_degrees_to_ddm(point[0], True)}, {decimal_degrees_to_ddm(point[1], False)}\n"
        if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 1:
            h1_start = self.heading_lines[0][0]
            h1_end = self.heading_lines[0][1]
            h1_pts = self._build_calibration_export_points('heading1', [h1_start, h1_end], pyproj.Geod(ellps="WGS84") if pyproj is not None else None, lead_in_m)
            h1_labels = ['H1LI', 'H1S', 'H1E'] if len(h1_pts) >= 3 else ['H1S', 'H1E']
            for label, point in zip(h1_labels, h1_pts):
                stats_text += f"{label}: {decimal_degrees_to_ddm(point[0], True)}, {decimal_degrees_to_ddm(point[1], False)}\n"
        if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 2:
            h2_start = self.heading_lines[1][0]
            h2_end = self.heading_lines[1][1]
            h2_pts = self._build_calibration_export_points('heading2', [h2_start, h2_end], pyproj.Geod(ellps="WGS84") if pyproj is not None else None, lead_in_m)
            h2_labels = ['H2LI', 'H2S', 'H2E'] if len(h2_pts) >= 3 else ['H2S', 'H2E']
            for label, point in zip(h2_labels, h2_pts):
                stats_text += f"{label}: {decimal_degrees_to_ddm(point[0], True)}, {decimal_degrees_to_ddm(point[1], False)}\n"

        # Calibration Waypoints (DDD)
        ddd_heading = "Calibration Waypoints (DDD)"
        stats_text += f"\n{ddd_heading}\n"
        stats_text += "-" * len(ddd_heading) + "\n"
        if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
            pitch_start = self.pitch_line_points[0]
            pitch_end = self.pitch_line_points[1]
            pitch_pts = self._build_calibration_export_points('pitch', [pitch_start, pitch_end], pyproj.Geod(ellps="WGS84") if pyproj is not None else None, lead_in_m)
            pitch_labels = ['PLLI', 'PLS', 'PLE', 'PLLO'] if len(pitch_pts) >= 4 else ['PLS', 'PLE']
            for label, point in zip(pitch_labels, pitch_pts):
                stats_text += f"{label}: {point[0]:.6f}, {point[1]:.6f}\n"
        if hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2:
            roll_start = self.roll_line_points[0]
            roll_end = self.roll_line_points[1]
            roll_pts = self._build_calibration_export_points('roll', [roll_start, roll_end], pyproj.Geod(ellps="WGS84") if pyproj is not None else None, lead_in_m)
            roll_labels = ['RLLI', 'RLS', 'RLE', 'RLLO'] if len(roll_pts) >= 4 else ['RLS', 'RLE']
            for label, point in zip(roll_labels, roll_pts):
                stats_text += f"{label}: {point[0]:.6f}, {point[1]:.6f}\n"
        if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 1:
            h1_start = self.heading_lines[0][0]
            h1_end = self.heading_lines[0][1]
            h1_pts = self._build_calibration_export_points('heading1', [h1_start, h1_end], pyproj.Geod(ellps="WGS84") if pyproj is not None else None, lead_in_m)
            h1_labels = ['H1LI', 'H1S', 'H1E'] if len(h1_pts) >= 3 else ['H1S', 'H1E']
            for label, point in zip(h1_labels, h1_pts):
                stats_text += f"{label}: {point[0]:.6f}, {point[1]:.6f}\n"
        if hasattr(self, 'heading_lines') and len(self.heading_lines) >= 2:
            h2_start = self.heading_lines[1][0]
            h2_end = self.heading_lines[1][1]
            h2_pts = self._build_calibration_export_points('heading2', [h2_start, h2_end], pyproj.Geod(ellps="WGS84") if pyproj is not None else None, lead_in_m)
            h2_labels = ['H2LI', 'H2S', 'H2E'] if len(h2_pts) >= 3 else ['H2S', 'H2E']
            for label, point in zip(h2_labels, h2_pts):
                stats_text += f"{label}: {point[0]:.6f}, {point[1]:.6f}\n"

        return stats_text

    def _show_calibration_statistics(self):
        """Display comprehensive calibration survey statistics in a custom dialog."""
        stats = self._calculate_calibration_survey_statistics()
        if not stats:
            self._show_message("warning","Statistics Error", "Unable to calculate calibration survey statistics. Please ensure all required lines are drawn.")
            return

        export_name = ""
        if hasattr(self, "cal_export_name_entry") and self.cal_export_name_entry is not None:
            try:
                export_name = self.cal_export_name_entry.text().strip()
            except Exception:
                export_name = ""
        if not export_name:
            export_name = "Current Calibration Survey"
        stats_text = self._format_calibration_statistics_text(
            stats,
            include_export_date=True,
            export_name=export_name,
        )
        if stats_text:
            show_statistics_dialog(self, "Calibration Survey Info", stats_text)

    def _pitch_line_depth_stats_abs_m(self):
        """Depth and slope stats along pitch line from GeoTIFF samples."""
        if (
            self.geotiff_data_array is None
            or self.geotiff_extent is None
            or not hasattr(self, "pitch_line_points")
            or len(self.pitch_line_points) != 2
        ):
            return None
        (lat1, lon1), (lat2, lon2) = self.pitch_line_points
        dists = elevations = slopes = None
        if hasattr(self, "_profile_arrays_along_segment_endpoints"):
            try:
                dists, elevations, slopes = self._profile_arrays_along_segment_endpoints(lat1, lon1, lat2, lon2, n=100)
            except Exception:
                dists = elevations = slopes = None
        if elevations is None:
            lats = np.linspace(lat1, lat2, 100)
            lons = np.linspace(lon1, lon2, 100)
            left, right, bottom, top = tuple(self.geotiff_extent)
            nrows, ncols = self.geotiff_data_array.shape
            rows = ((top - lats) / (top - bottom) * (nrows - 1)).clip(0, nrows - 1)
            cols = ((lons - left) / (right - left) * (ncols - 1)).clip(0, ncols - 1)
            elev_list = []
            slope_list = []
            for r, c in zip(rows, cols):
                ir, ic = int(round(r)), int(round(c))
                elev_list.append(self.geotiff_data_array[ir, ic])
                slope = np.nan
                if 0 < ir < nrows - 1 and 0 < ic < ncols - 1:
                    center_lat = (self.geotiff_extent[2] + self.geotiff_extent[3]) / 2
                    m_per_deg_lat = 111320.0
                    m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat))
                    res_lat_deg = (self.geotiff_extent[3] - self.geotiff_extent[2]) / nrows
                    res_lon_deg = (self.geotiff_extent[1] - self.geotiff_extent[0]) / ncols
                    dx_m = res_lon_deg * m_per_deg_lon
                    dy_m = res_lat_deg * m_per_deg_lat
                    window = self.geotiff_data_array[ir - 1 : ir + 2, ic - 1 : ic + 2]
                    if window.shape == (3, 3) and not np.all(np.isnan(window)):
                        dz_dy, dz_dx = np.gradient(window, dy_m, dx_m)
                        slope = np.degrees(np.arctan(np.sqrt(dz_dx[1, 1] ** 2 + dz_dy[1, 1] ** 2)))
                slope_list.append(slope)
            elevations = np.asarray(elev_list)
            slopes = np.asarray(slope_list)
        else:
            elevations = np.asarray(elevations)
            slopes = np.asarray(slopes)
        if not np.any(~np.isnan(elevations)):
            return None
        median_val = np.nanmedian(elevations)
        mean_val = np.nanmean(elevations)
        min_val = np.nanmin(elevations)
        max_val = np.nanmax(elevations)
        valid_count = int(np.sum(~np.isnan(elevations)))
        finite_slopes = np.isfinite(slopes) & ~np.isnan(slopes)
        min_slope = float(np.nanmin(slopes[finite_slopes])) if np.any(finite_slopes) else None
        max_slope = float(np.nanmax(slopes[finite_slopes])) if np.any(finite_slopes) else None
        return {
            "shallowest": abs(max_val),
            "maximum": abs(min_val),
            "mean": abs(mean_val),
            "median": abs(median_val),
            "min_slope": min_slope,
            "max_slope": max_slope,
            "valid_count": valid_count,
        }

    def _roll_line_depth_stats_abs_m(self):
        """Depth and slope stats along roll line from GeoTIFF samples."""
        if (
            self.geotiff_data_array is None
            or self.geotiff_extent is None
            or not hasattr(self, "roll_line_points")
            or len(self.roll_line_points) != 2
        ):
            return None
        (lat1, lon1), (lat2, lon2) = self.roll_line_points
        dists = elevations = slopes = None
        if hasattr(self, "_profile_arrays_along_segment_endpoints"):
            try:
                dists, elevations, slopes = self._profile_arrays_along_segment_endpoints(lat1, lon1, lat2, lon2, n=100)
            except Exception:
                dists = elevations = slopes = None
        if elevations is None:
            lats = np.linspace(lat1, lat2, 100)
            lons = np.linspace(lon1, lon2, 100)
            left, right, bottom, top = tuple(self.geotiff_extent)
            nrows, ncols = self.geotiff_data_array.shape
            rows = ((top - lats) / (top - bottom) * (nrows - 1)).clip(0, nrows - 1)
            cols = ((lons - left) / (right - left) * (ncols - 1)).clip(0, ncols - 1)
            elev_list = []
            slope_list = []
            for r, c in zip(rows, cols):
                ir, ic = int(round(r)), int(round(c))
                elev_list.append(self.geotiff_data_array[ir, ic])
                slope = np.nan
                if 0 < ir < nrows - 1 and 0 < ic < ncols - 1:
                    center_lat = (self.geotiff_extent[2] + self.geotiff_extent[3]) / 2
                    m_per_deg_lat = 111320.0
                    m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat))
                    res_lat_deg = (self.geotiff_extent[3] - self.geotiff_extent[2]) / nrows
                    res_lon_deg = (self.geotiff_extent[1] - self.geotiff_extent[0]) / ncols
                    dx_m = res_lon_deg * m_per_deg_lon
                    dy_m = res_lat_deg * m_per_deg_lat
                    window = self.geotiff_data_array[ir - 1 : ir + 2, ic - 1 : ic + 2]
                    if window.shape == (3, 3) and not np.all(np.isnan(window)):
                        dz_dy, dz_dx = np.gradient(window, dy_m, dx_m)
                        slope = np.degrees(np.arctan(np.sqrt(dz_dx[1, 1] ** 2 + dz_dy[1, 1] ** 2)))
                slope_list.append(slope)
            elevations = np.asarray(elev_list)
            slopes = np.asarray(slope_list)
        else:
            elevations = np.asarray(elevations)
            slopes = np.asarray(slopes)
        if not np.any(~np.isnan(elevations)):
            return None
        median_val = np.nanmedian(elevations)
        mean_val = np.nanmean(elevations)
        min_val = np.nanmin(elevations)
        max_val = np.nanmax(elevations)
        valid_count = int(np.sum(~np.isnan(elevations)))
        finite_slopes = np.isfinite(slopes) & ~np.isnan(slopes)
        min_slope = float(np.nanmin(slopes[finite_slopes])) if np.any(finite_slopes) else None
        max_slope = float(np.nanmax(slopes[finite_slopes])) if np.any(finite_slopes) else None
        return {
            "shallowest": abs(max_val),
            "maximum": abs(min_val),
            "mean": abs(mean_val),
            "median": abs(median_val),
            "min_slope": min_slope,
            "max_slope": max_slope,
            "valid_count": valid_count,
        }

    def _update_roll_line_info_labels(self):
        """Fill Roll Line Info from along-roll GeoTIFF samples (min/max depth, min/max slope)."""
        if not hasattr(self, "roll_shallowest_depth_label"):
            return
        rd = self._roll_line_depth_stats_abs_m()
        if rd is not None:
            self.roll_shallowest_depth_label.setText(f"{rd['shallowest']:.2f}")
            self.roll_max_depth_label.setText(f"{rd['maximum']:.2f}")
            self.roll_min_slope_label.setText(f"{rd['min_slope']:.2f}" if rd.get("min_slope") is not None else "-")
            self.roll_max_slope_label.setText(f"{rd['max_slope']:.2f}" if rd.get("max_slope") is not None else "-")
        else:
            self.roll_shallowest_depth_label.setText("-")
            self.roll_max_depth_label.setText("-")
            self.roll_min_slope_label.setText("-")
            self.roll_max_slope_label.setText("-")

    def _estimate_cal_line_offset_from_imported_geometry(self):
        """Return the perpendicular distance, in meters, from the imported
        heading lines to the imported pitch line, or ``None`` if it can't be
        computed (missing geometry, no pyproj, etc.).

        For an *imported* calibration plan the heading lines are already in
        place at their original offset; that offset is what the user expects
        to see in the Heading Line Offset field, not a fresh GeoTIFF-derived
        recommendation. The result is the average perpendicular distance
        across all present heading lines (typically two, symmetric about the
        pitch line, so the average just smooths small numerical asymmetry).
        """
        if not hasattr(self, "pitch_line_points") or len(self.pitch_line_points) != 2:
            return None
        if not hasattr(self, "heading_lines"):
            return None
        headings = [
            h for h in self.heading_lines
            if isinstance(h, (list, tuple)) and len(h) == 2
        ]
        if not headings:
            return None
        if pyproj is None:
            return None
        try:
            import math
            geod = pyproj.Geod(ellps="WGS84")
            (p1_lat, p1_lon), (p2_lat, p2_lon) = self.pitch_line_points
            pm_lat = (p1_lat + p2_lat) / 2.0
            pm_lon = (p1_lon + p2_lon) / 2.0
            az_pitch, _, _ = geod.inv(p1_lon, p1_lat, p2_lon, p2_lat)
            distances = []
            for h in headings:
                (h1_lat, h1_lon), (h2_lat, h2_lon) = h
                hm_lat = (h1_lat + h2_lat) / 2.0
                hm_lon = (h1_lon + h2_lon) / 2.0
                az_to_hm, _, dist_to_hm = geod.inv(pm_lon, pm_lat, hm_lon, hm_lat)
                # Wrap signed delta into (-180, 180].
                delta_deg = (az_to_hm - az_pitch + 540.0) % 360.0 - 180.0
                perp = abs(dist_to_hm * math.sin(math.radians(delta_deg)))
                if perp > 0:
                    distances.append(perp)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return None
        if not distances:
            return None
        return sum(distances) / len(distances)

    def _apply_imported_cal_line_offset(self, offset_m):
        """Set the heading-line offset entry from an imported value and lock
        it so subsequent GeoTIFF-depth-driven updates don't overwrite it.
        ``offset_m`` may be int, float, or a numeric string."""
        if offset_m is None:
            return
        try:
            value = float(offset_m)
        except (TypeError, ValueError):
            return
        if hasattr(self, "_set_deferred_field_by_attr"):
            self._set_deferred_field_by_attr("cal_line_offset_entry", f"{value:.2f}")
        elif hasattr(self, "cal_line_offset_entry"):
            self.cal_line_offset_entry.setText(f"{value:.2f}")
        self._cal_line_offset_locked_to_import = True

    def _clear_imported_cal_line_offset_lock(self):
        """Release import locks so depth-based offset and auto export naming
        apply again. Called when the user starts a new survey or modifies the
        plan after import."""
        self._cal_line_offset_locked_to_import = False
        self._cal_export_name_locked_to_params = False

    def _on_cal_line_offset_user_edited(self):
        """Re-enable auto export naming when the user edits line offset after import."""
        self._cal_export_name_locked_to_params = False
        if hasattr(self, "_update_cal_export_name_from_pitch_line"):
            self._update_cal_export_name_from_pitch_line()

    def _update_cal_line_offset_from_pitch_line(self):
        """Calculate heading line offset from median depth along pitch line.

        If the offset is currently locked to an imported value
        (``_cal_line_offset_locked_to_import``), the depth-stats labels are
        still refreshed but the offset entry is left alone."""
        if (
            self.geotiff_data_array is None
            or self.geotiff_extent is None
            or not hasattr(self, "pitch_line_points")
            or len(self.pitch_line_points) != 2
        ):
            if not getattr(self, "_cal_line_offset_locked_to_import", False):
                self.cal_line_offset_entry.clear()
            return
        pd = self._pitch_line_depth_stats_abs_m()
        locked = getattr(self, "_cal_line_offset_locked_to_import", False)
        if pd is not None:
            offset_value = pd["median"]
            if not locked:
                self.cal_line_offset_entry.setText(f"{offset_value:.2f}")
            if hasattr(self, "pitch_shallowest_depth_label"):
                self.pitch_shallowest_depth_label.setText(f"{pd['shallowest']:.2f}")
            if hasattr(self, "pitch_max_depth_label"):
                self.pitch_max_depth_label.setText(f"{pd['maximum']:.2f}")
            if hasattr(self, "pitch_mean_depth_label"):
                self.pitch_mean_depth_label.setText(f"{pd['mean']:.2f}")
            if hasattr(self, "pitch_median_depth_label"):
                self.pitch_median_depth_label.setText(f"{pd['median']:.2f}")
            if hasattr(self, "pitch_min_slope_label"):
                self.pitch_min_slope_label.setText(f"{pd['min_slope']:.2f}" if pd.get("min_slope") is not None else "-")
            if hasattr(self, "pitch_max_slope_label"):
                self.pitch_max_slope_label.setText(f"{pd['max_slope']:.2f}" if pd.get("max_slope") is not None else "-")
            if hasattr(self, "set_cal_info_text"):
                info_msg = (
                    f"Heading Line Offset calculated: {offset_value:.2f} m (median of {pd['valid_count']} points along pitch line). "
                    f"Depth range: {pd['shallowest']:.2f} m (shallowest) to {pd['maximum']:.2f} m (deepest). "
                    f"Mean depth: {pd['mean']:.2f} m, Median depth: {pd['median']:.2f} m."
                )
                if pd.get("min_slope") is not None and pd.get("max_slope") is not None:
                    info_msg += f" Slope range: {pd['min_slope']:.2f}° to {pd['max_slope']:.2f}°."
                self.set_cal_info_text(
                    info_msg,
                    append=False,
                )
        else:
            if not locked:
                self.cal_line_offset_entry.setText("-")
            if hasattr(self, "pitch_shallowest_depth_label"):
                self.pitch_shallowest_depth_label.setText("-")
            if hasattr(self, "pitch_max_depth_label"):
                self.pitch_max_depth_label.setText("-")
            if hasattr(self, "pitch_mean_depth_label"):
                self.pitch_mean_depth_label.setText("-")
            if hasattr(self, "pitch_median_depth_label"):
                self.pitch_median_depth_label.setText("-")
            if hasattr(self, "pitch_min_slope_label"):
                self.pitch_min_slope_label.setText("-")
            if hasattr(self, "pitch_max_slope_label"):
                self.pitch_max_slope_label.setText("-")
            if hasattr(self, "set_cal_info_text") and not locked:
                self.set_cal_info_text(
                    "Heading Line Offset: Could not calculate (no valid elevation data along pitch line).",
                    append=False,
                )
        if hasattr(self, "_update_cal_export_name_from_pitch_line"):
            self._update_cal_export_name_from_pitch_line()

    def _add_heading_lines_from_pitch_line(self):
        """Add heading lines north and south of pitch line at offset distance."""
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot add heading lines.")
            return
        if self.geotiff_dataset_original is None:
            self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first.")
            return
        if not hasattr(self, 'pitch_line_points') or len(self.pitch_line_points) != 2:
            self._show_message("warning", "No Pitch Line", "Pick a pitch line first.")
            return
        try:
            offset_val = float(self.cal_line_offset_entry.text())
            if offset_val <= 0:
                raise ValueError
        except Exception:
            self._show_message("warning", "Invalid Offset", "Line Offset must be a positive number.")
            return
        
        # Get pitch line points (needed for validation and line creation)
        (lat1, lon1), (lat2, lon2) = self.pitch_line_points
        
        # Check if offset is more than 4 times the shallowest depth
        shallowest_depth = None
        # Try to get shallowest depth from label
        if hasattr(self, 'pitch_shallowest_depth_label'):
            try:
                shallowest_depth_text = self.pitch_shallowest_depth_label.text().strip()
                if shallowest_depth_text and shallowest_depth_text != "-":
                    shallowest_depth = float(shallowest_depth_text)
            except (ValueError, AttributeError):
                pass
        
        # If not available from label, recalculate it
        if shallowest_depth is None and self.geotiff_data_array is not None and self.geotiff_extent is not None:
            lats = np.linspace(lat1, lat2, 100)
            lons = np.linspace(lon1, lon2, 100)
            left, right, bottom, top = tuple(self.geotiff_extent)
            nrows, ncols = self.geotiff_data_array.shape
            rows = ((top - lats) / (top - bottom) * (nrows - 1)).clip(0, nrows - 1)
            cols = ((lons - left) / (right - left) * (ncols - 1)).clip(0, ncols - 1)
            elevations = []
            for r, c in zip(rows, cols):
                ir, ic = int(round(r)), int(round(c))
                elevations.append(self.geotiff_data_array[ir, ic])
            elevations = np.array(elevations)
            if np.any(~np.isnan(elevations)):
                max_val = np.nanmax(elevations)
                shallowest_depth = abs(max_val)
        
        # Warn if offset is more than 2 times shallowest depth
        if shallowest_depth is not None and shallowest_depth > 0:
            if offset_val > 2 * shallowest_depth:
                self._show_message(
                    "warning",
                    "Large Offset Warning",
                    f"Heading Line Offset ({offset_val:.2f} m) is more than 2 times the shallowest depth "
                    f"({shallowest_depth:.2f} m). This may result in heading lines that are too far from "
                    f"the pitch line for effective calibration."
                )
        geod = pyproj.Geod(ellps="WGS84")
        az12, az21, dist = geod.inv(lon1, lat1, lon2, lat2)
        perp_az_north = (az12 + 90) % 360
        perp_az_south = (az12 - 90) % 360
        n1_lon, n1_lat, _ = geod.fwd(lon1, lat1, perp_az_north, offset_val)
        n2_lon, n2_lat, _ = geod.fwd(lon2, lat2, perp_az_north, offset_val)
        s1_lon, s1_lat, _ = geod.fwd(lon1, lat1, perp_az_south, offset_val)
        s2_lon, s2_lat, _ = geod.fwd(lon2, lat2, perp_az_south, offset_val)
        self.heading_lines = [
            [(n1_lat, n1_lon), (n2_lat, n2_lon)],
            [(s1_lat, s1_lon), (s2_lat, s2_lon)]
        ]
        self._cal_export_name_locked_to_params = False
        if hasattr(self, "_update_cal_export_name_from_pitch_line"):
            self._update_cal_export_name_from_pitch_line()
        self._plot_survey_plan(preserve_view_limits=True)
        if hasattr(self, 'add_heading_lines_btn'):
            self.add_heading_lines_btn.setStyleSheet("")
        if hasattr(self, 'set_cal_info_text'):
            self.set_cal_info_text("Heading lines have been added north and south of the pitch line.")

    def _set_cal_export_name_after_import(self):
        """Set suggested calibration export name after import (``cal_depth<m>m_pitch<deg>deg``).

        When the offset is locked to an imported value the depth-driven refresh
        is skipped so we don't blow the locked offset away (see
        ``_update_cal_line_offset_from_pitch_line``)."""
        if not hasattr(self, 'cal_export_name_entry'):
            return
        if getattr(self, 'cal_download_gmrt_checkbox', None) and self.cal_download_gmrt_checkbox.isChecked():
            # Normally we defer the export-name composition until GMRT
            # finishes (the post-download callback will run it with depth
            # data). But if the offset was already locked to an imported
            # value, we can compose the name now -- the locked offset
            # survives the post-download refresh, so doing it early just
            # gives the user immediate feedback rather than a momentary
            # blank field.
            if getattr(self, "_cal_line_offset_locked_to_import", False):
                self._update_cal_export_name_from_pitch_line()
            return
        if not getattr(self, "_cal_line_offset_locked_to_import", False):
            self._update_cal_line_offset_from_pitch_line()
        self._update_cal_export_name_from_pitch_line()
        if not self.cal_export_name_entry.text().strip():
            self.cal_export_name_entry.setText(
                self._build_calibration_export_basename()
                if hasattr(self, "_build_calibration_export_basename")
                else "cal_depth0m_pitch0deg"
            )

    def _build_calibration_export_basename(self, mean_depth_m=None, pitch_heading_deg=None):
        """Default export stem: cal_depth<m>m_pitch<deg>deg (depth/heading rounded)."""
        if pitch_heading_deg is None:
            heading = 0
            if hasattr(self, "pitch_line_points") and len(self.pitch_line_points) == 2:
                (lat1, lon1), (lat2, lon2) = self.pitch_line_points
                try:
                    geod = pyproj.Geod(ellps="WGS84")
                    az12, _az21, _dist = geod.inv(lon1, lat1, lon2, lat2)
                    heading = int(round(az12)) % 360
                except Exception:
                    heading = 0
        else:
            try:
                heading = int(round(float(pitch_heading_deg) % 360))
            except (TypeError, ValueError):
                heading = 0

        if mean_depth_m is None:
            depth_int = 0
            pd = self._pitch_line_depth_stats_abs_m()
            if pd is not None:
                try:
                    depth_int = int(round(float(pd["mean"])))
                except (TypeError, ValueError, KeyError):
                    depth_int = 0
        else:
            try:
                depth_int = int(round(abs(float(mean_depth_m))))
            except (TypeError, ValueError):
                depth_int = 0

        return f"cal_depth{depth_int}m_pitch{heading}deg"

    # Auto-generated Calibration export name patterns (legacy and current).
    _AUTO_CALIBRATION_EXPORT_NAME_RE = re.compile(
        r"^(?:Calibration_\d+m_\d+deg|cal_depth\d+m_pitch\d+deg)$",
        re.IGNORECASE,
    )

    def _update_cal_export_name_from_pitch_line(self):
        """Update calibration export name from pitch-line mean depth and heading.
        User-customized names are left untouched (unless import-locked, which
        also skips updates).
        """
        if getattr(self, "_cal_export_name_locked_to_params", False):
            return
        if not hasattr(self, "cal_export_name_entry"):
            return
        if not hasattr(self, "pitch_line_points") or len(self.pitch_line_points) != 2:
            return
        current = (self.cal_export_name_entry.text() or "").strip()
        if current and not self._AUTO_CALIBRATION_EXPORT_NAME_RE.match(current):
            return
        try:
            self.cal_export_name_entry.setText(self._build_calibration_export_basename())
        except Exception:
            logger.debug("Error ignored", exc_info=True)
