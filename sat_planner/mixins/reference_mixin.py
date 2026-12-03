"""
Reference tab: survey lines validation, export/import, info text, reset, statistics.
"""
import logging
import os
import csv
import json
import re
import datetime
import xml.etree.ElementTree as ET

from PyQt6.QtWidgets import (QFileDialog, QDialog, QVBoxLayout, QHBoxLayout,
                             QLabel, QComboBox, QPushButton, QWidget)
from PyQt6.QtGui import QTextCursor

import numpy as np
from sat_planner.maplibre.assignment_preview import AssignmentMapPreview
from sat_planner.constants import GEOSPATIAL_LIBS_AVAILABLE, pyproj, LineString, fiona
from sat_planner import decimal_degrees_to_ddm, export_utils
from sat_planner.utils_geo import lat_lon_decimal_from_survey_csv_row
from sat_planner.utils_ui import show_statistics_dialog

try:
    from .survey_parsers_mixin import UTMZoneDialog
except ImportError:
    UTMZoneDialog = None


logger = logging.getLogger(__name__)


def _line_heading_degrees(geod, line):
    """Return forward azimuth (0-360) from first point to second point of a 2-point line."""
    if not line or len(line) < 2:
        return None
    (lat1, lon1), (lat2, lon2) = line[0], line[1]
    try:
        fwd_az, _, _ = geod.inv(lon1, lat1, lon2, lat2)
        return fwd_az % 360.0
    except Exception:
        logger.debug("Error ignored", exc_info=True)
        return None


def _suggest_crossline_index(imported_lines):
    """Suggest which line index is the crossline (orientation most different from the median).
    Uses orientation 0-180 so opposite directions (e.g. 0° vs 180°) are treated as the same
    line direction; the crossline is usually perpendicular to the reference lines."""
    if not imported_lines or not pyproj:
        return 0
    geod = pyproj.Geod(ellps="WGS84")
    headings = []
    for line in imported_lines:
        h = _line_heading_degrees(geod, line)
        headings.append(h if h is not None else 0.0)
    if len(headings) < 2:
        return 0
    # Normalize to orientation 0-180 (so 0° and 180° count as same direction)
    headings_arr = np.array(headings)
    orientation = headings_arr % 180.0
    median_orient = np.median(orientation)
    # Angular difference in 0-180 space
    diffs = np.abs(orientation - median_orient)
    diffs = np.minimum(diffs, 180.0 - diffs)
    return int(np.argmax(diffs))


class ReferenceLineAssignmentDialog(QDialog):
    """Dialog for assigning imported lines to crossline vs reference lines."""

    def __init__(self, parent, imported_lines):
        super().__init__(parent)
        self.setWindowTitle("Assign Accuracy Survey Lines")
        self.setMinimumSize(900, 700)
        self.setModal(True)
        self.imported_lines = imported_lines
        self.assignments = {}

        main_layout = QVBoxLayout(self)
        main_layout.setContentsMargins(10, 10, 10, 10)
        main_layout.setSpacing(10)

        instructions = QLabel("Assign one line as Crossline and the rest as Accuracy Lines:")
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

        assignment_widget = QWidget()
        assignment_layout = QVBoxLayout(assignment_widget)
        assignment_layout.setContentsMargins(5, 5, 5, 5)
        assignment_label = QLabel("Line Assignments:")
        assignment_label.setStyleSheet("font-weight: bold;")
        assignment_layout.addWidget(assignment_label)

        suggested_cross = _suggest_crossline_index(imported_lines)
        # Non-crossline indices in file order → suggest as Accuracy Line 1, 2, 3, ...
        ref_order_indices = [i for i in range(len(imported_lines)) if i != suggested_cross]
        line_colors = ['red', 'blue', 'green', 'purple', 'orange', 'cyan', 'magenta', 'yellow']
        num_lines = len(imported_lines)
        ref_options = ["Accuracy Line " + str(i + 1) for i in range(num_lines)]
        self.comboboxes = []
        for i in range(num_lines):
            line_widget = QWidget()
            line_layout = QHBoxLayout(line_widget)
            line_layout.setContentsMargins(0, 0, 0, 0)
            line_label = QLabel(f"Line {i+1}:")
            line_label.setMinimumWidth(60)
            line_layout.addWidget(line_label)
            combo = QComboBox()
            combo.addItem("")
            combo.addItem("Crossline")
            for opt in ref_options:
                combo.addItem(opt)
            if i == suggested_cross:
                combo.setCurrentIndex(1)  # Crossline
            else:
                # Suggest accuracy lines in file order: first non-crossline → Accuracy Line 1, etc.
                ref_rank = ref_order_indices.index(i)
                combo.setCurrentIndex(2 + ref_rank)  # 2 = first Accuracy Line option
            self.comboboxes.append(combo)
            line_layout.addWidget(combo)
            color_label = QLabel("●")
            color_label.setStyleSheet(f"color: {line_colors[i % len(line_colors)]}; font-size: 16pt;")
            color_label.setMinimumWidth(30)
            line_layout.addWidget(color_label)
            assignment_layout.addWidget(line_widget)

        main_layout.addWidget(assignment_widget)

        button_layout = QHBoxLayout()
        button_layout.addStretch()
        cancel_btn = QPushButton("Cancel")
        cancel_btn.clicked.connect(self.reject)
        button_layout.addWidget(cancel_btn)
        ok_btn = QPushButton("OK")
        ok_btn.clicked.connect(self._on_ok_clicked)
        button_layout.addWidget(ok_btn)
        main_layout.addLayout(button_layout)

    def _on_ok_clicked(self):
        from PyQt6.QtWidgets import QMessageBox
        crossline_idx = None
        for i, combo in enumerate(self.comboboxes):
            idx = combo.currentIndex()
            if idx == 0:
                QMessageBox.warning(self, "Assignment Error", "Please assign every line.")
                return
            if idx == 1:  # Crossline
                if crossline_idx is not None:
                    QMessageBox.warning(self, "Assignment Error", "Exactly one line must be Crossline.")
                    return
                crossline_idx = i
                self.assignments[i] = 'crossline'
            else:
                # idx 2 = Accuracy Line 1, idx 3 = Accuracy Line 2, ...
                ref_num = idx - 1
                self.assignments[i] = f'ref_{ref_num}'
        if crossline_idx is None:
            QMessageBox.warning(self, "Assignment Error", "Exactly one line must be Crossline.")
            return
        self.accept()

    def get_assignments(self):
        return self.assignments.copy()


class ReferenceMixin:
    """Mixin for reference planning: _validate_inputs, _export_survey_data, _import_survey_files,
    set_ref_info_text, _reset_reference_tab, _calculate_total_survey_time,
    _calculate_reference_survey_statistics, _show_reference_planning_info."""

    def _validate_inputs(self):
        """Validates all input fields and returns a tuple (is_valid, values_dict)."""
        values = {}
        try:
            # Central Latitude
            central_lat_str = self.central_lat_entry.text().strip()
            if not central_lat_str:
                self._show_message("error","Input Error", "Central Latitude cannot be empty.")
                return False, {}
            values['central_lat'] = float(central_lat_str)
            if not (-90 <= values['central_lat'] <= 90):
                self._show_message("error","Input Error", "Central Latitude must be between -90 and 90.")
                return False, {}

            # Central Longitude
            central_lon_str = self.central_lon_entry.text().strip()
            if not central_lon_str:
                self._show_message("error","Input Error", "Central Longitude cannot be empty.")
                return False, {}
            values['central_lon'] = float(central_lon_str)
            if not (-180 <= values['central_lon'] <= 180):
                self._show_message("error","Input Error", "Central Longitude must be between -180 and 180.")
                return False, {}

            # Line Length
            line_length_str = self.line_length_entry.text().strip()
            if not line_length_str:
                self._show_message("error","Input Error", "Line Length cannot be empty.")
                return False, {}
            values['line_length'] = float(line_length_str)
            if not (values['line_length'] > 0):
                self._show_message("error","Input Error", "Line Length must be positive.")
                return False, {}

            # Heading
            heading_str = self.heading_entry.text().strip()
            if not heading_str:
                self._show_message("error","Input Error", "Heading cannot be empty.")
                return False, {}
            values['heading'] = float(heading_str)
            if not (0 <= values['heading'] <= 360):
                self._show_message("error","Input Error", "Heading must be between 0 and 360 degrees.")
                return False, {}

            # Distance Between Lines
            dist_between_lines_str = self.dist_between_lines_entry.text().strip()
            if not dist_between_lines_str:
                self._show_message("error","Input Error", "Distance Between Lines cannot be empty.")
                return False, {}
            values['dist_between_lines'] = float(dist_between_lines_str)
            if not (values['dist_between_lines'] > 0):
                self._show_message("error","Input Error", "Distance Between Lines must be positive.")
                return False, {}

            # Number of Lines
            num_lines_str = self.num_lines_entry.text().strip()
            if not num_lines_str:
                self._show_message("error","Input Error", "Number of Lines cannot be empty.")
                return False, {}
            values['num_lines'] = int(num_lines_str)
            if not (values['num_lines'] > 0):
                self._show_message("error","Input Error", "Number of Lines must be a positive integer.")
                return False, {}

            # Crossline Lead-in/out
            bisect_lead_str = self.bisect_lead_entry.text().strip()
            if not bisect_lead_str:
                self._show_message("error","Input Error", "Crossline Lead-in/out cannot be empty.")
                return False, {}
            values['bisect_lead'] = float(bisect_lead_str)
            if not (values['bisect_lead'] >= 0):
                self._show_message("error","Input Error", "Crossline Lead-in/out cannot be negative.")
                return False, {}

            # Survey Speed
            survey_speed_str = self.survey_speed_entry.text().strip()
            if not survey_speed_str:
                self._show_message("error","Input Error", "Survey Speed cannot be empty.")
                return False, {}
            values['survey_speed'] = float(survey_speed_str)
            if not (values['survey_speed'] > 0):
                self._show_message("error","Input Error", "Survey Speed must be positive.")
                return False, {}

            # Export Name
            values['export_name'] = self.export_name_entry.text().strip()
            if not values['export_name']:
                self._show_message("error","Input Error", "Export Name cannot be empty.")
                return False, {}

            values['offset_direction'] = self.offset_direction_var
            values['line_length_multiplier'] = self.line_length_multiplier  # Get slider value
            values['dist_between_lines_multiplier'] = self.dist_between_lines_multiplier  # Get new slider value

        except ValueError as e:
            self._show_message("error","Input Error", f"Invalid numeric input: {str(e)}")
            return False, {}
        except Exception as e:
            self._show_message("error","Error", f"An unexpected error occurred during input validation: {str(e)}")
            return False, {}

        return True, values

    def _export_survey_data(self):
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning","Disabled Feature", "Geospatial libraries not loaded. Cannot export data.")
            return

        if hasattr(self, "_commit_all_deferred_line_edits"):
            self._commit_all_deferred_line_edits()

        is_valid, values = self._validate_inputs()
        if not is_valid:
            return

        export_name = values['export_name']

        if not self.survey_lines_data and not self.cross_line_data:
            self._show_message("warning","No Data", "No survey lines to export. Generate them first.")
            return

        export_dir = self._select_export_directory(self.last_export_dir)
        if not export_dir:
            return
        self.last_export_dir = export_dir
        self._save_last_export_dir()

        try:
            # --- Build common rows and write DDD/DMM/DMS CSV and TXT via export_utils ---
            ref_rows = []
            for i, line in enumerate(self.survey_lines_data):
                if i % 2 == 0:
                    start, end = line[0], line[1]
                else:
                    start, end = line[1], line[0]
                line_name = f'ReferenceLine{i + 1}'
                ref_rows.append((i + 1, line_name, f'L{i+1}S', start[0], start[1]))
                ref_rows.append((i + 1, line_name, f'L{i+1}E', end[0], end[1]))
            if self.cross_line_data:
                ref_rows.append((0, 'Crossline', 'CLS', self.cross_line_data[0][0], self.cross_line_data[0][1]))
                ref_rows.append((0, 'Crossline', 'CLE', self.cross_line_data[1][0], self.cross_line_data[1][1]))

            csv_file_path = os.path.join(export_dir, f"{export_name}_DDD.csv")
            export_utils.write_ddd_csv(csv_file_path, ref_rows, newline='')
            ddm_file_path = os.path.join(export_dir, f"{export_name}_DMM.csv")
            export_utils.write_dmm_csv(ddm_file_path, ref_rows)
            dms_file_path = os.path.join(export_dir, f"{export_name}_DMS.csv")
            export_utils.write_dms_csv(dms_file_path, ref_rows)
            ddm_txt_file_path = os.path.join(export_dir, f"{export_name}_DMM.txt")
            export_utils.write_dmm_txt(ddm_txt_file_path, ref_rows)
            dms_txt_file_path = os.path.join(export_dir, f"{export_name}_DMS.txt")
            export_utils.write_dms_txt(dms_txt_file_path, ref_rows)

            # --- Export Input Parameters to TXT ---
            params_file_path = os.path.join(export_dir, f"{export_name}_params_DD.txt")
            export_utils.remove_export_file(params_file_path)
            with open(params_file_path, 'w') as f:
                f.write("Survey Plan Input Parameters:\n\n")
                for key, value in values.items():
                    f.write(f"{key.replace('_', ' ').title()}: {value}\n")

            # --- Export to ESRI Shapefile (.shp) ---
            if LineString is not None and fiona is not None:
                schema = {
                    'geometry': 'LineString',
                    'properties': {'line_num': 'int'},
                }
                crs_epsg = 'EPSG:4326'  # WGS 84

                features = []
                # Add main survey lines
                for i, line_coords in enumerate(self.survey_lines_data):
                    # Shapely expects (lon, lat) order
                    shapely_line = LineString([(p[1], p[0]) for p in line_coords])
                    features.append({
                        'geometry': shapely_line.__geo_interface__,
                        'properties': {'line_num': i + 1},
                    })

                # Add bisecting line
                if self.cross_line_data:
                    shapely_cross_line = LineString([(p[1], p[0]) for p in self.cross_line_data])
                    features.append({
                        'geometry': shapely_cross_line.__geo_interface__,
                        'properties': {'line_num': 0},  # Using 0 for crossline
                    })

                shapefile_path = os.path.join(export_dir, f"{export_name}.shp")
                export_utils.remove_export_file(shapefile_path)
                with fiona.open(shapefile_path, 'w', driver='ESRI Shapefile', crs=crs_epsg, schema=schema) as collection:
                    collection.writerecords(features)
                self.set_ref_info_text(
                    f"Data exported successfully to:\n"
                    f"- {os.path.basename(csv_file_path)}\n"
                    f"- {os.path.basename(params_file_path)}\n"
                    f"- {os.path.basename(shapefile_path)} (and associated files)\n"
                    f"in directory: {export_dir}", append=False)
            else:
                self.set_ref_info_text(
                    f"Data exported successfully to:\n"
                    f"- {os.path.basename(csv_file_path)}\n"
                    f"- {os.path.basename(params_file_path)}\n"
                    f"(Shapefile export requires fiona/shapely)\n"
                    f"in directory: {export_dir}", append=False)

        except Exception as e:
            self._show_message("error","Export Error", f"Failed to export data: {e}")

    def _apply_ref_assignments(self, assignments, imported_lines):
        """Set cross_line_data and survey_lines_data from assignment dialog result."""
        self.cross_line_data = []
        self.survey_lines_data = []
        ref_lines = []
        for line_idx, role in assignments.items():
            if role == 'crossline':
                self.cross_line_data = imported_lines[line_idx]
            else:
                ref_lines.append((int(role.split('_')[1]), imported_lines[line_idx]))
        ref_lines.sort(key=lambda x: x[0])
        self.survey_lines_data = [line for _, line in ref_lines]

    def _download_and_load_gmrt_after_ref_import(self):
        """Compute extent from reference + crossline points (with buffer), then use GMRT mixin to download and load."""
        all_points = []
        for line in self.survey_lines_data:
            all_points.extend(line)
        if self.cross_line_data:
            all_points.extend(self.cross_line_data)
        if not all_points:
            self._show_message("warning", "GMRT Download", "No reference line points to compute extent.")
            return
        west, east, south, north = self._gmrt_download_extent_from_points(all_points, prefix="ref")
        split_topo_depths = self._gmrt_split_topo_depths_for_prefix("ref")
        self._download_gmrt_and_load(
            west, east, south, north,
            resolution=self._gmrt_import_resolution_meters("ref"),
            layer="topo",
            default_filename_prefix="GMRT_Bathy",
            log_func=lambda msg, append=True: self.set_ref_info_text(msg, append=append),
            default_directory=getattr(self, "last_ref_import_dir", None),
            split_topo_depths=split_topo_depths,
            gmrt_button=self._active_import_button(),
        )

    def _compute_crossline_lead_from_import(self):
        """Compute symmetric Crossline Lead-in/out (m) from imported ref lines and crossline.
        Intersects crossline with first and last reference lines, then uses min of the two
        end-distances so the regenerated crossline does not extend past the import.
        Returns the value in meters, or None if not computable."""
        if not pyproj or not LineString:
            return None
        if len(self.survey_lines_data) < 2 or not self.cross_line_data or len(self.cross_line_data) != 2:
            return None
        try:
            geod = pyproj.Geod(ellps="WGS84")
            all_pts = []
            for line in self.survey_lines_data:
                all_pts.extend(line)
            all_pts.extend(self.cross_line_data)
            if hasattr(self, "_compute_utm_zone_from_points"):
                zone, hem = self._compute_utm_zone_from_points(all_pts)
            else:
                lats = [p[0] for p in all_pts]
                lons = [p[1] for p in all_pts]
                zone = max(1, min(60, int((sum(lons) / len(lons) + 180) / 6) + 1))
                hem = "North" if (sum(lats) / len(lats)) >= 0 else "South"
            utm_crs = f"EPSG:326{zone:02d}" if hem == "North" else f"EPSG:327{zone:02d}"
            to_utm = pyproj.Transformer.from_crs("EPSG:4326", utm_crs, always_xy=True)
            from_utm = pyproj.Transformer.from_crs(utm_crs, "EPSG:4326", always_xy=True)

            def to_utm_xy(lat, lon):
                e, n = to_utm.transform(lon, lat)
                return (e, n)

            def from_utm_to_lonlat(e, n):
                lon, lat = from_utm.transform(e, n)
                return (lat, lon)

            cross_a, cross_b = self.cross_line_data[0], self.cross_line_data[1]
            cross_utm = LineString([to_utm_xy(cross_a[0], cross_a[1]), to_utm_xy(cross_b[0], cross_b[1])])
            first_line = self.survey_lines_data[0]
            first_utm = LineString([to_utm_xy(first_line[0][0], first_line[0][1]), to_utm_xy(first_line[1][0], first_line[1][1])])
            last_line = self.survey_lines_data[-1]
            last_utm = LineString([to_utm_xy(last_line[0][0], last_line[0][1]), to_utm_xy(last_line[1][0], last_line[1][1])])

            inter_first = cross_utm.intersection(first_utm)
            inter_last = cross_utm.intersection(last_utm)
            if inter_first.is_empty or inter_last.is_empty:
                return None

            def one_point(geom):
                if geom.geom_type == "Point":
                    return (geom.x, geom.y)
                if geom.geom_type in ("MultiPoint", "LineString") and len(geom.coords) > 0:
                    return (geom.coords[0][0], geom.coords[0][1])
                return None

            pt_first_utm = one_point(inter_first)
            pt_last_utm = one_point(inter_last)
            if pt_first_utm is None or pt_last_utm is None:
                return None

            pt_first = from_utm_to_lonlat(pt_first_utm[0], pt_first_utm[1])
            pt_last = from_utm_to_lonlat(pt_last_utm[0], pt_last_utm[1])

            _, _, d_first_a = geod.inv(pt_first[1], pt_first[0], cross_a[1], cross_a[0])
            _, _, d_first_b = geod.inv(pt_first[1], pt_first[0], cross_b[1], cross_b[0])
            lead_in = min(d_first_a, d_first_b)

            _, _, d_last_a = geod.inv(pt_last[1], pt_last[0], cross_a[1], cross_a[0])
            _, _, d_last_b = geod.inv(pt_last[1], pt_last[0], cross_b[1], cross_b[0])
            lead_out = min(d_last_a, d_last_b)

            return min(lead_in, lead_out)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return None

    def _reference_role_from_name(self, line_name):
        """Infer role from line/track name for GPX imports."""
        normalized = re.sub(r'[^a-z0-9]+', '', (line_name or '').lower())
        if not normalized:
            return None
        if normalized.startswith("cross"):
            return "crossline"
        m = re.search(r'(?:reference|line|l)(\d+)', normalized)
        if m:
            try:
                n = int(m.group(1))
            except (TypeError, ValueError):
                return None
            if n > 0:
                return f"ref_{n}"
        return None

    def _parse_gpx_segments_for_reference(self, file_path):
        """Parse GPX tracks/routes into 2-point line segments for accuracy import.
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
        used_ref_nums = set()
        crossline_assigned = False
        for idx, (line_name, _line) in enumerate(named_lines):
            role = self._reference_role_from_name(line_name)
            if not role:
                continue
            if role == "crossline":
                if not crossline_assigned:
                    suggested[idx] = role
                    crossline_assigned = True
            elif role.startswith("ref_"):
                try:
                    ref_num = int(role.split("_", 1)[1])
                except (TypeError, ValueError):
                    continue
                if ref_num > 0 and ref_num not in used_ref_nums:
                    suggested[idx] = role
                    used_ref_nums.add(ref_num)
        return imported_lines, suggested

    def _ref_import_post_import(self, file_path):
        """Shared post-import: validate, load params, populate fields, plot, message."""
        if not self.survey_lines_data and not self.cross_line_data:
            self._show_message("warning", "Import Warning", "No valid survey lines found in the selected file.")
            return
        # Set Crossline Lead-in/out from imported geometry (symmetric) so regenerated crossline matches import
        bisect_lead = self._compute_crossline_lead_from_import()
        if bisect_lead is not None and hasattr(self, "bisect_lead_entry"):
            self.bisect_lead_entry.blockSignals(True)
            self.bisect_lead_entry.setText(f"{bisect_lead:.1f}")
            self.bisect_lead_entry.blockSignals(False)
        base_name = os.path.splitext(os.path.basename(file_path))[0]
        dir_name = os.path.dirname(file_path)
        # Export writes metadata as "<export_name>_params.json", but users may import "<export_name>_DDD.csv" / "_DMM.csv".
        # Try stripping common suffixes so we can still find the sidecar metadata.
        base_name_candidates = [base_name]
        for suffix in ("_DDD", "_DMM", "_DMS", "_DD", "_DM"):
            if base_name.endswith(suffix):
                base_name_candidates.append(base_name[: -len(suffix)])
        params = None
        imported_params_geotiff_path = None
        imported_params_topography_path = None
        imported_params_shapefile_paths = None
        for candidate in base_name_candidates:
            metadata_path = os.path.join(dir_name, f"{candidate}_params.json")
            if not os.path.exists(metadata_path):
                continue
            try:
                with open(metadata_path, "r", encoding="utf-8") as f:
                    params = json.load(f)
                if isinstance(params, dict):
                    imported_params_geotiff_path = params.get("geotiff_path")
                    if imported_params_geotiff_path and hasattr(self, "_resolve_import_sidecar_path"):
                        imported_params_geotiff_path = self._resolve_import_sidecar_path(
                            imported_params_geotiff_path, dir_name
                        )
                    imported_params_topography_path = params.get("topography_geotiff_path")
                    imported_params_shapefile_paths = params.get("visualization_shapefile_paths")
                break
            except Exception as e:
                print(f"Warning: Could not load metadata file: {e}")
                params = None
        try:
            if params:
                if params.get('central_lat') is not None:
                    self.central_lat_entry.clear()
                    self.central_lat_entry.setText(str(params['central_lat']))
                    if hasattr(self, 'pick_center_btn'):
                        self.pick_center_btn.setStyleSheet("")
                if params.get('central_lon') is not None:
                    self.central_lon_entry.clear()
                    self.central_lon_entry.setText(str(params['central_lon']))
                if params.get('line_length') is not None:
                    self.line_length_entry.setText(str(params['line_length']))
                if params.get('heading') is not None:
                    self.heading_entry.setText(str(params['heading']))
                if params.get('dist_between_lines') is not None:
                    self.dist_between_lines_entry.setText(str(params['dist_between_lines']))
                if params.get('num_lines') is not None:
                    self.num_lines_entry.setText(str(params['num_lines']))
                if params.get('bisect_lead') is not None:
                    self.bisect_lead_entry.setText(str(params['bisect_lead']))
                if params.get('main_line_lead_in_m') is not None and hasattr(self, 'main_line_lead_in_entry'):
                    self.main_line_lead_in_entry.setText(str(params['main_line_lead_in_m']))
                if params.get('survey_speed') is not None:
                    self.survey_speed_entry.setText(str(params['survey_speed']))
                if params.get('crossline_passes') is not None:
                    self.crossline_passes_entry.setText(str(params['crossline_passes']))
                if params.get('export_name'):
                    self.export_name_entry.clear()
                    self.export_name_entry.setText(params['export_name'])
                if params.get('offset_direction') and hasattr(self, 'offset_direction_combo'):
                    idx = self.offset_direction_combo.findText(params['offset_direction'])
                    if idx >= 0:
                        self.offset_direction_combo.setCurrentIndex(idx)
                    self.offset_direction_var = params['offset_direction']
                if params.get('line_length_multiplier') is not None and hasattr(self, '_update_multiplier_label_len'):
                    self.line_length_multiplier = float(params['line_length_multiplier'])
                    self._update_multiplier_label_len(self.line_length_multiplier)
                if params.get('dist_between_lines_multiplier') is not None and hasattr(self, '_update_multiplier_label_dist'):
                    self.dist_between_lines_multiplier = float(params['dist_between_lines_multiplier'])
                    self._update_multiplier_label_dist(self.dist_between_lines_multiplier)
                if params.get('geotiff_nan_value') is not None and hasattr(self, '_set_geotiff_nan_cutoff'):
                    self._set_geotiff_nan_cutoff(params.get('geotiff_nan_value'), update_entry=True)
                if 'show_contours_var' in params:
                    self.show_contours_var = bool(params.get('show_contours_var'))
                    if hasattr(self, 'show_contours_checkbox'):
                        self.show_contours_checkbox.blockSignals(True)
                        self.show_contours_checkbox.setChecked(self.show_contours_var)
                        self.show_contours_checkbox.blockSignals(False)
                if params.get('contour_interval_m') is not None and hasattr(self, 'contour_interval_entry'):
                    try:
                        self.contour_interval_entry.setText(f"{float(params.get('contour_interval_m')):g}")
                    except Exception:
                        logger.debug("Error ignored", exc_info=True)
                try:
                    depth_val = params.get('central_point_depth_m')
                    if depth_val is not None:
                        self._depth_at_picked_point = float(depth_val)
                        if hasattr(self, 'central_pt_depth_value_label'):
                            self.central_pt_depth_value_label.setText(f"{self._depth_at_picked_point:.1f}")
                    else:
                        self._depth_at_picked_point = None
                        if hasattr(self, 'central_pt_depth_value_label'):
                            self.central_pt_depth_value_label.setText("-")
                except Exception:
                    self._depth_at_picked_point = None
                    if hasattr(self, 'central_pt_depth_value_label'):
                        self.central_pt_depth_value_label.setText("-")
                self._apply_geotiff_viz_params_from_params(params)
            else:
                if pyproj is not None:
                    geod = pyproj.Geod(ellps="WGS84")
                    all_points = []
                    for line in self.survey_lines_data:
                        all_points.extend(line)
                    if self.cross_line_data:
                        all_points.extend(self.cross_line_data)
                    if all_points:
                        all_lats = [p[0] for p in all_points]
                        all_lons = [p[1] for p in all_points]
                        central_lat = (min(all_lats) + max(all_lats)) / 2.0
                        central_lon = (min(all_lons) + max(all_lons)) / 2.0
                        self.central_lat_entry.clear()
                        self.central_lat_entry.setText(f"{central_lat:.6f}")
                        if hasattr(self, 'pick_center_btn'):
                            self.pick_center_btn.setStyleSheet("")
                        self.central_lon_entry.clear()
                        self.central_lon_entry.setText(f"{central_lon:.6f}")
                    if len(self.survey_lines_data) > 0:
                        first_line = self.survey_lines_data[0]
                        try:
                            lat1, lon1 = first_line[0]
                            lat2, lon2 = first_line[1]
                            fwd_az, back_az, dist = geod.inv(lon1, lat1, lon2, lat2)
                            heading = fwd_az % 360
                            self.heading_entry.clear()
                            self.heading_entry.setText(f"{heading:.1f}")
                            self.line_length_entry.clear()
                            self.line_length_entry.setText(f"{dist:.1f}")
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                    if self.survey_lines_data:
                        self.num_lines_entry.clear()
                        self.num_lines_entry.setText(str(len(self.survey_lines_data)))
                    if len(self.survey_lines_data) > 1:
                        try:
                            line1_mid = ((self.survey_lines_data[0][0][0] + self.survey_lines_data[0][1][0]) / 2,
                                       (self.survey_lines_data[0][0][1] + self.survey_lines_data[0][1][1]) / 2)
                            line2_mid = ((self.survey_lines_data[1][0][0] + self.survey_lines_data[1][1][0]) / 2,
                                       (self.survey_lines_data[1][0][1] + self.survey_lines_data[1][1][1]) / 2)
                            _, _, dist = geod.inv(line1_mid[1], line1_mid[0], line2_mid[1], line2_mid[0])
                            self.dist_between_lines_entry.clear()
                            self.dist_between_lines_entry.setText(f"{dist:.1f}")
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                    # Line Length and Separation multipliers from GeoTIFF depth at centroid (no metadata)
                    if (getattr(self, "geotiff_data_array", None) is not None
                            and hasattr(self, "_get_depth_at_point")
                            and len(self.survey_lines_data) >= 1):
                        try:
                            central_lat = float(self.central_lat_entry.text())
                            central_lon = float(self.central_lon_entry.text())
                            depth_val = self._get_depth_at_point(central_lat, central_lon)
                            depth_m = abs(float(depth_val)) if depth_val is not None and not (isinstance(depth_val, float) and np.isnan(depth_val)) else 0.0
                            if depth_m > 0:
                                line_length_m = float(self.line_length_entry.text())
                                len_mult = line_length_m / depth_m
                                len_mult = max(0.001, len_mult)
                                self.line_length_multiplier = len_mult
                                if hasattr(self, "multiplier_slider_len"):
                                    self.multiplier_slider_len.blockSignals(True)
                                    self.multiplier_slider_len.setValue(int(round(len_mult * 10)))
                                    self.multiplier_slider_len.blockSignals(False)
                                if hasattr(self, "_update_multiplier_label_len"):
                                    self._update_multiplier_label_len(len_mult)
                            if depth_m > 0 and len(self.survey_lines_data) > 1:
                                dist_between_m = float(self.dist_between_lines_entry.text())
                                dist_mult = dist_between_m / depth_m
                                dist_mult = max(0.001, dist_mult)
                                self.dist_between_lines_multiplier = dist_mult
                                if hasattr(self, "multiplier_slider_dist"):
                                    self.multiplier_slider_dist.blockSignals(True)
                                    self.multiplier_slider_dist.setValue(int(round(dist_mult * 10)))
                                    self.multiplier_slider_dist.blockSignals(False)
                                if hasattr(self, "_update_multiplier_label_dist"):
                                    self._update_multiplier_label_dist(dist_mult)
                        except (ValueError, TypeError, ZeroDivisionError):
                            pass
                    # No params sidecar: clear prior Central Pt Depth until sampled from a grid.
                    self._depth_at_picked_point = None
                    if hasattr(self, "central_pt_depth_value_label"):
                        self.central_pt_depth_value_label.setText("-")
                if not self.export_name_entry.text().strip():
                    self.export_name_entry.clear()
                    self.export_name_entry.setText(base_name)
        except Exception as e:
            print(f"Warning: Error populating parameter fields: {e}")
        if imported_params_geotiff_path and hasattr(self, '_load_geotiff_from_path'):
            if os.path.exists(imported_params_geotiff_path):
                self._load_geotiff_from_path(
                    imported_params_geotiff_path,
                    auto_zoom_to_geotiff=not (self.survey_lines_data or self.cross_line_data),
                )
            else:
                self.set_ref_info_text(f"Saved GeoTIFF not found: {imported_params_geotiff_path}. Continuing without GeoTIFF.", append=True)
        if hasattr(self, "_maybe_load_topography_geotiff"):
            self._maybe_load_topography_geotiff(imported_params_topography_path, dir_name)
        # Migrate legacy auto-generated export names to acc_depth<m>m_cross<deg>deg.
        # Done after the GeoTIFF load so the depth
        # can be sampled from the grid for older surveys whose *_params.json
        # did not store ``central_point_depth_m``.
        self._regenerate_auto_accuracy_export_name()
        if hasattr(self, "_deferred_sync_all_bound_params"):
            self._deferred_sync_all_bound_params()
        if imported_params_shapefile_paths is not None and hasattr(self, '_load_visualization_shapefile_paths'):
            shapefile_load_result = self._load_visualization_shapefile_paths(
                imported_params_shapefile_paths,
                replace_existing=True,
                redraw=False,
            )
            missing_paths = shapefile_load_result.get('missing_paths', [])
            failed_paths = shapefile_load_result.get('failed_paths', [])
            if missing_paths:
                self.set_ref_info_text(
                    "Saved shapefile(s) not found:\n" + "\n".join([f"- {p}" for p in missing_paths]),
                    append=True,
                )
            if failed_paths:
                fail_lines = [f"- {p}: {err}" for p, err in failed_paths]
                self.set_ref_info_text("Saved shapefile(s) failed to load:\n" + "\n".join(fail_lines), append=True)
        if self.survey_lines_data:
            try:
                self.accuracy_central_point_coords = (
                    float(self.central_lat_entry.text()),
                    float(self.central_lon_entry.text()),
                )
            except (ValueError, TypeError, AttributeError):
                self.accuracy_central_point_coords = (None, None)
        else:
            self.accuracy_central_point_coords = (None, None)
        self._plot_survey_plan(preserve_view_limits=True)
        if (self.survey_lines_data or self.cross_line_data) and hasattr(self, "_zoom_to_plan"):
            self._zoom_to_plan()
        imported_items = []
        if self.survey_lines_data:
            imported_items.append(f"{len(self.survey_lines_data)} survey line(s)")
        if self.cross_line_data:
            imported_items.append("crossline")
        if imported_items:
            msg = f"Successfully imported: {', '.join(imported_items)}"
            if params:
                msg += " (parameters loaded from metadata)"
            else:
                msg += " (parameters calculated from lines)"
            self.set_ref_info_text(msg)
            self._maybe_prompt_gmrt_download_after_import(
                geotiff_path=imported_params_geotiff_path,
                download_callback=self._download_and_load_gmrt_after_ref_import,
            )
        else:
            self._show_message("warning", "Import Warning", "No valid survey lines found in the selected file.")

    def _import_survey_files(self):
        """Import reference planning survey lines from CSV, GeoJSON, GPX, or DDD/DMS/DMM/LNW text files."""
        # If a GMRT download kicked off by a previous import is still in flight,
        # the import button is showing "Downloading GMRT" -- a click means "cancel".
        if hasattr(self, "_gmrt_is_downloading") and self._gmrt_is_downloading():
            self._gmrt_cancel_active_download()
            return
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "Select Survey File to Import",
            self.last_ref_import_dir,
            "Known Survey Files (*_DMS.txt *_DMM.txt *_DDD.txt *_DDD.csv *_DMM.csv *_DMS.csv *.csv *.geojson *.json *.gpx *.lnw *.shp *.gpkg);;"
            "GPX files (*.gpx);;"
            "Hypack LNW files (*.lnw);;Shapefile (*.shp);;GeoPackage (*.gpkg);;Degrees Minutes Seconds (*_DMS.txt);;Degrees Decimal Minutes (*_DMM.txt);;"
            "Decimal Degrees (*_DDD.txt);;Decimal Degree CSV (*_DDD.csv);;DMM CSV (*_DMM.csv);;DMS CSV (*_DMS.csv);;CSV (*.csv);;GeoJSON (*.geojson);;JSON (*.json)"
        )
        if not file_path:
            return
        import_dir = os.path.dirname(file_path)
        if import_dir and os.path.isdir(import_dir):
            self.last_ref_import_dir = import_dir
            self._save_last_ref_import_dir()

        try:
            self.survey_lines_data = []
            self.cross_line_data = []
            file_ext = os.path.splitext(file_path)[1].lower()
            file_basename = os.path.basename(file_path)
            file_processed = False
            imported_geojson_survey_speed = None
            imported_geojson_geotiff_path = None
            imported_geojson_nan_cutoff = None
            imported_geojson_topography_path = None
            imported_params_geotiff_path = None
            imported_params_topography_path = None

            # DDD / DMS / DMM / LNW: use calibration parsers + reference assignment dialog
            if file_ext == '.lnw':
                if UTMZoneDialog is None:
                    self._show_message("error", "Import Error", "UTM zone dialog not available.")
                    return
                utm_dialog = UTMZoneDialog.for_file(self, file_path)
                if utm_dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                utm_zone, hemisphere = utm_dialog.get_utm_info()
                imported_lines = self._parse_lnw_file(file_path, utm_zone, hemisphere)
                if imported_lines is None:
                    return
                dialog = ReferenceLineAssignmentDialog(self, imported_lines)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                self._apply_ref_assignments(dialog.get_assignments(), imported_lines)
                file_processed = True

            if not file_processed and file_basename.lower().endswith('_dms.txt'):
                imported_lines = self._parse_dms_txt_file(file_path)
                if imported_lines is None:
                    return
                dialog = ReferenceLineAssignmentDialog(self, imported_lines)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                self._apply_ref_assignments(dialog.get_assignments(), imported_lines)
                file_processed = True

            if not file_processed and file_basename.lower().endswith('_dmm.txt'):
                imported_lines = self._parse_dmm_txt_file(file_path)
                if imported_lines is None:
                    return
                dialog = ReferenceLineAssignmentDialog(self, imported_lines)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                self._apply_ref_assignments(dialog.get_assignments(), imported_lines)
                file_processed = True

            if not file_processed and file_basename.lower().endswith('_ddd.txt'):
                imported_lines = self._parse_ddd_txt_file(file_path)
                if imported_lines is None:
                    return
                dialog = ReferenceLineAssignmentDialog(self, imported_lines)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                self._apply_ref_assignments(dialog.get_assignments(), imported_lines)
                file_processed = True

            if not file_processed and file_ext == '.gpx':
                imported_lines, suggested = self._parse_gpx_segments_for_reference(file_path)
                if imported_lines is None:
                    return
                if not imported_lines:
                    self._show_message("warning", "Import Warning", "No valid GPX track/route segments found.")
                    return
                dialog = ReferenceLineAssignmentDialog(self, imported_lines)
                if suggested:
                    for line_idx, role in suggested.items():
                        if role == "crossline":
                            dialog.comboboxes[line_idx].setCurrentIndex(1)
                        elif role.startswith("ref_"):
                            try:
                                ref_num = int(role.split("_", 1)[1])
                            except (TypeError, ValueError):
                                continue
                            idx = ref_num + 1  # 2=Accuracy Line 1
                            if 2 <= idx < dialog.comboboxes[line_idx].count():
                                dialog.comboboxes[line_idx].setCurrentIndex(idx)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                self._apply_ref_assignments(dialog.get_assignments(), imported_lines)
                file_processed = True

            if not file_processed and file_ext in ('.shp', '.gpkg'):
                imported_lines = self._parse_vector_file_as_line_list(file_path)
                if imported_lines is None:
                    return
                dialog = ReferenceLineAssignmentDialog(self, imported_lines)
                if dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                self._apply_ref_assignments(dialog.get_assignments(), imported_lines)
                file_processed = True

            if file_processed:
                # Run same post-import logic as CSV/GeoJSON path
                self._ref_import_post_import(file_path)
                return

            if file_ext == '.csv':
                # Import from CSV
                with open(file_path, 'r', encoding='utf-8') as csvfile:
                    csv_reader = csv.DictReader(csvfile)

                    # Dictionary to collect points for each line
                    lines_data = {}
                    crossline_points = {}

                    for row in csv_reader:
                        try:
                            line_num = int(row.get('Line Number', -1))
                            point_label = row.get('Point Label', '').strip()
                            lat, lon = lat_lon_decimal_from_survey_csv_row(row)
                        except (ValueError, TypeError):
                            continue

                        # Handle crossline (line_num == 0)
                        if line_num == 0:
                            if point_label == 'CLS':
                                crossline_points['start'] = (lat, lon)
                            elif point_label == 'CLE':
                                crossline_points['end'] = (lat, lon)
                        else:
                            # Main survey line
                            if line_num not in lines_data:
                                lines_data[line_num] = {}
                            lines_data[line_num][point_label] = (lat, lon)

                    # Process main survey lines
                    for line_num in sorted(lines_data.keys()):
                        points = lines_data[line_num]
                        # Look for L{n}S and L{n}E labels
                        start_label = f'L{line_num}S'
                        end_label = f'L{line_num}E'
                        if start_label in points and end_label in points:
                            self.survey_lines_data.append([points[start_label], points[end_label]])

                    # Process crossline
                    if 'start' in crossline_points and 'end' in crossline_points:
                        self.cross_line_data = [crossline_points['start'], crossline_points['end']]

            elif file_ext in ['.geojson', '.json']:
                # Import from GeoJSON
                with open(file_path, 'r', encoding='utf-8') as f:
                    geojson_data = json.load(f)

                # Ensure geojson_data is a dictionary
                if not isinstance(geojson_data, dict):
                    self._show_message("error","Import Error", "Invalid GeoJSON format: root must be an object")
                    return

                # Handle FeatureCollection
                if geojson_data.get('type') == 'FeatureCollection':
                    features = geojson_data.get('features', [])
                    if not isinstance(features, list):
                        features = []
                    collection_props = geojson_data.get('properties') or {}
                    imported_geojson_geotiff_path = collection_props.get('geotiff_path')
                    imported_geojson_nan_cutoff = collection_props.get('geotiff_nan_value')
                    imported_geojson_topography_path = collection_props.get('topography_geotiff_path')
                    if hasattr(self, "_apply_layer_visibility_from_document"):
                        self._apply_layer_visibility_from_document(collection_props, overview=False)
                elif geojson_data.get('type') == 'Feature':
                    features = [geojson_data]
                else:
                    features = []

                # Sort features by line_num to maintain order
                features_with_num = []
                for feature in features:
                    if not isinstance(feature, dict) or feature.get('type') != 'Feature':
                        continue
                    geometry = feature.get('geometry', {})
                    if not isinstance(geometry, dict) or geometry.get('type') != 'LineString':
                        continue
                    properties = feature.get('properties', {})
                    if not isinstance(properties, dict):
                        properties = {}
                    if imported_geojson_geotiff_path is None:
                        imported_geojson_geotiff_path = properties.get('geotiff_path')
                    if imported_geojson_topography_path is None:
                        imported_geojson_topography_path = properties.get('topography_geotiff_path')
                    if imported_geojson_nan_cutoff is None:
                        imported_geojson_nan_cutoff = properties.get('geotiff_nan_value')
                    line_num = properties.get('line_num', 0)
                    features_with_num.append((line_num, feature))

                # Sort by line_num
                features_with_num.sort(key=lambda x: x[0])

                for line_num, feature in features_with_num:
                    if not isinstance(feature, dict):
                        continue
                    geometry = feature.get('geometry', {})
                    if not isinstance(geometry, dict):
                        continue
                    coordinates = geometry.get('coordinates', [])
                    if not isinstance(coordinates, list) or len(coordinates) < 2:
                        continue

                    props = feature.get('properties', {}) or {}
                    if imported_geojson_survey_speed is None:
                        for _key in ('survey_speed', 'speed_knots', 'surveySpeed', 'speedKnots'):
                            val = props.get(_key)
                            if val is not None:
                                try:
                                    imported_geojson_survey_speed = float(val)
                                    break
                                except (TypeError, ValueError):
                                    pass

                    # GeoJSON uses [lon, lat] format, we need [lat, lon]
                    point1 = (coordinates[0][1], coordinates[0][0])
                    point2 = (coordinates[-1][1], coordinates[-1][0])

                    if line_num == 0:
                        # Crossline
                        self.cross_line_data = [point1, point2]
                    else:
                        # Main survey line
                        self.survey_lines_data.append([point1, point2])

            else:
                self._show_message("error","Import Error", f"Unsupported file format: {file_ext}")
                return

            if not self.survey_lines_data and not self.cross_line_data:
                self._show_message("warning","Import Warning", "No valid survey lines found in the selected file.")
                return

            # Try to load parameters metadata JSON file
            base_name = os.path.splitext(os.path.basename(file_path))[0]
            dir_name = os.path.dirname(file_path)
            metadata_path = os.path.join(dir_name, f"{base_name}_params.json")
            params = None
            imported_params_shapefile_paths = None

            if os.path.exists(metadata_path):
                try:
                    with open(metadata_path, 'r', encoding='utf-8') as f:
                        params = json.load(f)
                    if isinstance(params, dict):
                        imported_params_geotiff_path = params.get('geotiff_path')
                        if imported_params_geotiff_path and hasattr(self, "_resolve_import_sidecar_path"):
                            imported_params_geotiff_path = self._resolve_import_sidecar_path(
                                imported_params_geotiff_path, dir_name
                            )
                        imported_params_topography_path = params.get('topography_geotiff_path')
                        imported_params_shapefile_paths = params.get('visualization_shapefile_paths')
                except Exception as e:
                    print(f"Warning: Could not load metadata file: {e}")

            # Populate parameter fields from metadata or calculate from lines
            try:
                if params:
                    # Use metadata if available
                    if params.get('central_lat') is not None:
                        self.central_lat_entry.clear()
                        self.central_lat_entry.setText(str(params['central_lat']))
                        if hasattr(self, 'pick_center_btn'):
                            self.pick_center_btn.setStyleSheet("")

                    if params.get('central_lon') is not None:
                        self.central_lon_entry.clear()
                        self.central_lon_entry.setText(str(params['central_lon']))

                    if params.get('line_length') is not None:
                        self.line_length_entry.setText(str(params['line_length']))

                    if params.get('heading') is not None:
                        self.heading_entry.setText(str(params['heading']))

                    if params.get('dist_between_lines') is not None:
                        self.dist_between_lines_entry.setText(str(params['dist_between_lines']))

                    if params.get('num_lines') is not None:
                        self.num_lines_entry.setText(str(params['num_lines']))

                    if params.get('bisect_lead') is not None:
                        self.bisect_lead_entry.setText(str(params['bisect_lead']))

                    if params.get('main_line_lead_in_m') is not None and hasattr(self, 'main_line_lead_in_entry'):
                        self.main_line_lead_in_entry.setText(str(params['main_line_lead_in_m']))

                    if params.get('survey_speed') is not None:
                        self.survey_speed_entry.setText(str(params['survey_speed']))

                    if params.get('crossline_passes') is not None:
                        self.crossline_passes_entry.setText(str(params['crossline_passes']))
                    if params.get('geotiff_nan_value') is not None and hasattr(self, '_set_geotiff_nan_cutoff'):
                        self._set_geotiff_nan_cutoff(params.get('geotiff_nan_value'), update_entry=True)
                    if 'show_contours_var' in params:
                        self.show_contours_var = bool(params.get('show_contours_var'))
                        if hasattr(self, 'show_contours_checkbox'):
                            self.show_contours_checkbox.blockSignals(True)
                            self.show_contours_checkbox.setChecked(self.show_contours_var)
                            self.show_contours_checkbox.blockSignals(False)
                    if params.get('contour_interval_m') is not None and hasattr(self, 'contour_interval_entry'):
                        try:
                            self.contour_interval_entry.setText(f"{float(params.get('contour_interval_m')):g}")
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)

                    if params.get('export_name'):
                        self.export_name_entry.clear()
                        self.export_name_entry.setText(params['export_name'])

                    if params.get('offset_direction'):
                        direction = params['offset_direction']
                        if hasattr(self, 'offset_direction_combo'):
                            idx = self.offset_direction_combo.findText(direction)
                            if idx >= 0:
                                self.offset_direction_combo.setCurrentIndex(idx)
                        self.offset_direction_var = direction

                    if params.get('line_length_multiplier') is not None:
                        self.line_length_multiplier = float(params['line_length_multiplier'])
                        self._update_multiplier_label_len(self.line_length_multiplier)

                    if params.get('dist_between_lines_multiplier') is not None:
                        self.dist_between_lines_multiplier = float(params['dist_between_lines_multiplier'])
                        self._update_multiplier_label_dist(self.dist_between_lines_multiplier)
                    try:
                        depth_val = params.get('central_point_depth_m')
                        if depth_val is not None:
                            self._depth_at_picked_point = float(depth_val)
                            if hasattr(self, 'central_pt_depth_value_label'):
                                self.central_pt_depth_value_label.setText(f"{self._depth_at_picked_point:.1f}")
                        else:
                            self._depth_at_picked_point = None
                            if hasattr(self, 'central_pt_depth_value_label'):
                                self.central_pt_depth_value_label.setText("-")
                    except Exception:
                        self._depth_at_picked_point = None
                        if hasattr(self, 'central_pt_depth_value_label'):
                            self.central_pt_depth_value_label.setText("-")
                    self._apply_geotiff_viz_params_from_params(params)
                else:
                    # Calculate parameters from imported lines
                    if pyproj is not None:
                        geod = pyproj.Geod(ellps="WGS84")

                        # Calculate central lat/lon from all points
                        all_points = []
                        for line in self.survey_lines_data:
                            all_points.extend(line)
                        if self.cross_line_data:
                            all_points.extend(self.cross_line_data)

                        if all_points:
                            all_lats = [p[0] for p in all_points]
                            all_lons = [p[1] for p in all_points]
                            central_lat = (min(all_lats) + max(all_lats)) / 2.0
                            central_lon = (min(all_lons) + max(all_lons)) / 2.0

                            self.central_lat_entry.clear()
                            self.central_lat_entry.setText(f"{central_lat:.6f}")
                            if hasattr(self, 'pick_center_btn'):
                                self.pick_center_btn.setStyleSheet("")

                            self.central_lon_entry.clear()
                            self.central_lon_entry.setText(f"{central_lon:.6f}")

                        # Calculate heading from first line
                        if len(self.survey_lines_data) > 0:
                            first_line = self.survey_lines_data[0]
                            try:
                                lat1, lon1 = first_line[0]
                                lat2, lon2 = first_line[1]
                                fwd_az, back_az, dist = geod.inv(lon1, lat1, lon2, lat2)
                                heading = fwd_az % 360

                                self.heading_entry.clear()
                                self.heading_entry.setText(f"{heading:.1f}")

                                line_length = dist
                                self.line_length_entry.clear()
                                self.line_length_entry.setText(f"{line_length:.1f}")
                            except Exception:
                                logger.debug("Error ignored", exc_info=True)

                        # Count number of lines
                        if self.survey_lines_data:
                            self.num_lines_entry.clear()
                            self.num_lines_entry.setText(str(len(self.survey_lines_data)))

                        # Calculate distance between lines (approximate)
                        if len(self.survey_lines_data) > 1:
                            try:
                                line1_mid = ((self.survey_lines_data[0][0][0] + self.survey_lines_data[0][1][0]) / 2,
                                           (self.survey_lines_data[0][0][1] + self.survey_lines_data[0][1][1]) / 2)
                                line2_mid = ((self.survey_lines_data[1][0][0] + self.survey_lines_data[1][1][0]) / 2,
                                           (self.survey_lines_data[1][0][1] + self.survey_lines_data[1][1][1]) / 2)
                                _, _, dist = geod.inv(line1_mid[1], line1_mid[0], line2_mid[1], line2_mid[0])
                                self.dist_between_lines_entry.clear()
                                self.dist_between_lines_entry.setText(f"{dist:.1f}")
                            except Exception:
                                logger.debug("Error ignored", exc_info=True)

                    # No params sidecar: clear prior Central Pt Depth until sampled from a grid.
                    self._depth_at_picked_point = None
                    if hasattr(self, "central_pt_depth_value_label"):
                        self.central_pt_depth_value_label.setText("-")

                    # Update export name if not set
                    if not self.export_name_entry.text().strip():
                        self.export_name_entry.clear()
                        self.export_name_entry.setText(base_name)
            except Exception as e:
                print(f"Warning: Error populating parameter fields: {e}")

            if (not params or not isinstance(params, dict) or params.get('survey_speed') is None) and imported_geojson_survey_speed is not None:
                self.survey_speed_entry.setText(str(imported_geojson_survey_speed))
            if (
                (not params or not isinstance(params, dict) or params.get('geotiff_nan_value') is None)
                and imported_geojson_nan_cutoff is not None
                and hasattr(self, '_set_geotiff_nan_cutoff')
            ):
                self._set_geotiff_nan_cutoff(imported_geojson_nan_cutoff, update_entry=True)
            geotiff_path_to_load = imported_params_geotiff_path or imported_geojson_geotiff_path
            if geotiff_path_to_load and hasattr(self, "_resolve_import_sidecar_path"):
                geotiff_path_to_load = self._resolve_import_sidecar_path(geotiff_path_to_load, dir_name)
            if geotiff_path_to_load and hasattr(self, '_load_geotiff_from_path'):
                if os.path.exists(geotiff_path_to_load):
                    self._load_geotiff_from_path(
                        geotiff_path_to_load,
                        auto_zoom_to_geotiff=not (self.survey_lines_data or self.cross_line_data),
                    )
                else:
                    self.set_ref_info_text(f"Saved GeoTIFF not found: {geotiff_path_to_load}. Continuing without GeoTIFF.", append=True)
            if hasattr(self, "_maybe_load_topography_geotiff"):
                self._maybe_load_topography_geotiff(
                    imported_params_topography_path or imported_geojson_topography_path,
                    dir_name,
                )
            # Migrate legacy auto-generated export names to acc_depth<m>m_cross<deg>deg.
            # Done after the GeoTIFF load so the depth can be sampled from the
            # grid for older surveys whose *_params.json did not store
            # ``central_point_depth_m``.
            self._regenerate_auto_accuracy_export_name()
            if hasattr(self, "_deferred_sync_all_bound_params"):
                self._deferred_sync_all_bound_params()
            if imported_params_shapefile_paths is not None and hasattr(self, '_load_visualization_shapefile_paths'):
                shapefile_load_result = self._load_visualization_shapefile_paths(
                    imported_params_shapefile_paths,
                    replace_existing=True,
                    redraw=False,
                )
                missing_paths = shapefile_load_result.get('missing_paths', [])
                failed_paths = shapefile_load_result.get('failed_paths', [])
                if missing_paths:
                    self.set_ref_info_text(
                        "Saved shapefile(s) not found:\n" + "\n".join([f"- {p}" for p in missing_paths]),
                        append=True,
                    )
                if failed_paths:
                    fail_lines = [f"- {p}: {err}" for p, err in failed_paths]
                    self.set_ref_info_text("Saved shapefile(s) failed to load:\n" + "\n".join(fail_lines), append=True)

            if self.survey_lines_data:
                try:
                    self.accuracy_central_point_coords = (
                        float(self.central_lat_entry.text()),
                        float(self.central_lon_entry.text()),
                    )
                except (ValueError, TypeError, AttributeError):
                    self.accuracy_central_point_coords = (None, None)
            else:
                self.accuracy_central_point_coords = (None, None)

            # Update plot and sync dynamic-resolution/user-view state to the current imported-plan view.
            self._plot_survey_plan(preserve_view_limits=True)
            if (self.survey_lines_data or self.cross_line_data) and hasattr(self, "_zoom_to_plan"):
                self._zoom_to_plan()

            # Show success message
            imported_items = []
            if self.survey_lines_data:
                imported_items.append(f"{len(self.survey_lines_data)} survey line(s)")
            if self.cross_line_data:
                imported_items.append("crossline")

            if imported_items:
                msg = f"Successfully imported: {', '.join(imported_items)}"
                if params:
                    msg += " (parameters loaded from metadata)"
                else:
                    msg += " (parameters calculated from lines)"
                self.set_ref_info_text(msg)
                geotiff_path_to_load = imported_params_geotiff_path or imported_geojson_geotiff_path
                if geotiff_path_to_load and hasattr(self, "_resolve_import_sidecar_path"):
                    geotiff_path_to_load = self._resolve_import_sidecar_path(geotiff_path_to_load, dir_name)
                self._maybe_prompt_gmrt_download_after_import(
                    geotiff_path=geotiff_path_to_load,
                    download_callback=self._download_and_load_gmrt_after_ref_import,
                )
            else:
                self._show_message("warning","Import Warning", "No valid survey lines found in the selected file.")

        except Exception as e:
            self._show_message("error","Import Error", f"Failed to import survey files: {e}")
            import traceback
            traceback.print_exc()

    def set_ref_info_text(self, message, append=False):
        """Add a message to the Activity Log with [Accuracy] prefix. Maintains up to 200 lines of history."""
        if not hasattr(self, 'activity_log_text'):
            return
        prefixed_message = f"[Accuracy] {message}"
        self.activity_log_text.setReadOnly(False)
        if append:
            # Prepend new message (newest at top) - only when explicitly requested
            current_text = self.activity_log_text.toPlainText().rstrip('\n')
            new_text = prefixed_message + "\n" + current_text if current_text else prefixed_message + "\n"
            # Split into lines and limit to 200
            lines = new_text.splitlines()
            if len(lines) > 200:
                lines = lines[:200]
            self.activity_log_text.setPlainText("\n".join(lines) + "\n")
            # Move cursor to top
            cursor = self.activity_log_text.textCursor()
            cursor.movePosition(QTextCursor.MoveOperation.Start)
            self.activity_log_text.setTextCursor(cursor)
        else:
            # Append to end (default behavior - newest at bottom)
            self.activity_log_text.append(prefixed_message)
            # Maintain up to 200 lines by removing oldest from top
            num_lines = self.activity_log_text.document().blockCount()
            if num_lines > 200:
                cursor = self.activity_log_text.textCursor()
                cursor.movePosition(QTextCursor.MoveOperation.Start)
                cursor.movePosition(QTextCursor.MoveOperation.Down, QTextCursor.MoveMode.MoveAnchor, num_lines - 200)
                cursor.movePosition(QTextCursor.MoveOperation.Start, QTextCursor.MoveMode.KeepAnchor)
                cursor.removeSelectedText()
            # Move cursor to end and scroll to show newest message
            cursor = self.activity_log_text.textCursor()
            cursor.movePosition(QTextCursor.MoveOperation.End)
            self.activity_log_text.setTextCursor(cursor)
        self.activity_log_text.ensureCursorVisible()
        self.activity_log_text.setReadOnly(True)

    def _reset_reference_tab(self):
        """Reset Reference tab data and entry fields to defaults."""
        # Clear line data
        self.survey_lines_data = []
        self.cross_line_data = []
        self.central_point_coords = (None, None)
        self.accuracy_central_point_coords = (None, None)

        # Reset entry fields to defaults
        if hasattr(self, 'central_lat_entry'):
            self.central_lat_entry.clear()
        if hasattr(self, 'central_lon_entry'):
            self.central_lon_entry.clear()
        if hasattr(self, 'central_pt_depth_value_label'):
            self.central_pt_depth_value_label.setText("-")
        if hasattr(self, 'line_length_entry'):
            self.line_length_entry.clear()
        if hasattr(self, 'heading_entry'):
            self.heading_entry.setText("0")
        if hasattr(self, 'dist_between_lines_entry'):
            self.dist_between_lines_entry.clear()
        if hasattr(self, 'num_lines_entry'):
            self.num_lines_entry.setText("5")
        if hasattr(self, 'bisect_lead_entry'):
            self.bisect_lead_entry.setText("100")
        if hasattr(self, 'main_line_lead_in_entry'):
            self.main_line_lead_in_entry.setText("0")
        if hasattr(self, 'survey_speed_entry'):
            self.survey_speed_entry.setText("8")
        if hasattr(self, 'crossline_passes_entry'):
            self.crossline_passes_entry.setText("2")
        if hasattr(self, 'export_name_entry'):
            self.export_name_entry.clear()
            if hasattr(self, "_build_accuracy_export_basename"):
                self.export_name_entry.setText(self._build_accuracy_export_basename())
            else:
                self.export_name_entry.setText("acc_depth0m_cross90deg")
        if hasattr(self, 'offset_direction_var'):
            self.offset_direction_var = "North"
            if hasattr(self, 'offset_direction_combo'):
                self.offset_direction_combo.setCurrentIndex(0)
        if hasattr(self, 'line_length_multiplier'):
            if hasattr(self.line_length_multiplier, 'set'):
                self.line_length_multiplier.set(8.0)
            else:
                self.line_length_multiplier = 8.0
            if hasattr(self, 'multiplier_slider_len'):
                self.multiplier_slider_len.setValue(int(8.0 * 10))
            if hasattr(self, 'multiplier_label_len'):
                self.multiplier_label_len.setText("8.0")
            if hasattr(self, 'multiplier_entry_len'):
                self.multiplier_entry_len.setText("8.0")
        if hasattr(self, 'dist_between_lines_multiplier'):
            if hasattr(self.dist_between_lines_multiplier, 'set'):
                self.dist_between_lines_multiplier.set(1.0)
            else:
                self.dist_between_lines_multiplier = 1.0
            if hasattr(self, 'multiplier_slider_dist'):
                self.multiplier_slider_dist.setValue(int(1.0 * 10))
            if hasattr(self, 'multiplier_label_dist'):
                self.multiplier_label_dist.setText("1.0")
            if hasattr(self, 'multiplier_entry_dist'):
                self.multiplier_entry_dist.setText("1.0")

        # Redraw plot (without clearing GeoTIFF)
        self._plot_survey_plan(preserve_view_limits=True)

    def _get_accuracy_main_lead_in_m(self):
        """Lead-in before each accuracy main line. Zero leaves the line unchanged."""
        entry = getattr(self, "main_line_lead_in_entry", None)
        try:
            value = float(entry.text()) if entry is not None and entry.text().strip() else 0.0
        except (TypeError, ValueError):
            value = 0.0
        return max(0.0, value)

    def _accuracy_main_run_points(self, index, line, geod=None):
        """Main-line points in run order, with the lead-in point first when it is set."""
        if index % 2 == 0:
            start, end = line[0], line[1]
        else:
            start, end = line[1], line[0]
        lead_m = self._get_accuracy_main_lead_in_m()
        if lead_m <= 0 or len(line) < 2:
            return [start, end]
        if geod is None:
            if pyproj is None:
                return [start, end]
            geod = pyproj.Geod(ellps="WGS84")
        try:
            azimuth, _back, _distance = geod.inv(start[1], start[0], end[1], end[0])
            lon, lat, _back = geod.fwd(start[1], start[0], (azimuth + 180.0) % 360.0, lead_m)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return [start, end]
        return [(lat, lon), start, end]

    def _calculate_total_survey_time(self):
        """Calculate total survey time including travel between lines and crossline."""
        try:
            geod = pyproj.Geod(ellps="WGS84")
            speed_knots = float(self.survey_speed_entry.text()) if self.survey_speed_entry.text() else 8.0
            speed_m_per_h = speed_knots * 1852
            turn_time_min = float(self.ref_turn_time_entry.text()) if hasattr(self, 'ref_turn_time_entry') and self.ref_turn_time_entry.text() else 5.0

            # Initialize distance calculations
            main_lines_total_distance = 0
            travel_between_lines_total_distance = 0
            travel_to_crossline_distance = 0
            crossline_single_pass_distance = 0
            try:
                requested_crossline_passes = int(self.crossline_passes_entry.text()) if self.crossline_passes_entry.text() else 2
            except (ValueError, AttributeError):
                requested_crossline_passes = 2
            requested_crossline_passes = max(0, requested_crossline_passes)
            include_crossline = bool(self.cross_line_data) and len(self.cross_line_data) >= 2 and requested_crossline_passes > 0

            # Calculate main lines survey time and distance (all main lines)
            main_lines_survey_time_minutes = 0
            lead_in_m = self._get_accuracy_main_lead_in_m()
            for index, line in enumerate(self.survey_lines_data):
                run_points = self._accuracy_main_run_points(index, line, geod)
                line_length = 0.0
                for start, end in zip(run_points, run_points[1:]):
                    _, _, segment = geod.inv(start[1], start[0], end[1], end[0])
                    line_length += segment
                main_lines_total_distance += line_length
                line_time_hours = line_length / speed_m_per_h if speed_m_per_h > 0 else 0
                main_lines_survey_time_minutes += line_time_hours * 60

            # Calculate travel time and distance between main lines (zigzag pattern)
            travel_between_lines_minutes = 0
            travel_between_main_legs = []
            travel_to_crossline_leg = None
            if len(self.survey_lines_data) > 1:
                for i in range(1, len(self.survey_lines_data)):
                    previous = self._accuracy_main_run_points(i - 1, self.survey_lines_data[i - 1], geod)
                    current = self._accuracy_main_run_points(i, self.survey_lines_data[i], geod)
                    end_lat, end_lon = previous[-1]
                    start_lat, start_lon = current[0]

                    _, _, travel_distance = geod.inv(end_lon, end_lat, start_lon, start_lat)
                    travel_between_lines_total_distance += travel_distance
                    travel_time_hours = travel_distance / speed_m_per_h if speed_m_per_h > 0 else 0
                    leg_travel_min = travel_time_hours * 60
                    leg_total_min = leg_travel_min + turn_time_min
                    travel_between_lines_minutes += leg_total_min
                    travel_between_main_legs.append({
                        'from_line': i,
                        'to_line': i + 1,
                        'distance_m': travel_distance,
                        'travel_minutes': leg_travel_min,
                        'total_minutes': leg_total_min,
                    })

            # Calculate travel time and distance from last main line to crossline
            travel_to_crossline_minutes = 0
            if include_crossline and self.survey_lines_data:
                last_line_index = len(self.survey_lines_data) - 1
                last_run = self._accuracy_main_run_points(
                    last_line_index, self.survey_lines_data[last_line_index], geod
                )
                last_end_lat, last_end_lon = last_run[-1]

                crossline_start_lat, crossline_start_lon = self.cross_line_data[0]
                crossline_end_lat, crossline_end_lon = self.cross_line_data[1]

                _, _, dist_to_crossline_start = geod.inv(
                    last_end_lon, last_end_lat, crossline_start_lon, crossline_start_lat
                )
                _, _, dist_to_crossline_end = geod.inv(
                    last_end_lon, last_end_lat, crossline_end_lon, crossline_end_lat
                )

                if dist_to_crossline_start <= dist_to_crossline_end:
                    travel_distance = dist_to_crossline_start
                    crossline_endpoint = 'start'
                else:
                    travel_distance = dist_to_crossline_end
                    crossline_endpoint = 'end'

                travel_to_crossline_distance = travel_distance
                travel_time_hours = travel_distance / speed_m_per_h if speed_m_per_h > 0 else 0
                leg_travel_min = travel_time_hours * 60
                travel_to_crossline_minutes = leg_travel_min + turn_time_min
                travel_to_crossline_leg = {
                    'from_line': last_line_index + 1,
                    'distance_m': travel_distance,
                    'travel_minutes': leg_travel_min,
                    'total_minutes': travel_to_crossline_minutes,
                    'crossline_endpoint': crossline_endpoint,
                }

            # Calculate crossline survey time and distance
            crossline_survey_minutes = 0
            num_passes = requested_crossline_passes if include_crossline else 0
            if include_crossline:
                lat1, lon1 = self.cross_line_data[0]
                lat2, lon2 = self.cross_line_data[1]
                _, _, crossline_length = geod.inv(lon1, lat1, lon2, lat2)
                crossline_single_pass_distance = crossline_length
                crossline_time_hours = crossline_length / speed_m_per_h if speed_m_per_h > 0 else 0
                crossline_survey_minutes = crossline_time_hours * 60

                crossline_survey_minutes *= num_passes
                # Add turn times between crossline passes (num_passes - 1 turns)
                if num_passes > 1:
                    crossline_survey_minutes += turn_time_min * (num_passes - 1)

            # Calculate turn times
            num_turns_between_main_lines = len(self.survey_lines_data) - 1 if len(self.survey_lines_data) > 1 else 0
            num_turns_to_crossline = 1 if (include_crossline and self.survey_lines_data) else 0
            num_turns_between_crossline_passes = (num_passes - 1) if (include_crossline and num_passes > 1) else 0
            total_turn_time_min = turn_time_min * (num_turns_between_main_lines + num_turns_to_crossline + num_turns_between_crossline_passes)

            # Calculate total time and distance
            total_minutes = (main_lines_survey_time_minutes +
                           travel_between_lines_minutes +
                           travel_to_crossline_minutes +
                           crossline_survey_minutes)
            total_hours = total_minutes / 60

            total_distance = (main_lines_total_distance +
                            travel_between_lines_total_distance +
                            travel_to_crossline_distance +
                            (crossline_single_pass_distance * num_passes))

            return {
                'total_minutes': total_minutes,
                'total_hours': total_hours,
                'main_lines_minutes': main_lines_survey_time_minutes,
                'crossline_minutes': crossline_survey_minutes,
                'travel_minutes': travel_between_lines_minutes,
                'travel_to_crossline_minutes': travel_to_crossline_minutes,
                'total_turn_time_min': total_turn_time_min,
                'num_turns_between_main_lines': num_turns_between_main_lines,
                'num_turns_to_crossline': num_turns_to_crossline,
                'num_turns_between_crossline_passes': num_turns_between_crossline_passes,
                'turn_time_per_turn_min': turn_time_min,
                'total_distance_m': total_distance,
                'total_distance_km': total_distance / 1000.0,
                'total_distance_nm': total_distance / 1852.0,
                'main_lines_distance_m': main_lines_total_distance,
                'main_lines_distance_km': main_lines_total_distance / 1000.0,
                'main_lines_distance_nm': main_lines_total_distance / 1852.0,
                'travel_between_lines_distance_m': travel_between_lines_total_distance,
                'travel_between_lines_distance_km': travel_between_lines_total_distance / 1000.0,
                'travel_between_lines_distance_nm': travel_between_lines_total_distance / 1852.0,
                'travel_to_crossline_distance_m': travel_to_crossline_distance,
                'travel_to_crossline_distance_km': travel_to_crossline_distance / 1000.0,
                'travel_to_crossline_distance_nm': travel_to_crossline_distance / 1852.0,
                'crossline_single_pass_distance_m': crossline_single_pass_distance,
                'crossline_single_pass_distance_km': crossline_single_pass_distance / 1000.0,
                'crossline_single_pass_distance_nm': crossline_single_pass_distance / 1852.0,
                'crossline_total_distance_m': crossline_single_pass_distance * num_passes,
                'crossline_total_distance_km': (crossline_single_pass_distance * num_passes) / 1000.0,
                'crossline_total_distance_nm': (crossline_single_pass_distance * num_passes) / 1852.0,
                'num_crossline_passes': num_passes,
                'main_line_lead_in_m': lead_in_m,
                'travel_between_main_legs': travel_between_main_legs,
                'travel_to_crossline_leg': travel_to_crossline_leg,
            }
        except Exception as e:
            print(f"Error calculating total survey time: {e}")
            return {
                'total_minutes': 0,
                'total_hours': 0,
                'main_lines_minutes': 0,
                'crossline_minutes': 0,
                'travel_minutes': 0,
                'travel_to_crossline_minutes': 0,
                'total_turn_time_min': 0,
                'num_turns_between_main_lines': 0,
                'num_turns_to_crossline': 0,
                'num_turns_between_crossline_passes': 0,
                'turn_time_per_turn_min': 5.0,
                'total_distance_m': 0,
                'total_distance_km': 0,
                'total_distance_nm': 0,
                'main_lines_distance_m': 0,
                'main_lines_distance_km': 0,
                'main_lines_distance_nm': 0,
                'travel_between_lines_distance_m': 0,
                'travel_between_lines_distance_km': 0,
                'travel_between_lines_distance_nm': 0,
                'travel_to_crossline_distance_m': 0,
                'travel_to_crossline_distance_km': 0,
                'travel_to_crossline_distance_nm': 0,
                'crossline_single_pass_distance_m': 0,
                'crossline_single_pass_distance_km': 0,
                'crossline_single_pass_distance_nm': 0,
                'crossline_total_distance_m': 0,
                'crossline_total_distance_km': 0,
                'crossline_total_distance_nm': 0,
                'num_crossline_passes': 1,
                'travel_between_main_legs': [],
                'travel_to_crossline_leg': None,
            }

    def _calculate_reference_survey_statistics(self):
        """Calculate comprehensive reference planning survey statistics using the existing calculation function."""
        try:
            stats = self._calculate_total_survey_time()
            if not stats:
                return None

            stats['num_main_lines'] = len(self.survey_lines_data)

            return stats

        except Exception as e:
            print(f"Error calculating reference survey statistics: {e}")
            return None

    def _build_reference_planning_info_text(self, export_name=None, export_date=None):
        """Build the Accuracy Survey Info text used by dialog and exports."""
        stats = self._calculate_reference_survey_statistics()
        if not stats:
            return None

        def _fmt_minutes_and_hours(minutes_val):
            return f"{minutes_val:.1f} min ({minutes_val / 60.0:.2f} hr)"

        def _fmt_distance_m(m_val):
            return f"{m_val:.1f} m ({m_val / 1000.0:.3f} km, {m_val / 1852.0:.3f} nm)"

        include_crossline = stats.get('num_crossline_passes', 0) > 0 and stats.get('crossline_single_pass_distance_m', 0) > 0
        stats_text = "ACCURACY SURVEY INFORMATION\n"
        stats_text += "=" * 50 + "\n\n"
        if export_name is None:
            export_name = self.export_name_entry.text().strip() if hasattr(self, 'export_name_entry') else ""
        if not export_name:
            export_name = "Unnamed"
        if export_date is None:
            export_date = datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')
        stats_text += f"Survey Plan: {export_name}\n"
        stats_text += f"Export Date: {export_date}\n\n"

        # Survey parameters
        try:
            speed_knots = float(self.survey_speed_entry.text()) if self.survey_speed_entry.text() else 8.0
            stats_text += f"Survey Speed: {speed_knots} knots\n"
        except Exception:
            stats_text += "Survey Speed: 8.0 knots (default)\n"
        try:
            turn_time_min = float(self.ref_turn_time_entry.text()) if hasattr(self, 'ref_turn_time_entry') and self.ref_turn_time_entry.text() else 5.0
            stats_text += f"Turn Time (per turn): {_fmt_minutes_and_hours(turn_time_min)}\n\n"
        except Exception:
            turn_time_min = 5.0
            stats_text += f"Turn Time (per turn): {_fmt_minutes_and_hours(turn_time_min)} (default)\n\n"

        # Main survey lines
        stats_text += "MAIN SURVEY LINES\n"
        stats_text += "-" * 20 + "\n"
        stats_text += f"Number of Main Lines: {stats['num_main_lines']}\n"
        lead_in_m = float(stats.get('main_line_lead_in_m') or 0.0)
        stats_text += f"Main Line Lead-In: {lead_in_m:.1f} m\n"

        # Add heading information for the first main line
        if self.survey_lines_data and len(self.survey_lines_data) > 0:
            try:
                if pyproj is not None:
                    geod = pyproj.Geod(ellps="WGS84")
                    first_line = self.survey_lines_data[0]
                    lat1, lon1 = first_line[0]
                    lat2, lon2 = first_line[1]
                    fwd_az, back_az, _ = geod.inv(lon1, lat1, lon2, lat2)

                    heading = fwd_az % 360
                    reciprocal_heading = back_az % 360

                    stats_text += f"Heading: {heading:.1f}°\n"
                    stats_text += f"Reciprocal Heading: {reciprocal_heading:.1f}°\n"
                else:
                    stats_text += f"Heading: pyproj not available\n"
            except Exception:
                stats_text += f"Heading: Unable to calculate\n"

        if stats['num_main_lines'] > 0:
            single_line_length_m = stats['main_lines_distance_m'] / stats['num_main_lines']
            single_line_length_km = single_line_length_m / 1000
            single_line_length_nm = single_line_length_m / 1852
            length_label = "Length of Main Line (incl. lead-in)" if lead_in_m > 0 else "Length of Main Line"
            stats_text += f"{length_label}: {single_line_length_m:.1f} m ({single_line_length_km:.3f} km, {single_line_length_nm:.3f} nm)\n"
        stats_text += f"Total Distance: {stats['main_lines_distance_m']:.1f} m ({stats['main_lines_distance_km']:.3f} km, {stats['main_lines_distance_nm']:.3f} nm)\n"
        stats_text += f"Survey Time: {_fmt_minutes_and_hours(stats['main_lines_minutes'])}\n\n"

        # Travel between lines (per-leg detail + totals)
        travel_main_legs = stats.get('travel_between_main_legs') or []
        travel_to_crossline_leg = stats.get('travel_to_crossline_leg')
        has_travel_section = bool(travel_main_legs) or travel_to_crossline_leg is not None
        if has_travel_section:
            stats_text += "TRAVEL BETWEEN LINES\n"
            stats_text += "-" * 25 + "\n"
            for leg in travel_main_legs:
                from_n = leg['from_line']
                to_n = leg['to_line']
                stats_text += f"Main Line {from_n} → Main Line {to_n}\n"
                stats_text += f"  Distance: {_fmt_distance_m(leg['distance_m'])}\n"
                stats_text += (
                    f"  Transit Time: {_fmt_minutes_and_hours(leg['travel_minutes'])}"
                    f" (+ {_fmt_minutes_and_hours(turn_time_min)} turn)"
                    f" = {_fmt_minutes_and_hours(leg['total_minutes'])}\n"
                )
            if travel_to_crossline_leg is not None:
                cl_leg = travel_to_crossline_leg
                endpoint_label = (
                    "crossline start"
                    if cl_leg.get('crossline_endpoint') == 'start'
                    else "crossline end"
                )
                stats_text += f"Main Line {cl_leg['from_line']} → Crossline ({endpoint_label})\n"
                stats_text += f"  Distance: {_fmt_distance_m(cl_leg['distance_m'])}\n"
                stats_text += (
                    f"  Transit Time: {_fmt_minutes_and_hours(cl_leg['travel_minutes'])}"
                    f" (+ {_fmt_minutes_and_hours(turn_time_min)} turn)"
                    f" = {_fmt_minutes_and_hours(cl_leg['total_minutes'])}\n"
                )
            combined_travel_distance_m = stats['travel_between_lines_distance_m'] + stats.get(
                'travel_to_crossline_distance_m', 0
            )
            combined_travel_minutes = stats['travel_minutes'] + stats.get('travel_to_crossline_minutes', 0)
            if combined_travel_distance_m > 0:
                stats_text += (
                    f"Total Travel Distance: {_fmt_distance_m(combined_travel_distance_m)}\n"
                )
            stats_text += f"Total Travel Time: {_fmt_minutes_and_hours(combined_travel_minutes)}\n\n"

        # Crossline information
        if include_crossline:
            stats_text += "CROSSLINE\n"
            stats_text += "-" * 10 + "\n"
            stats_text += f"Crossline Passes: {stats['num_crossline_passes']}\n"
            crossline_min_depth_m = None
            crossline_max_depth_m = None
            crossline_min_slope_deg = None
            crossline_max_slope_deg = None
            if (
                self.cross_line_data
                and len(self.cross_line_data) >= 2
                and hasattr(self, "_profile_arrays_along_segment_endpoints")
            ):
                try:
                    cl_a, cl_b = self.cross_line_data[0], self.cross_line_data[1]
                    _dists, elevations, slopes = self._profile_arrays_along_segment_endpoints(
                        cl_a[0], cl_a[1], cl_b[0], cl_b[1]
                    )
                    elevations = np.asarray(elevations, dtype=float) if elevations is not None else np.array([])
                    slopes = np.asarray(slopes, dtype=float) if slopes is not None else np.array([])
                    finite_elev = np.isfinite(elevations) & ~np.isnan(elevations)
                    if np.any(finite_elev):
                        crossline_min_depth_m = abs(float(np.nanmax(elevations[finite_elev])))
                        crossline_max_depth_m = abs(float(np.nanmin(elevations[finite_elev])))
                    finite_slopes = np.isfinite(slopes) & ~np.isnan(slopes)
                    if np.any(finite_slopes):
                        crossline_min_slope_deg = float(np.nanmin(slopes[finite_slopes]))
                        crossline_max_slope_deg = float(np.nanmax(slopes[finite_slopes]))
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            stats_text += (
                f"Crossline Minimum Depth (m): {crossline_min_depth_m:.2f}\n"
                if crossline_min_depth_m is not None else
                "Crossline Minimum Depth (m): -\n"
            )
            stats_text += (
                f"Crossline Maximum Depth (m): {crossline_max_depth_m:.2f}\n"
                if crossline_max_depth_m is not None else
                "Crossline Maximum Depth (m): -\n"
            )
            stats_text += (
                f"Crossline Minimum Slope (deg): {crossline_min_slope_deg:.2f}\n"
                if crossline_min_slope_deg is not None else
                "Crossline Minimum Slope (deg): -\n"
            )
            stats_text += (
                f"Crossline Maximum Slope (deg): {crossline_max_slope_deg:.2f}\n"
                if crossline_max_slope_deg is not None else
                "Crossline Maximum Slope (deg): -\n"
            )

            if self.cross_line_data and len(self.cross_line_data) >= 2:
                try:
                    if pyproj is not None:
                        geod = pyproj.Geod(ellps="WGS84")
                        lat1, lon1 = self.cross_line_data[0]
                        lat2, lon2 = self.cross_line_data[1]
                        fwd_az, back_az, _ = geod.inv(lon1, lat1, lon2, lat2)

                        crossline_heading = fwd_az % 360
                        crossline_reciprocal_heading = back_az % 360

                        stats_text += f"Crossline Heading: {crossline_heading:.1f}°\n"
                        stats_text += f"Crossline Reciprocal Heading: {crossline_reciprocal_heading:.1f}°\n"
                    else:
                        stats_text += f"Crossline Heading: pyproj not available\n"
                except Exception:
                    stats_text += f"Crossline Heading: Unable to calculate\n"

            stats_text += f"Crossline (per pass): {stats['crossline_single_pass_distance_m']:.1f} m ({stats['crossline_single_pass_distance_km']:.3f} km, {stats['crossline_single_pass_distance_nm']:.3f} nm)\n"
            stats_text += f"Crossline Total Distance: {stats['crossline_total_distance_m']:.1f} m ({stats['crossline_total_distance_km']:.3f} km, {stats['crossline_total_distance_nm']:.3f} nm)\n"
            stats_text += f"Crossline Time: {_fmt_minutes_and_hours(stats['crossline_minutes'])}\n"
            stats_text += "\n"

        # Survey Time Breakdown
        stats_text += "SURVEY TIME BREAKDOWN\n"
        stats_text += "-" * 25 + "\n"
        stats_text += f"Main Lines Survey: {_fmt_minutes_and_hours(stats['main_lines_minutes'])}\n"
        stats_text += f"Crossline Survey: {_fmt_minutes_and_hours(stats['crossline_minutes'])}\n"
        stats_text += f"Travel Between Lines: {_fmt_minutes_and_hours(stats['travel_minutes'])}\n"
        if stats['travel_to_crossline_minutes'] > 0:
            stats_text += f"Travel to Crossline: {_fmt_minutes_and_hours(stats['travel_to_crossline_minutes'])}\n"
        stats_text += (
            f"Total Turn Time: {_fmt_minutes_and_hours(stats['total_turn_time_min'])} "
            f"({stats['num_turns_between_main_lines'] + stats['num_turns_to_crossline'] + stats['num_turns_between_crossline_passes']} turns × {stats['turn_time_per_turn_min']:.1f} min)\n\n"
        )
        
        # Calculate total survey time (main lines + crossline, without turn times)
        # Crossline minutes includes turn times between passes, so subtract them
        crossline_survey_time_only = stats['crossline_minutes']
        if stats['num_turns_between_crossline_passes'] > 0:
            crossline_survey_time_only -= stats['turn_time_per_turn_min'] * stats['num_turns_between_crossline_passes']
        total_survey_time_min = stats['main_lines_minutes'] + crossline_survey_time_only
        
        # Calculate total transit time (travel times without turn times)
        # Travel minutes include turn times, so subtract them
        travel_between_lines_time_only = stats['travel_minutes']
        if stats['num_turns_between_main_lines'] > 0:
            travel_between_lines_time_only -= stats['turn_time_per_turn_min'] * stats['num_turns_between_main_lines']
        
        travel_to_crossline_time_only = stats['travel_to_crossline_minutes']
        if stats['num_turns_to_crossline'] > 0:
            travel_to_crossline_time_only -= stats['turn_time_per_turn_min'] * stats['num_turns_to_crossline']
        
        total_transit_time_min = travel_between_lines_time_only + travel_to_crossline_time_only
        
        # Total summary
        stats_text += "TOTAL SURVEY SUMMARY\n"
        stats_text += "-" * 25 + "\n"
        stats_text += f"Total Distance: {stats['total_distance_m']:.1f} m ({stats['total_distance_km']:.3f} km, {stats['total_distance_nm']:.3f} nm)\n"
        stats_text += f"Total Survey Time: {total_survey_time_min:.1f} min ({total_survey_time_min / 60.0:.2f} hr)\n"
        stats_text += f"Total Transit Time: {total_transit_time_min:.1f} min ({total_transit_time_min / 60.0:.2f} hr)\n"
        stats_text += f"Total Turn Time: {stats['total_turn_time_min']:.1f} min ({stats['num_turns_between_main_lines'] + stats['num_turns_to_crossline'] + stats['num_turns_between_crossline_passes']} turns × {stats['turn_time_per_turn_min']:.1f} min)\n"
        stats_text += f"Total Time: {stats['total_minutes']:.1f} min ({stats['total_hours']:.2f} hr)\n\n"

        # Survey pattern explanation
        stats_text += "SURVEY PATTERN\n"
        stats_text += "-" * 15 + "\n"
        stats_text += "1. Run main survey lines (zigzag pattern)\n"
        if include_crossline:
            stats_text += "2. Travel from last main line to crossline start\n"
            stats_text += f"3. Run crossline ({stats['num_crossline_passes']} passes)\n"
        stats_text += "\n"

        # Accuracy Waypoints (DMM)
        dmm_heading = "Accuracy Waypoints (DMM)"
        stats_text += f"\n{dmm_heading}\n"
        stats_text += "-" * len(dmm_heading) + "\n"
        if self.survey_lines_data:
            for i, line in enumerate(self.survey_lines_data):
                run_points = self._accuracy_main_run_points(i, line)
                if len(run_points) >= 3:
                    lead = run_points[0]
                    lead_lat_ddm = decimal_degrees_to_ddm(lead[0], is_latitude=True)
                    lead_lon_ddm = decimal_degrees_to_ddm(lead[1], is_latitude=False)
                    stats_text += f"L{i+1}LI: {lead_lat_ddm}, {lead_lon_ddm}\n"
                start, end = run_points[-2], run_points[-1]
                start_label = f'L{i+1}S'
                end_label = f'L{i+1}E'
                start_lat_ddm = decimal_degrees_to_ddm(start[0], is_latitude=True)
                start_lon_ddm = decimal_degrees_to_ddm(start[1], is_latitude=False)
                end_lat_ddm = decimal_degrees_to_ddm(end[0], is_latitude=True)
                end_lon_ddm = decimal_degrees_to_ddm(end[1], is_latitude=False)
                stats_text += f"{start_label}: {start_lat_ddm}, {start_lon_ddm}\n"
                stats_text += f"{end_label}: {end_lat_ddm}, {end_lon_ddm}\n"
        if include_crossline and self.cross_line_data and len(self.cross_line_data) >= 2:
            cls_lat_ddm = decimal_degrees_to_ddm(self.cross_line_data[0][0], is_latitude=True)
            cls_lon_ddm = decimal_degrees_to_ddm(self.cross_line_data[0][1], is_latitude=False)
            cle_lat_ddm = decimal_degrees_to_ddm(self.cross_line_data[1][0], is_latitude=True)
            cle_lon_ddm = decimal_degrees_to_ddm(self.cross_line_data[1][1], is_latitude=False)
            stats_text += f"CLS: {cls_lat_ddm}, {cls_lon_ddm}\n"
            stats_text += f"CLE: {cle_lat_ddm}, {cle_lon_ddm}\n"

        # Accuracy Waypoints (DDD)
        ddd_heading = "Accuracy Waypoints (DDD)"
        stats_text += f"\n{ddd_heading}\n"
        stats_text += "-" * len(ddd_heading) + "\n"
        if self.survey_lines_data:
            for i, line in enumerate(self.survey_lines_data):
                run_points = self._accuracy_main_run_points(i, line)
                if len(run_points) >= 3:
                    lead = run_points[0]
                    stats_text += f"L{i+1}LI: {lead[0]:.6f}, {lead[1]:.6f}\n"
                start, end = run_points[-2], run_points[-1]
                start_label = f'L{i+1}S'
                end_label = f'L{i+1}E'
                stats_text += f"{start_label}: {start[0]:.6f}, {start[1]:.6f}\n"
                stats_text += f"{end_label}: {end[0]:.6f}, {end[1]:.6f}\n"
        if include_crossline and self.cross_line_data and len(self.cross_line_data) >= 2:
            stats_text += f"CLS: {self.cross_line_data[0][0]:.6f}, {self.cross_line_data[0][1]:.6f}\n"
            stats_text += f"CLE: {self.cross_line_data[1][0]:.6f}, {self.cross_line_data[1][1]:.6f}\n"

        return stats_text

    def _show_reference_planning_info(self):
        """Display comprehensive reference planning survey statistics in a custom dialog with copy functionality."""
        stats_text = self._build_reference_planning_info_text()
        if not stats_text:
            self._show_message("warning","Statistics Error", "Unable to calculate reference planning statistics. Please ensure survey lines are generated.")
            return

        # Create custom dialog window with copy functionality
        show_statistics_dialog(self, "Accuracy Survey Info", stats_text)

    def _update_multiplier_label_len(self, val):
        """Updates the line length multiplier display/control."""
        if hasattr(self, 'multiplier_label_len'):
            self.multiplier_label_len.setText(f"{float(val):.1f}")
        if hasattr(self, 'multiplier_entry_len'):
            self.multiplier_entry_len.setText(f"{float(val):.3f}".rstrip('0').rstrip('.'))

    def _on_line_length_multiplier_changed(self, val=None):
        """Update line length multiplier; if depth-at-picked-point is set, recompute line length and trigger plan regenerate."""
        previous_mult = float(getattr(self, 'line_length_multiplier', 8.0))
        if val is None:
            if hasattr(self, 'multiplier_entry_len'):
                raw_val = self.multiplier_entry_len.text().strip()
            else:
                raw_val = ""
            try:
                mult = float(raw_val)
            except (ValueError, TypeError):
                self._show_message("warning", "Input Error", "Line Length Multiplier must be a number greater than 0.")
                if hasattr(self, 'multiplier_entry_len'):
                    self.multiplier_entry_len.setText(f"{previous_mult:.3f}".rstrip('0').rstrip('.'))
                return
        else:
            mult = val / 10.0 if isinstance(val, int) else float(val)
        if mult <= 0:
            self._show_message("warning", "Input Error", "Line Length Multiplier must be greater than 0.")
            if hasattr(self, 'multiplier_entry_len'):
                self.multiplier_entry_len.setText(f"{previous_mult:.3f}".rstrip('0').rstrip('.'))
            return
        self.line_length_multiplier = mult
        self._update_multiplier_label_len(mult)
        depth = getattr(self, "_depth_at_picked_point", None)
        if depth is not None and depth > 0:
            calculated_line_length = depth * mult
            if calculated_line_length > 0:
                if hasattr(self, "_deferred_set_line_edit"):
                    self._deferred_set_line_edit(
                        self.line_length_entry, f"{calculated_line_length:.2f}"
                    )
                else:
                    self.line_length_entry.blockSignals(True)
                    self.line_length_entry.setText(f"{calculated_line_length:.2f}")
                    self.line_length_entry.blockSignals(False)
        self._apply_accuracy_survey_plan_now()

    def _update_multiplier_label_dist(self, val):
        """Updates the separation multiplier display/control."""
        if hasattr(self, 'multiplier_label_dist'):
            self.multiplier_label_dist.setText(f"{float(val):.1f}")
        if hasattr(self, 'multiplier_entry_dist'):
            self.multiplier_entry_dist.setText(f"{float(val):.3f}".rstrip('0').rstrip('.'))

    def _on_separation_multiplier_changed(self, val=None):
        """Update separation multiplier; if depth-at-picked-point is set, recompute distance between lines and bisect lead, then trigger plan regenerate."""
        previous_mult = float(getattr(self, 'dist_between_lines_multiplier', 1.0))
        if val is None:
            if hasattr(self, 'multiplier_entry_dist'):
                raw_val = self.multiplier_entry_dist.text().strip()
            else:
                raw_val = ""
            try:
                mult = float(raw_val)
            except (ValueError, TypeError):
                self._show_message("warning", "Input Error", "Separation Multiplier must be a number greater than 0.")
                if hasattr(self, 'multiplier_entry_dist'):
                    self.multiplier_entry_dist.setText(f"{previous_mult:.3f}".rstrip('0').rstrip('.'))
                return
        else:
            mult = val / 10.0 if isinstance(val, int) else float(val)
        if mult <= 0:
            self._show_message("warning", "Input Error", "Separation Multiplier must be greater than 0.")
            if hasattr(self, 'multiplier_entry_dist'):
                self.multiplier_entry_dist.setText(f"{previous_mult:.3f}".rstrip('0').rstrip('.'))
            return
        self.dist_between_lines_multiplier = mult
        self._update_multiplier_label_dist(mult)
        depth = getattr(self, "_depth_at_picked_point", None)
        if depth is not None and depth > 0:
            calculated_dist_between_lines = depth * mult
            if calculated_dist_between_lines > 0:
                if hasattr(self, "_deferred_set_line_edit"):
                    self._deferred_set_line_edit(
                        self.dist_between_lines_entry,
                        f"{calculated_dist_between_lines:.2f}",
                    )
                    bisect_lead = 0.2 * calculated_dist_between_lines
                    self._deferred_set_line_edit(
                        self.bisect_lead_entry, f"{bisect_lead:.2f}"
                    )
                else:
                    self.dist_between_lines_entry.blockSignals(True)
                    self.dist_between_lines_entry.setText(f"{calculated_dist_between_lines:.2f}")
                    self.dist_between_lines_entry.blockSignals(False)
                    bisect_lead = 0.2 * calculated_dist_between_lines
                    self.bisect_lead_entry.blockSignals(True)
                    self.bisect_lead_entry.setText(f"{bisect_lead:.2f}")
                    self.bisect_lead_entry.blockSignals(False)
        self._apply_accuracy_survey_plan_now()

    def _on_dist_between_lines_manual_changed(self):
        """When user edits distance between lines, recalculate separation multiplier from picked depth."""
        depth = getattr(self, "_depth_at_picked_point", None)
        if depth is None or depth <= 0:
            return
        raw_val = self.dist_between_lines_entry.text().strip() if hasattr(self, 'dist_between_lines_entry') else ""
        if not raw_val:
            return
        try:
            dist_between_lines = float(raw_val)
        except (ValueError, TypeError):
            return
        if dist_between_lines <= 0:
            return
        new_multiplier = dist_between_lines / depth
        if new_multiplier <= 0:
            return
        self.dist_between_lines_multiplier = new_multiplier
        self._update_multiplier_label_dist(new_multiplier)

    def _on_line_length_manual_changed(self):
        """When user edits line length, recalculate line length multiplier from picked depth."""
        depth = getattr(self, "_depth_at_picked_point", None)
        if depth is None or depth <= 0:
            return
        raw_val = self.line_length_entry.text().strip() if hasattr(self, 'line_length_entry') else ""
        if not raw_val:
            return
        try:
            line_length = float(raw_val)
        except (ValueError, TypeError):
            return
        if line_length <= 0:
            return
        new_multiplier = line_length / depth
        if new_multiplier <= 0:
            return
        self.line_length_multiplier = new_multiplier
        self._update_multiplier_label_len(new_multiplier)

    def _apply_accuracy_survey_plan_now(self):
        """Regenerate the accuracy plan and refresh the auto export name (after commit)."""
        self._auto_regenerate_survey_plan()
        if hasattr(self, "_update_export_name"):
            self._update_export_name()

    def _commit_accuracy_plan_field(self, widget=None):
        """Apply one accuracy parameter field after Enter / focus loss."""
        if widget is self.line_length_entry:
            self._on_line_length_manual_changed()
        elif widget is self.dist_between_lines_entry:
            self._on_dist_between_lines_manual_changed()
        self._apply_accuracy_survey_plan_now()

    def _on_parameter_changed(self):
        """Legacy hook: apply accuracy plan immediately (no debounce)."""
        self._apply_accuracy_survey_plan_now()

    def _auto_regenerate_survey_plan(self):
        """Auto-regenerate survey plan when timer expires, if survey plan already exists."""
        if hasattr(self, 'survey_lines_data') and len(self.survey_lines_data) > 0:
            try:
                is_valid, values = self._validate_inputs()
                if is_valid:
                    # Do not auto-zoom when parameters change; preserve current view
                    self._generate_and_plot(show_success_dialog=False, auto_zoom=False)
            except Exception as e:
                print(f"Auto-regenerate failed: {e}")

    def _on_line_length_or_speed_change(self, *args):
        pass

    # Auto-generated Accuracy export name patterns (legacy and current).
    # Used to detect imported names that should be regenerated rather than
    # preserved verbatim. Custom names that do not match are left untouched.
    _AUTO_ACCURACY_EXPORT_NAME_RE = re.compile(
        r"^(?:Accuracy_\d+m_\d+deg|acc_depth\d+m_cross\d+deg)$",
        re.IGNORECASE,
    )

    def _accuracy_central_depth_m_for_export(self):
        """Central-point depth (m, positive) for the default export basename."""
        depth_val = None
        picked = getattr(self, "_depth_at_picked_point", None)
        if picked is not None:
            try:
                depth_val = float(picked)
            except (TypeError, ValueError):
                depth_val = None
        if depth_val is None and hasattr(self, "central_pt_depth_value_label"):
            label_text = (self.central_pt_depth_value_label.text() or "").strip()
            if label_text and label_text != "-":
                try:
                    depth_val = float(label_text)
                except (TypeError, ValueError):
                    depth_val = None
        if depth_val is None:
            return 0
        try:
            return int(round(abs(float(depth_val))))
        except (TypeError, ValueError):
            return 0

    def _crossline_heading_deg_for_export(self):
        """Crossline heading (degrees, 0–359) rounded to nearest integer."""
        if getattr(self, "cross_line_data", None) and len(self.cross_line_data) >= 2:
            try:
                if pyproj is not None:
                    geod = pyproj.Geod(ellps="WGS84")
                    lat1, lon1 = self.cross_line_data[0]
                    lat2, lon2 = self.cross_line_data[1]
                    fwd_az, _back_az, _ = geod.inv(lon1, lat1, lon2, lat2)
                    return int(round(float(fwd_az) % 360))
            except Exception:
                logger.debug("Error ignored", exc_info=True)

        survey_lines = getattr(self, "survey_lines_data", None) or []
        if len(survey_lines) >= 2 and pyproj is not None:
            try:
                geod = pyproj.Geod(ellps="WGS84")
                first_line = survey_lines[0]
                last_line = survey_lines[-1]
                first_mid_lat = (first_line[0][0] + first_line[1][0]) / 2
                first_mid_lon = (first_line[0][1] + first_line[1][1]) / 2
                last_mid_lat = (last_line[0][0] + last_line[1][0]) / 2
                last_mid_lon = (last_line[0][1] + last_line[1][1]) / 2
                crossline_azimuth, _, _ = geod.inv(
                    first_mid_lon, first_mid_lat, last_mid_lon, last_mid_lat
                )
                return int(round(float(crossline_azimuth) % 360))
            except Exception:
                logger.debug("Error ignored", exc_info=True)

        try:
            heading = float(self.heading_entry.text())
            return int(round((heading + 90) % 360))
        except (ValueError, TypeError, AttributeError):
            return 0

    def _build_accuracy_export_basename(self):
        """Default export stem: acc_depth<m>m_cross<deg>deg."""
        depth_int = self._accuracy_central_depth_m_for_export()
        cross_int = self._crossline_heading_deg_for_export()
        return f"acc_depth{depth_int}m_cross{cross_int}deg"

    def _update_export_name(self):
        """Refresh Export Name from depth/crossline heading when blank or still
        an auto-generated pattern. User-customized names are left untouched.
        """
        if not hasattr(self, "export_name_entry"):
            return
        current = (self.export_name_entry.text() or "").strip()
        if current and not self._AUTO_ACCURACY_EXPORT_NAME_RE.match(current):
            return
        try:
            self.export_name_entry.setText(self._build_accuracy_export_basename())
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _regenerate_auto_accuracy_export_name(self):
        """Rebuild auto Export Name after Accuracy import when needed.
        User-customized names are left untouched.

        If ``_depth_at_picked_point`` is not set (older surveys saved without
        ``central_point_depth_m`` in ``*_params.json``), this method also tries
        to sample the depth from the currently loaded GeoTIFF at the imported
        central lat/lon. The sampled value is cached on the instance and shown
        in the ``Central Pt Depth (m)`` label.
        """
        if not hasattr(self, "export_name_entry"):
            return
        current = (self.export_name_entry.text() or "").strip()
        if current and not self._AUTO_ACCURACY_EXPORT_NAME_RE.match(current):
            return

        self._ensure_depth_at_central_point_from_geotiff()
        self._update_export_name()

    def _ensure_depth_at_central_point_from_geotiff(self, force=False):
        """Populate ``_depth_at_picked_point`` from the loaded GeoTIFF at the
        Accuracy central lat/lon when it is not already set.

        ``force=True`` re-samples even if a depth is already cached (used after
        a post-import GMRT load so Central Pt Depth updates from the new grid).

        Safe no-op if no GeoTIFF is loaded, no central coords are entered, or
        the sampled value is NaN/positive elevation (i.e. not bathymetry)."""
        if not force and getattr(self, "_depth_at_picked_point", None) is not None:
            return
        if not hasattr(self, "_get_depth_at_point"):
            return
        if getattr(self, "geotiff_data_array", None) is None:
            return
        try:
            lat_text = (self.central_lat_entry.text() or "").strip()
            lon_text = (self.central_lon_entry.text() or "").strip()
            if not lat_text or not lon_text:
                return
            lat = float(lat_text)
            lon = float(lon_text)
        except (AttributeError, ValueError, TypeError):
            return
        try:
            z = self._get_depth_at_point(lat, lon)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return
        try:
            zf = float(z)
        except (TypeError, ValueError):
            return
        if not np.isfinite(zf) or zf > 0:
            # Above water or invalid -> do not record as depth.
            return
        depth_m = abs(zf)
        if depth_m <= 0:
            return
        self._depth_at_picked_point = depth_m
        if hasattr(self, "central_pt_depth_value_label"):
            self.central_pt_depth_value_label.setText(f"{depth_m:.1f}")
        if hasattr(self, "_update_export_name"):
            self._update_export_name()
