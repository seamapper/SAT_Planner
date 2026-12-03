"""
Line planning tab: draw/edit line, profile, export/import, set_line_info_text,
reset, statistics, handle plot click and motion for line planning.
"""
import logging
import os
import csv
import json
import datetime
import xml.etree.ElementTree as ET

import numpy as np
from PyQt6.QtWidgets import QFileDialog, QDialog
from PyQt6.QtCore import Qt
from PyQt6.QtGui import QTextCursor

from sat_planner.constants import GEOSPATIAL_LIBS_AVAILABLE, pyproj, LineString, fiona
from sat_planner import decimal_degrees_to_ddm, export_utils
from sat_planner.utils_geo import lat_lon_decimal_from_survey_csv_row
from sat_planner.utils_ui import show_statistics_dialog

try:
    from shapely.geometry import mapping as _shapely_mapping
except ImportError:
    _shapely_mapping = None

try:
    from .survey_parsers_mixin import UTMZoneDialog
except ImportError:
    UTMZoneDialog = None


logger = logging.getLogger(__name__)


class LinePlanningMixin:
    """Mixin for line planning: set_line_info_text, _toggle_line_planning_mode,
    _clear_line_planning, _handle_line_planning_plot_click, _on_line_planning_motion,
    _export_drawn_line, _import_drawn_line, _update_line_planning_button_states,
    _toggle_edit_line_planning_mode, _on_line_planning_handle_*, _reset_line_planning_tab,
    _draw_line_planning_profile, _calculate_line_planning_statistics, _show_line_information,
    _clear_line_planning_profile."""

    def set_line_info_text(self, message, append=False):
        """Add a message to the Activity Log with [Line] prefix. Maintains up to 200 lines of history."""
        if not hasattr(self, 'activity_log_text'):
            return
        prefixed_message = f"[Line] {message}"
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

    def _toggle_line_planning_mode(self):
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first to draw a line.")
            return
        self.line_planning_mode = not self.line_planning_mode
        if self.line_planning_mode:
            self.line_planning_points = []
            # Safely remove line artist (some matplotlib artists raise NotImplementedError on remove())
            if self.line_planning_line is not None:
                try:
                    self.line_planning_line.remove()
                except (NotImplementedError, ValueError, AttributeError):
                    pass
                self.line_planning_line = None
            # Redraw survey plan so old line is gone (handles case where artist.remove() raised NotImplementedError)
            if hasattr(self, '_plot_survey_plan'):
                self._plot_survey_plan(preserve_view_limits=True)
            else:
                self.canvas.draw_idle()
            self.line_start_draw_btn.setText("Left-click to add, Right-click to finish")
            self.canvas_widget.setCursor(Qt.CursorShape.CrossCursor)
            self.set_line_info_text("Left click to start line, left click to add waypoints, and Right click to end line")
        else:
            self.line_start_draw_btn.setText("Start Drawing Line")
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)

    def _toggle_remove_line_waypoint_mode(self):
        """Toggle mode to remove a clicked waypoint from line planning."""
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first to remove waypoints.")
            return
        if not hasattr(self, 'line_planning_points') or len(self.line_planning_points) < 1:
            self._show_message("warning", "No Waypoints", "Draw or import a line before removing waypoints.")
            return

        if getattr(self, 'add_line_waypoint_mode', False):
            self.add_line_waypoint_mode = False
            if hasattr(self, 'line_add_waypoint_btn'):
                self.line_add_waypoint_btn.setText("Add Waypoint")

        self.remove_line_waypoint_mode = not getattr(self, 'remove_line_waypoint_mode', False)
        if self.remove_line_waypoint_mode:
            self.line_remove_waypoint_btn.setText("Click On Waypoint To Remove")
            self.canvas_widget.setCursor(Qt.CursorShape.CrossCursor)
            self.set_line_info_text("Click a waypoint (WP#) to remove it.", append=False)
        else:
            self.line_remove_waypoint_btn.setText("Remove Waypoint")
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)

    def _toggle_add_line_waypoint_mode(self):
        """Toggle mode to add a waypoint by clicking near a line segment."""
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first to add waypoints.")
            return
        if not hasattr(self, 'line_planning_points') or len(self.line_planning_points) < 2:
            self._show_message("warning", "No Line", "Draw or import a line with at least two waypoints first.")
            return

        if getattr(self, 'remove_line_waypoint_mode', False):
            self.remove_line_waypoint_mode = False
            if hasattr(self, 'line_remove_waypoint_btn'):
                self.line_remove_waypoint_btn.setText("Remove Waypoint")

        self.add_line_waypoint_mode = not getattr(self, 'add_line_waypoint_mode', False)
        if self.add_line_waypoint_mode:
            if hasattr(self, 'line_add_waypoint_btn'):
                self.line_add_waypoint_btn.setText("Click On Line To Add Waypoint")
            self.canvas_widget.setCursor(Qt.CursorShape.CrossCursor)
            self.set_line_info_text("Click on a line segment to add a waypoint.", append=False)
        else:
            if hasattr(self, 'line_add_waypoint_btn'):
                self.line_add_waypoint_btn.setText("Add Waypoint")
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)

    def _clear_line_planning(self):
        self.line_planning_points = []
        # Safely remove line artist (some matplotlib artists raise NotImplementedError on remove())
        if self.line_planning_line is not None:
            try:
                self.line_planning_line.remove()
            except (NotImplementedError, ValueError, AttributeError):
                pass
            self.line_planning_line = None
        if hasattr(self, 'line_planning_temp_line') and self.line_planning_temp_line is not None:
            try:
                self.line_planning_temp_line.remove()
            except (NotImplementedError, ValueError, AttributeError):
                pass
            self.line_planning_temp_line = None
        if hasattr(self, 'line_planning_info_text') and self.line_planning_info_text is not None:
            self.line_planning_info_text.set_visible(False)
            self.line_planning_info_text = None
        if self.edit_line_planning_mode:
            self.edit_line_planning_mode = False
            self.line_planning_handles = []
            self.dragging_line_planning_handle = None
            if hasattr(self, 'line_planning_edit_line') and self.line_planning_edit_line is not None:
                try:
                    self.line_planning_edit_line.remove()
                except (NotImplementedError, ValueError, AttributeError):
                    pass
                self.line_planning_edit_line = None
            if hasattr(self, 'line_planning_pick_cid'):
                self.canvas.mpl_disconnect(self.line_planning_pick_cid)
            if hasattr(self, 'line_planning_motion_cid'):
                self.canvas.mpl_disconnect(self.line_planning_motion_cid)
            if hasattr(self, 'line_planning_release_cid'):
                self.canvas.mpl_disconnect(self.line_planning_release_cid)
            self.line_edit_btn.setText("Edit Line Planning")
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
        # Redraw survey plan so line is gone (handles case where artist.remove() raised NotImplementedError)
        if hasattr(self, '_plot_survey_plan'):
            self._plot_survey_plan(preserve_view_limits=True)
        else:
            self.canvas.draw_idle()
        self.line_start_draw_btn.setText("Start Drawing Line")
        if hasattr(self, 'geotiff_dataset_original') and self.geotiff_dataset_original is not None:
            if hasattr(self, 'line_start_draw_btn'):
                self.line_start_draw_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
        else:
            if hasattr(self, 'line_start_draw_btn'):
                self.line_start_draw_btn.setStyleSheet("")
        self.line_planning_mode = False
        self.add_line_waypoint_mode = False
        self.remove_line_waypoint_mode = False
        self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
        if hasattr(self, 'line_add_waypoint_btn'):
            self.line_add_waypoint_btn.setText("Add Waypoint")
        if hasattr(self, 'line_remove_waypoint_btn'):
            self.line_remove_waypoint_btn.setText("Remove Waypoint")
        self._clear_line_planning_profile()
        self._update_line_planning_button_states()
        if hasattr(self, "_update_line_info_depth_labels"):
            self._update_line_info_depth_labels()

    def _clear_line_planning_profile(self):
        """Clear the line planning profile plot."""
        if hasattr(self, 'profile_ax'):
            self.profile_ax.clear()
            self.profile_ax.set_title("Line Planning Elevation Profile", fontsize=8)
            self.profile_ax.set_xlabel("Distance (m)", fontsize=8)
            self.profile_ax.set_ylabel("Elevation (m)", fontsize=8)
            self.profile_ax.tick_params(axis='both', which='major', labelsize=7)
            if hasattr(self, 'profile_canvas'):
                self.profile_canvas.draw_idle()
        if hasattr(self, "_clear_profile_track"):
            self._clear_profile_track()

    def _handle_line_planning_plot_click(self, event):
        """Handle plot click when in line planning tab and mode. Returns True if event was handled."""
        if not (hasattr(self, 'param_notebook') and self.param_notebook.currentIndex() == 2):
            return False
        add_mode = getattr(self, 'add_line_waypoint_mode', False)
        remove_mode = getattr(self, 'remove_line_waypoint_mode', False)
        if not (self.line_planning_mode or remove_mode or add_mode):
            return False
        if event.inaxes != self.ax:
            return False
        if add_mode and event.button == 1:
            lat, lon = event.ydata, event.xdata
            if lat is None or lon is None or not getattr(self, 'line_planning_points', None) or len(self.line_planning_points) < 2:
                return True

            x_span = abs(self.ax.get_xlim()[1] - self.ax.get_xlim()[0]) or 1.0
            y_span = abs(self.ax.get_ylim()[1] - self.ax.get_ylim()[0]) or 1.0

            best_seg_idx = None
            best_dist2 = None
            best_point = None
            for i in range(len(self.line_planning_points) - 1):
                lat1, lon1 = self.line_planning_points[i]
                lat2, lon2 = self.line_planning_points[i + 1]
                x1 = lon1 / x_span
                y1 = lat1 / y_span
                x2 = lon2 / x_span
                y2 = lat2 / y_span
                px = lon / x_span
                py = lat / y_span
                dx = x2 - x1
                dy = y2 - y1
                seg_len2 = dx * dx + dy * dy
                if seg_len2 <= 1e-12:
                    continue
                t = ((px - x1) * dx + (py - y1) * dy) / seg_len2
                t = max(0.0, min(1.0, t))
                proj_x = x1 + t * dx
                proj_y = y1 + t * dy
                dist2 = (px - proj_x) ** 2 + (py - proj_y) ** 2
                if best_dist2 is None or dist2 < best_dist2:
                    best_dist2 = dist2
                    best_seg_idx = i
                    best_point = (proj_y * y_span, proj_x * x_span)

            if best_seg_idx is None or best_dist2 is None or best_dist2 > (0.02 ** 2):
                self.set_line_info_text("No line segment selected. Click closer to the line.", append=False)
                return True

            insert_idx = best_seg_idx + 1
            self.line_planning_points.insert(insert_idx, best_point)
            self.add_line_waypoint_mode = False
            if hasattr(self, 'line_add_waypoint_btn'):
                self.line_add_waypoint_btn.setText("Add Waypoint")
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            self._plot_survey_plan(preserve_view_limits=True)
            self._draw_line_planning_profile()
            self._update_line_planning_button_states()
            self.set_line_info_text(f"Added waypoint WP{insert_idx + 1}. Waypoints renumbered.", append=False)
            return True

        if remove_mode and event.button == 1:
            lat, lon = event.ydata, event.xdata
            if lat is None or lon is None or not getattr(self, 'line_planning_points', None):
                return True
            # Use nearest waypoint in screen/data units with a small normalized threshold.
            lats = [p[0] for p in self.line_planning_points]
            lons = [p[1] for p in self.line_planning_points]
            x_span = abs(self.ax.get_xlim()[1] - self.ax.get_xlim()[0]) or 1.0
            y_span = abs(self.ax.get_ylim()[1] - self.ax.get_ylim()[0]) or 1.0
            distances = [((lon - x) / x_span) ** 2 + ((lat - y) / y_span) ** 2 for y, x in self.line_planning_points]
            idx = int(np.argmin(distances))
            if distances[idx] > (0.02 ** 2):
                self.set_line_info_text("No waypoint selected. Click directly on a waypoint marker.", append=False)
                return True

            removed_wp_num = idx + 1
            self.line_planning_points.pop(idx)
            self.remove_line_waypoint_mode = False
            if hasattr(self, 'line_remove_waypoint_btn'):
                self.line_remove_waypoint_btn.setText("Remove Waypoint")
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)

            if len(self.line_planning_points) >= 2:
                self._plot_survey_plan(preserve_view_limits=True)
                self._draw_line_planning_profile()
            elif len(self.line_planning_points) == 1:
                self._plot_survey_plan(preserve_view_limits=True)
                self._clear_line_planning_profile()
            else:
                self._plot_survey_plan(preserve_view_limits=True)
                self._clear_line_planning_profile()
            self._update_line_planning_button_states()
            self.set_line_info_text(f"Removed waypoint WP{removed_wp_num}. Waypoints renumbered.", append=False)
            return True

        if event.button == 1:  # Left click: add point
            lat, lon = event.ydata, event.xdata
            if lat is None or lon is None:
                return True
            self.line_planning_points.append((lat, lon))
            lats = [p[0] for p in self.line_planning_points]
            lons = [p[1] for p in self.line_planning_points]
            line = getattr(self, "line_planning_line", None)
            if line is None or getattr(line, "axes", None) is None:
                self.line_planning_line, = self.ax.plot(lons, lats, color='orange', linewidth=2, marker='o', label='Line Planning')
            else:
                line.set_data(lons, lats)
            if hasattr(self, 'line_planning_temp_line') and self.line_planning_temp_line is not None:
                try:
                    self.line_planning_temp_line.remove()
                except (NotImplementedError, ValueError, AttributeError):
                    pass
                self.line_planning_temp_line = None
            self.canvas.draw_idle()
            return True
        if event.button == 3:  # Right click: finish
            self.line_planning_mode = False
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            if len(self.line_planning_points) >= 2:
                self.line_start_draw_btn.setText("Line Finished. Start Drawing Line")
                if hasattr(self, 'line_start_draw_btn'):
                    self.line_start_draw_btn.setStyleSheet("")
                try:
                    self._draw_line_planning_profile()
                except Exception as e:
                    print(f"Error drawing line planning profile: {e}")
                try:
                    geod = pyproj.Geod(ellps="WGS84")
                    num_segments = len(self.line_planning_points) - 1
                    total_length_m = 0.0
                    for i in range(1, len(self.line_planning_points)):
                        lat1, lon1 = self.line_planning_points[i-1]
                        lat2, lon2 = self.line_planning_points[i]
                        _, _, d = geod.inv(lon1, lat1, lon2, lat2)
                        if not np.isnan(d) and not np.isinf(d):
                            total_length_m += d
                    total_length_km = total_length_m / 1000.0
                    total_length_nm = total_length_m / 1852.0
                    try:
                        speed_knots = float(self.line_survey_speed_entry.text())
                    except Exception:
                        speed_knots = 8.0
                    speed_m_per_h = speed_knots * 1852
                    time_hours = total_length_m / speed_m_per_h if speed_m_per_h > 0 else 0
                    time_minutes = time_hours * 60
                    summary = (
                        f"Line Summary:\n"
                        f"Segments: {num_segments}\n"
                        f"Total Length: {total_length_m:.1f} m\n"
                        f"Total Length: {total_length_km:.3f} km\n"
                        f"Total Length: {total_length_nm:.3f} nautical miles\n"
                        f"Time to Run: {time_minutes:.1f} min\n"
                        f"Time to Run: {time_hours:.2f} hr"
                    )
                    self.set_line_info_text(summary)
                except Exception as e:
                    self.set_line_info_text(f"Error calculating line summary: {e}")
            else:
                self.line_start_draw_btn.setText("Start Drawing Line")
                if len(self.line_planning_points) > 0:
                    self.line_planning_points = []
                    if hasattr(self, 'line_planning_line') and self.line_planning_line is not None:
                        try:
                            self.line_planning_line.remove()
                        except (NotImplementedError, ValueError, AttributeError):
                            pass
                        self.line_planning_line = None
            if hasattr(self, 'line_planning_temp_line') and self.line_planning_temp_line is not None:
                try:
                    self.line_planning_temp_line.remove()
                except (NotImplementedError, ValueError, AttributeError):
                    pass
                self.line_planning_temp_line = None
            if hasattr(self, 'line_planning_info_text') and self.line_planning_info_text is not None:
                try:
                    self.line_planning_info_text.set_visible(False)
                except (NotImplementedError, ValueError, AttributeError):
                    pass
                self.line_planning_info_text = None
            if len(self.line_planning_points) >= 2:
                self._plot_survey_plan(preserve_view_limits=True)
            else:
                self.canvas.draw_idle()
            self._update_line_planning_button_states()
            return True
        return False

    def _export_drawn_line(self):
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot export line.")
            return
        if not self.line_planning_points or len(self.line_planning_points) < 2:
            self._show_message("warning", "No Line", "Draw a line with at least two points before exporting.")
            return
        export_dir = self._select_export_directory(self.last_used_dir)
        if not export_dir:
            return
        self.last_used_dir = export_dir
        self._save_last_used_dir()
        if hasattr(self, 'line_export_name_entry'):
            export_name = self.line_export_name_entry.text().strip()
            if not export_name:
                export_name = f"Line_{datetime.datetime.now().strftime('%Y%m%d_%H%M%S')}"
                self.line_export_name_entry.setText(export_name)
        else:
            export_name = f"LinePlanning_{datetime.datetime.now().strftime('%Y%m%d_%H%M%S')}"
        try:
            exported_geotiff_path = (
                self._maybe_export_survey_geotiff(export_dir, export_name)
                if hasattr(self, "_maybe_export_survey_geotiff")
                else None
            )
            params_geotiff_path = (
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

            # --- Build common rows and write DDD/DMM/DMS CSV and TXT via export_utils ---
            line_planning_rows = [(1, export_name, i + 1, lat, lon) for i, (lat, lon) in enumerate(self.line_planning_points)]

            csv_file_path = os.path.join(export_dir, f"{export_name}_DDD.csv")
            txt_file_path = os.path.join(export_dir, f"{export_name}_DDD.txt")
            ddm_file_path = os.path.join(export_dir, f"{export_name}_DMM.csv")
            dms_file_path = os.path.join(export_dir, f"{export_name}_DMS.csv")
            ddm_txt_file_path = os.path.join(export_dir, f"{export_name}_DMM.txt")
            dms_txt_file_path = os.path.join(export_dir, f"{export_name}_DMS.txt")
            if export_text_csv:
                export_utils.write_ddd_csv(csv_file_path, line_planning_rows)
                export_utils.write_dmm_csv(ddm_file_path, line_planning_rows)
                export_utils.write_dms_csv(dms_file_path, line_planning_rows)
            if export_text_txt:
                export_utils.write_ddd_txt(txt_file_path, line_planning_rows)
                export_utils.write_dmm_txt(ddm_txt_file_path, line_planning_rows)
                export_utils.write_dms_txt(dms_txt_file_path, line_planning_rows)

            shapefile_path = None
            if (export_shapefile or export_gpkg) and LineString and fiona and _shapely_mapping:
                schema = {'geometry': 'LineString', 'properties': {'name': 'str'}}
                crs_epsg = 'EPSG:4326'
                shapely_line = LineString([(lon, lat) for lat, lon in self.line_planning_points])
                shapefile_path = os.path.join(export_dir, f"{export_name}.shp")
                features = [{'geometry': _shapely_mapping(shapely_line), 'properties': {'name': export_name}}]
                if export_shapefile:
                    export_utils.remove_export_file(shapefile_path)
                    with fiona.open(shapefile_path, 'w', driver='ESRI Shapefile', crs=crs_epsg, schema=schema) as collection:
                        collection.writerecords(features)
                self._write_gpkg_if_enabled(shapefile_path, schema, features, crs=crs_epsg)
            geojson_file_path = os.path.join(export_dir, f"{export_name}.geojson")
            if LineString and _shapely_mapping:
                shapely_line = LineString([(lon, lat) for lat, lon in self.line_planning_points])
                try:
                    export_speed = float(self.line_survey_speed_entry.text()) if hasattr(self, 'line_survey_speed_entry') and self.line_survey_speed_entry.text() else 8.0
                except (ValueError, TypeError):
                    export_speed = 8.0
                geojson_feature = {"type": "Feature", "geometry": _shapely_mapping(shapely_line), "properties": {"name": export_name, "survey_speed": export_speed, "geotiff_path": params_geotiff_path, "geotiff_nan_value": float(getattr(self, "geotiff_nan_value", -99999.0)), "show_contours_var": bool(getattr(self, "show_contours_var", False)), "contour_interval_m": (float(self.contour_interval_entry.text()) if hasattr(self, "contour_interval_entry") and self.contour_interval_entry.text() else 200.0), "points": [{"point_num": i + 1, "lat": lat, "lon": lon} for i, (lat, lon) in enumerate(self.line_planning_points)]}}
                line_collection_props = {"geotiff_path": params_geotiff_path, "geotiff_nan_value": float(getattr(self, "geotiff_nan_value", -99999.0)), "show_contours_var": bool(getattr(self, "show_contours_var", False)), "contour_interval_m": (float(self.contour_interval_entry.text()) if hasattr(self, "contour_interval_entry") and self.contour_interval_entry.text() else 200.0)}
                if hasattr(self, "_stamp_topography_export_path"):
                    self._stamp_topography_export_path(line_collection_props, export_dir)
                    self._stamp_topography_export_path(geojson_feature["properties"], export_dir)
                export_utils.remove_export_file(geojson_file_path)
                with open(geojson_file_path, 'w') as f:
                    json.dump({"type": "FeatureCollection", "properties": line_collection_props, "features": [geojson_feature]}, f, indent=2)
            lnw_file_path = None
            lnw_lines = [(export_name, list(self.line_planning_points))]
            if export_hypack and len(self.line_planning_points) >= 2:
                zone, hem = export_utils.compute_utm_zone_from_points(self.line_planning_points)
                utm_suffix = f"_UTM{zone}{'N' if hem == 'North' else 'S'}"
                lnw_file_path = os.path.join(export_dir, f"{export_name}{utm_suffix}.lnw")
                if not export_utils.write_lnw(lnw_file_path, lnw_lines):
                    lnw_file_path = None
            sis_file_path = os.path.join(export_dir, f"{export_name}.asciiplan")
            if export_sis:
                export_utils.write_asciiplan(sis_file_path, [(export_name, list(self.line_planning_points))])
            gpx_file_path = os.path.join(export_dir, f"{export_name}.gpx")
            gpx_written = False
            base_stem = export_utils.sanitize_export_basename(export_name)
            gpx_lineplan_path = os.path.join(export_dir, f"{base_stem}_LinePlan.gpx")
            gpx_lineplan_written = False
            if export_gpx:
                gpx_written = export_utils.write_gpx(
                    gpx_file_path,
                    [(export_name, list(self.line_planning_points))],
                    creator="SAT Planner Line",
                )
                gpx_lineplan_written = export_utils.write_gpx(
                    gpx_lineplan_path,
                    [("LinePlan", list(self.line_planning_points))],
                    creator="SAT Planner Line",
                )
            kml_file_path = os.path.join(export_dir, f"{export_name}.kml")
            kml_written = False
            if export_kml:
                kml_written = export_utils.write_kml(
                    kml_file_path,
                    [(export_name, list(self.line_planning_points))],
                    document_name=export_name,
                )
            map_png_path = os.path.join(export_dir, f"{export_name}_map.png")
            if export_map_png:
                if hasattr(self, "_hide_map_hover_tooltip_for_export"):
                    self._hide_map_hover_tooltip_for_export()
                self._save_export_map_png(
                    map_png_path, dpi=300, bbox_inches='tight', facecolor='white'
                )
            profile_png_path = None
            profile_csv_path = None
            if export_profiles_png and hasattr(self, 'profile_fig') and self.profile_fig is not None:
                profile_png_path = os.path.join(export_dir, f"{export_name}_profile.png")
                self._save_export_profile_png(
                    profile_png_path, dpi=300, bbox_inches='tight', facecolor='white'
                )
            prof_export = self._line_plan_profile_arrays() if export_text_csv else None
            if export_text_csv and prof_export is not None:
                d_exp, e_exp, s_exp, wp_d_exp = prof_export
                wp_labels_exp = self._line_plan_profile_waypoint_labels(d_exp, wp_d_exp)
                profile_csv_path = os.path.join(export_dir, f"{export_name}_profile.csv")
                export_utils.write_line_plan_profile_csv(
                    profile_csv_path, d_exp, e_exp, s_exp, wp_labels_exp
                )
            stats_file_path = os.path.join(export_dir, f"{export_name}_info.txt")
            export_utils.remove_export_file(stats_file_path)
            stats = self._calculate_line_planning_statistics()
            if stats:
                with open(stats_file_path, 'w') as f:
                    f.write("LINE PLANNING STATISTICS\n" + "=" * 30 + "\n\n")
                    f.write(f"Number of Points: {stats['num_points']}\n")
                    f.write(f"Total Distance: {stats['total_distance_m']:.1f} m ({stats['total_distance_km']:.3f} km, {stats['total_distance_nm']:.3f} nm)\n")
                    f.write(f"Survey Speed: {stats['speed_knots']:.1f} knots\n")
                    f.write(f"Estimated Time: {stats['total_time_minutes']:.1f} min ({stats['total_time_hours']:.2f} hr)\n\n")
                    if stats['depth_info']:
                        f.write(stats['depth_info'])
                    if len(stats['segment_distances']) > 1:
                        f.write("\nSEGMENT DISTANCE AND HEADINGS\n" + "-" * 30 + "\n")
                        for i in range(len(self.line_planning_points) - 1):
                            lat1, lon1 = self.line_planning_points[i]
                            lat2, lon2 = self.line_planning_points[i + 1]
                            if pyproj is not None:
                                geod = pyproj.Geod(ellps="WGS84")
                                fwd_az, back_az, dist = geod.inv(lon1, lat1, lon2, lat2)
                                f.write(f"Segment {i+1}: {dist:.1f} m ({dist/1000:.3f} km, {dist/1852:.3f} nm) - Heading: {fwd_az % 360:.1f}°\n")
                            else:
                                f.write(f"Segment {i+1}: {stats['segment_distances'][i]:.1f} m - Heading: Unable to calculate\n")
                        dmm_heading = "Line Plan Waypoints (DMM)"
                        f.write(f"\n{dmm_heading}\n")
                        f.write("-" * len(dmm_heading) + "\n")
                        for i, (lat, lon) in enumerate(self.line_planning_points):
                            f.write(f"WP{i+1}: {decimal_degrees_to_ddm(lat, True)}, {decimal_degrees_to_ddm(lon, False)}\n")
                        ddd_heading = "Line Plan Waypoints (DDD)"
                        f.write(f"\n{ddd_heading}\n")
                        f.write("-" * len(ddd_heading) + "\n")
                        for i, (lat, lon) in enumerate(self.line_planning_points):
                            f.write(f"WP{i+1}: {lat:.6f}, {lon:.6f}\n")
            else:
                with open(stats_file_path, 'w') as f:
                    f.write("Line planning info.\nNo statistics available for this export.\n")
            params_json_path = os.path.join(export_dir, f"{export_name}_params.json")
            export_utils.remove_export_file(params_json_path)
            try:
                try:
                    line_speed = (
                        float(self.line_survey_speed_entry.text())
                        if hasattr(self, "line_survey_speed_entry") and self.line_survey_speed_entry.text()
                        else 8.0
                    )
                except (ValueError, TypeError):
                    line_speed = 8.0
                params_payload = {
                    "survey_speed": line_speed,
                    "geotiff_path": params_geotiff_path,
                    "geotiff_nan_value": float(getattr(self, "geotiff_nan_value", -99999.0)),
                    "show_contours_var": bool(getattr(self, "show_contours_var", False)),
                    "contour_interval_m": (
                        float(self.contour_interval_entry.text())
                        if hasattr(self, "contour_interval_entry") and self.contour_interval_entry.text()
                        else 200.0
                    ),
                    "visualization_shapefile_paths": list(
                        getattr(self, "visualization_shapefile_paths", []) or []
                    ),
                }
                if hasattr(self, "_stamp_topography_export_path"):
                    self._stamp_topography_export_path(params_payload, export_dir)
                self._add_geotiff_viz_params_to_params(params_payload)
                with open(params_json_path, "w", encoding="utf-8") as f:
                    json.dump(params_payload, f, indent=2)
            except Exception:
                params_json_path = None
            success_msg = f"Line exported successfully to:\n- {os.path.basename(geojson_file_path)}\n"
            if export_text_csv:
                success_msg += f"- {os.path.basename(csv_file_path)}\n"
                success_msg += f"- {os.path.basename(ddm_file_path)}\n"
                success_msg += f"- {os.path.basename(dms_file_path)}\n"
            if export_text_txt:
                success_msg += f"- {os.path.basename(txt_file_path)}\n"
                success_msg += f"- {os.path.basename(ddm_txt_file_path)}\n"
                success_msg += f"- {os.path.basename(dms_txt_file_path)}\n"
            if shapefile_path:
                success_msg += f"- {os.path.basename(shapefile_path)} (and associated files)\n"
            if lnw_file_path:
                success_msg += f"- {os.path.basename(lnw_file_path)}\n"
            if export_sis:
                success_msg += f"- {os.path.basename(sis_file_path)}\n"
            if gpx_written:
                success_msg += f"- {os.path.basename(gpx_file_path)}\n"
            if kml_written:
                success_msg += f"- {os.path.basename(kml_file_path)}\n"
            if gpx_lineplan_written:
                success_msg += f"- {os.path.basename(gpx_lineplan_path)}\n"
            if export_map_png:
                for bn in self._map_png_export_basenames(map_png_path):
                    success_msg += f"- {bn}\n"
            if profile_png_path:
                for bn in self._profile_png_export_basenames(profile_png_path):
                    success_msg += f"- {bn}\n"
            if profile_csv_path:
                success_msg += f"- {os.path.basename(profile_csv_path)}\n"
            success_msg += f"- {os.path.basename(stats_file_path)}\n"
            if params_json_path:
                success_msg += f"- {os.path.basename(params_json_path)}\n"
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
            _add_status(shapefile_path)
            _add_status(lnw_file_path)
            if export_sis:
                _add_status(sis_file_path)
            if gpx_written:
                _add_status(gpx_file_path)
            if kml_written:
                _add_status(kml_file_path)
            if gpx_lineplan_written:
                _add_status(gpx_lineplan_path)
            if export_map_png:
                _add_status(map_png_path)
            _add_status(profile_png_path)
            _add_status(profile_csv_path)
            _add_status(stats_file_path)
            _add_status(params_json_path)
            if exported_geotiff_path:
                _add_status(exported_geotiff_path)
            if status_lines:
                self.set_line_info_text(
                    "Line export results:\n" + "\n".join(status_lines),
                    append=True,
                )

            self.set_line_info_text(success_msg, append=False)
        except Exception as e:
            self.set_line_info_text(f"Failed to export drawn line: {e}")

    def _download_and_load_gmrt_after_line_import(self):
        """Compute extent from line plan points (with buffer), then use GMRT mixin to download and load."""
        if not getattr(self, "line_planning_points", None) or len(self.line_planning_points) < 2:
            self._show_message("warning", "GMRT Download", "No line plan points to compute extent.")
            return
        west, east, south, north = self._gmrt_download_extent_from_points(
            self.line_planning_points, prefix="line_plan"
        )
        split_topo_depths = self._gmrt_split_topo_depths_for_prefix("line_plan")
        self._download_gmrt_and_load(
            west, east, south, north,
            resolution=self._gmrt_import_resolution_meters("line_plan"),
            layer="topo",
            default_filename_prefix="GMRT_Bathy",
            log_func=lambda msg, append=True: self.set_line_info_text(msg, append=append),
            default_directory=getattr(self, "last_line_import_dir", None),
            split_topo_depths=split_topo_depths,
            gmrt_button=self._active_import_button(),
        )

    def _parse_gpx_file_as_polyline(self, file_path):
        """Parse GPX tracks/routes into one polyline in file order."""
        try:
            tree = ET.parse(file_path)
            root = tree.getroot()
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return None

        points = []

        def append_point(lat, lon):
            pt = (lat, lon)
            if not points or points[-1] != pt:
                points.append(pt)

        for trk in root.findall('.//{*}trk'):
            for seg in trk.findall('{*}trkseg'):
                for trkpt in seg.findall('{*}trkpt'):
                    try:
                        lat = float(trkpt.attrib.get('lat'))
                        lon = float(trkpt.attrib.get('lon'))
                    except (TypeError, ValueError):
                        continue
                    append_point(lat, lon)

        for rte in root.findall('.//{*}rte'):
            for rtept in rte.findall('{*}rtept'):
                try:
                    lat = float(rtept.attrib.get('lat'))
                    lon = float(rtept.attrib.get('lon'))
                except (TypeError, ValueError):
                    continue
                append_point(lat, lon)

        return points if len(points) >= 2 else None

    def _import_drawn_line(self):
        # If a GMRT download kicked off by a previous import is still in flight,
        # the import button is showing "Downloading GMRT" -- a click means "cancel".
        if hasattr(self, "_gmrt_is_downloading") and self._gmrt_is_downloading():
            self._gmrt_cancel_active_download()
            return
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select Line Plan File to Import", self.last_line_import_dir,
            "Known Line Plan Files (*_DMS.txt *_DMM.txt *_DDD.txt *.lnw *_DDD.csv *_DMM.csv *_DMS.csv *.csv *.geojson *.json *.gpx *.shp *.gpkg);;"
            "Decimal Degrees (*_DDD.txt);;Degrees Minutes Seconds (*_DMS.txt);;Degrees Decimal Minutes (*_DMM.txt);;"
            "Hypack LNW (*.lnw);;Shapefile (*.shp);;GeoPackage (*.gpkg);;Decimal Degree CSV (*_DDD.csv);;DMM CSV (*_DMM.csv);;DMS CSV (*_DMS.csv);;CSV (*.csv);;GeoJSON (*.geojson);;JSON (*.json);;GPX (*.gpx);;All files (*.*)")
        if not file_path:
            return
        import_dir = os.path.dirname(file_path)
        if import_dir and os.path.isdir(import_dir):
            self.last_line_import_dir = import_dir
            self._save_last_line_import_dir()
        try:
            self.line_planning_points = []
            file_ext = os.path.splitext(file_path)[1].lower()
            file_basename = os.path.basename(file_path)
            file_processed = False
            # Optional sidecar metadata exported by this app (contains GeoTIFF path + NaN cutoff).
            base_name = os.path.splitext(os.path.basename(file_path))[0]
            dir_name = os.path.dirname(file_path)
            metadata_path = None
            sidecar_params = None
            base_name_candidates = [base_name]
            for suffix in ("_DDD", "_DMM", "_DMS", "_DD", "_DM"):
                if base_name.endswith(suffix):
                    base_name_candidates.append(base_name[: -len(suffix)])
            for candidate in base_name_candidates:
                metadata_path = os.path.join(dir_name, f"{candidate}_params.json")
                if not os.path.exists(metadata_path):
                    continue
                try:
                    with open(metadata_path, "r", encoding="utf-8") as pf:
                        sidecar_params = json.load(pf)
                    if not isinstance(sidecar_params, dict):
                        sidecar_params = None
                    break
                except Exception:
                    sidecar_params = None

            # Single polyline: points in file order, no assignment dialog
            if file_basename.lower().endswith('_ddd.txt') and hasattr(self, '_parse_ddd_txt_file_as_polyline'):
                points = self._parse_ddd_txt_file_as_polyline(file_path)
                if points is not None:
                    self.line_planning_points = points
                    file_processed = True
            elif file_basename.lower().endswith('_dms.txt') and hasattr(self, '_parse_dms_txt_file_as_polyline'):
                points = self._parse_dms_txt_file_as_polyline(file_path)
                if points is not None:
                    self.line_planning_points = points
                    file_processed = True
            elif file_basename.lower().endswith('_dmm.txt') and hasattr(self, '_parse_dmm_txt_file_as_polyline'):
                points = self._parse_dmm_txt_file_as_polyline(file_path)
                if points is not None:
                    self.line_planning_points = points
                    file_processed = True
            elif file_ext == '.lnw' and UTMZoneDialog is not None and hasattr(self, '_parse_lnw_file_as_polyline'):
                utm_dialog = UTMZoneDialog.for_file(self, file_path)
                if utm_dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                utm_zone, hemisphere = utm_dialog.get_utm_info()
                points = self._parse_lnw_file_as_polyline(file_path, utm_zone, hemisphere)
                if points is not None:
                    self.line_planning_points = points
                    file_processed = True
            elif file_ext == '.gpx':
                points = self._parse_gpx_file_as_polyline(file_path)
                if points is not None:
                    self.line_planning_points = points
                    file_processed = True
            elif file_ext in ('.shp', '.gpkg') and hasattr(self, '_parse_vector_file_as_polyline'):
                points = self._parse_vector_file_as_polyline(file_path)
                if points is not None:
                    self.line_planning_points = points
                    file_processed = True

            if not file_processed and file_ext == '.csv':
                with open(file_path, 'r', encoding='utf-8') as csvfile:
                    csv_reader = csv.DictReader(csvfile)
                    for row in csv_reader:
                        try:
                            lat, lon = lat_lon_decimal_from_survey_csv_row(row)
                            self.line_planning_points.append((lat, lon))
                        except (ValueError, TypeError):
                            continue
                file_processed = True
            elif not file_processed and file_ext in ['.geojson', '.json']:
                with open(file_path, 'r', encoding='utf-8') as f:
                    geojson_data = json.load(f)
                features = geojson_data.get('features', []) if geojson_data.get('type') == 'FeatureCollection' else [geojson_data] if geojson_data.get('type') == 'Feature' else []
                imported_geotiff_path = None
                imported_nan_cutoff = None
                imported_topo_path = None
                if geojson_data.get('type') == 'FeatureCollection':
                    collection_props = geojson_data.get('properties') or {}
                    imported_geotiff_path = collection_props.get('geotiff_path')
                    imported_nan_cutoff = collection_props.get('geotiff_nan_value')
                    imported_topo_path = collection_props.get('topography_geotiff_path')
                    if hasattr(self, "_apply_layer_visibility_from_document"):
                        self._apply_layer_visibility_from_document(collection_props, overview=False)
                imported_survey_speed = None
                for feature in features:
                    if feature.get('type') != 'Feature':
                        continue
                    geometry = feature.get('geometry', {})
                    if geometry.get('type') != 'LineString':
                        continue
                    if imported_survey_speed is None:
                        props = feature.get('properties') or {}
                        if imported_geotiff_path is None:
                            imported_geotiff_path = props.get('geotiff_path')
                        if imported_topo_path is None:
                            imported_topo_path = props.get('topography_geotiff_path')
                        if imported_nan_cutoff is None:
                            imported_nan_cutoff = props.get('geotiff_nan_value')
                        for _key in ('survey_speed', 'speed_knots', 'surveySpeed', 'speedKnots'):
                            val = props.get(_key)
                            if val is not None:
                                try:
                                    imported_survey_speed = float(val)
                                    break
                                except (TypeError, ValueError):
                                    pass
                    for coord in geometry.get('coordinates', []):
                        if len(coord) >= 2:
                            self.line_planning_points.append((coord[1], coord[0]))
                if imported_geotiff_path and hasattr(self, "_resolve_import_sidecar_path"):
                    imported_geotiff_path = self._resolve_import_sidecar_path(
                        imported_geotiff_path, dir_name
                    )
                if imported_survey_speed is not None and hasattr(self, 'line_survey_speed_entry'):
                    self.line_survey_speed_entry.setText(str(imported_survey_speed))
                if imported_nan_cutoff is not None and hasattr(self, '_set_geotiff_nan_cutoff'):
                    self._set_geotiff_nan_cutoff(imported_nan_cutoff, update_entry=True)
                if imported_geotiff_path and hasattr(self, '_load_geotiff_from_path'):
                    if os.path.exists(imported_geotiff_path):
                        self._load_geotiff_from_path(imported_geotiff_path)
                    else:
                        self.set_line_info_text(f"Saved GeoTIFF not found: {imported_geotiff_path}. Continuing without GeoTIFF.", append=True)
                if hasattr(self, "_maybe_load_topography_geotiff"):
                    self._maybe_load_topography_geotiff(imported_topo_path, dir_name)
                file_processed = True

            if not file_processed:
                self._show_message("error", "Import Error", f"Unsupported file format: {file_ext}")
                return
            if len(self.line_planning_points) < 2:
                self._show_message("warning", "Import Warning", "Line plan must have at least 2 points.")
                self.line_planning_points = []
                return

            # Restore GeoTIFF + NaN cutoff from exported sidecar (so bathymetry filtering matches export).
            if sidecar_params:
                try:
                    nan_cutoff = sidecar_params.get("geotiff_nan_value")
                    if nan_cutoff is not None and hasattr(self, "_set_geotiff_nan_cutoff"):
                        self._set_geotiff_nan_cutoff(nan_cutoff, update_entry=True)
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
                try:
                    if "show_contours_var" in sidecar_params:
                        self.show_contours_var = bool(sidecar_params.get("show_contours_var"))
                        if hasattr(self, "show_contours_checkbox"):
                            self.show_contours_checkbox.blockSignals(True)
                            self.show_contours_checkbox.setChecked(self.show_contours_var)
                            self.show_contours_checkbox.blockSignals(False)
                    if sidecar_params.get("contour_interval_m") is not None and hasattr(self, "contour_interval_entry"):
                        self.contour_interval_entry.setText(f"{float(sidecar_params.get('contour_interval_m')):g}")
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
                self._apply_geotiff_viz_params_from_params(sidecar_params)
                try:
                    gtp = sidecar_params.get("geotiff_path")
                    if gtp and hasattr(self, "_resolve_import_sidecar_path"):
                        gtp = self._resolve_import_sidecar_path(gtp, dir_name)
                    if gtp and hasattr(self, "_load_geotiff_from_path") and os.path.exists(gtp):
                        self._load_geotiff_from_path(gtp)
                    if hasattr(self, "_maybe_load_topography_geotiff"):
                        self._maybe_load_topography_geotiff(
                            sidecar_params.get("topography_geotiff_path"), dir_name
                        )
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            if hasattr(self, 'line_export_name_entry'):
                file_basename = os.path.splitext(os.path.basename(file_path))[0]
                for suffix in ['_DDD', '_DMM', '_DM', '_DD', '_DMS', '.geojson', '.shp', '.lnw', '.gpx']:
                    if file_basename.endswith(suffix):
                        file_basename = file_basename[:-len(suffix)]
                self.line_export_name_entry.setText(file_basename)
            self._update_line_planning_button_states()
            self._plot_survey_plan(preserve_view_limits=True)
            if (getattr(self, "line_planning_points", None)
                    and len(self.line_planning_points) >= 2
                    and hasattr(self, "_zoom_to_line")):
                self._zoom_to_line()
            try:
                self._last_user_xlim = self.ax.get_xlim()
                self._last_user_ylim = self.ax.get_ylim()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            # Match manual draw: profile is not updated inside _plot_survey_plan
            if hasattr(self, '_draw_current_profile'):
                self._draw_current_profile()
            self.set_line_info_text(f"Successfully imported line plan with {len(self.line_planning_points)} points.")
            if hasattr(self, 'line_start_draw_btn') and len(self.line_planning_points) >= 2:
                self.line_start_draw_btn.setStyleSheet("")
            imported_geotiff_path = None
            if sidecar_params and isinstance(sidecar_params, dict):
                imported_geotiff_path = sidecar_params.get("geotiff_path")
                if imported_geotiff_path and hasattr(self, "_resolve_import_sidecar_path"):
                    imported_geotiff_path = self._resolve_import_sidecar_path(
                        imported_geotiff_path, dir_name
                    )
            self._maybe_prompt_gmrt_download_after_import(
                geotiff_path=imported_geotiff_path,
                download_callback=self._download_and_load_gmrt_after_line_import,
            )
        except Exception as e:
            self._show_message("error", "Import Error", f"Failed to import line plan: {e}")

    def _on_line_planning_motion(self, event):
        """Handle mouse motion in line planning mode (temp line and info). Used by _on_mouse_motion."""
        if not (hasattr(self, 'line_planning_mode') and self.line_planning_mode):
            return
        if len(self.line_planning_points) < 1:
            return
        lats = [p[0] for p in self.line_planning_points] + [event.ydata]
        lons = [p[1] for p in self.line_planning_points] + [event.xdata]
        if event.ydata is None or event.xdata is None:
            return
        temp_line = getattr(self, "line_planning_temp_line", None)
        if temp_line is not None and getattr(temp_line, "axes", None) is not None:
            temp_line.set_data(lons, lats)
        else:
            self.line_planning_temp_line, = self.ax.plot(lons, lats, color='orange', linewidth=2, linestyle='--', alpha=0.7)
        if hasattr(self, 'geotiff_data_array') and self.geotiff_data_array is not None:
            geod = pyproj.Geod(ellps="WGS84")
            total_length_m = 0.0
            for i in range(1, len(lats)):
                _, _, seg_length = geod.inv(lons[i-1], lats[i-1], lons[i], lats[i])
                total_length_m += seg_length
            total_length_nm = total_length_m / 1852.0
            try:
                speed_knots = float(self.line_survey_speed_entry.text()) if hasattr(self, 'line_survey_speed_entry') and self.line_survey_speed_entry.text() else 8.0
            except Exception:
                speed_knots = 8.0
            speed_m_per_h = speed_knots * 1852
            time_hours = total_length_m / speed_m_per_h if speed_m_per_h > 0 else 0
            time_minutes = time_hours * 60
            elevation, slope = self._calculate_slope_at_point(event.ydata, event.xdata)
            try:
                depth_str = f"{abs(elevation):.1f} m" if elevation is not None and not np.isnan(elevation) else "-"
                slope_str = f"{slope:.1f}°" if slope is not None and not np.isnan(slope) else "-"
            except Exception:
                depth_str = "-"
                slope_str = "-"
            info_str = f"Depth: {depth_str}\nSlope: {slope_str}\nLine Length: {total_length_m:.1f} m\nLine Length: {total_length_nm:.3f} nm\nSurvey Time: {time_minutes:.1f} min"
            if hasattr(self, 'mouse_hover_info_text') and self.mouse_hover_info_text is not None:
                self.mouse_hover_info_text.set_text(info_str)
                self.mouse_hover_info_text.set_visible(True)
            else:
                self.mouse_hover_info_text = self.ax.text(0.02, 0.98, info_str, transform=self.ax.transAxes, fontsize=9, va='top', ha='left', bbox=dict(boxstyle='round', facecolor='orange', alpha=0.8), zorder=13)
        self.canvas.draw_idle()

    def _update_line_planning_button_states(self):
        has_points = hasattr(self, 'line_planning_points') and len(self.line_planning_points) >= 1
        has_line_planning = hasattr(self, 'line_planning_points') and len(self.line_planning_points) >= 2
        if hasattr(self, 'line_edit_btn'):
            self.line_edit_btn.setEnabled(has_line_planning)
        if hasattr(self, 'line_add_waypoint_btn'):
            self.line_add_waypoint_btn.setEnabled(has_line_planning)
        if hasattr(self, 'line_remove_waypoint_btn'):
            self.line_remove_waypoint_btn.setEnabled(has_points)
        if hasattr(self, 'line_reverse_direction_btn'):
            self.line_reverse_direction_btn.setEnabled(has_line_planning)

    def _on_reverse_line_planning_direction_clicked(self):
        """Flip start and end of the line planning polyline (reverse point order)."""
        if not getattr(self, 'line_planning_points', None) or len(self.line_planning_points) < 2:
            self._show_message("info", "Reverse Line Direction", "Draw a line with at least two points first.")
            return
        if getattr(self, 'edit_line_planning_mode', False):
            self._toggle_edit_line_planning_mode()
        self.line_planning_points = list(reversed(self.line_planning_points))
        self._plot_survey_plan(preserve_view_limits=True)
        if hasattr(self, '_draw_line_planning_profile'):
            self._draw_line_planning_profile()
        self._update_line_planning_button_states()
        self.set_line_info_text("Line direction reversed (start and end swapped).", append=False)

    def _toggle_edit_line_planning_mode(self):
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot edit line planning.")
            return
        if self.geotiff_dataset_original is None:
            self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first to edit line planning.")
            return
        if len(self.line_planning_points) < 2:
            self._show_message("warning", "No Line Planning", "Draw a line planning route first before editing it.")
            return
        self.edit_line_planning_mode = not self.edit_line_planning_mode
        if self.edit_line_planning_mode:
            self.line_planning_handles = []
            for i, (lat, lon) in enumerate(self.line_planning_points):
                color = 'red' if i == 0 else 'blue' if i == len(self.line_planning_points) - 1 else 'green'
                handle = self.ax.scatter([lon], [lat], color=color, s=100, marker='o', edgecolors='black', linewidth=2, zorder=10, picker=5)
                self.line_planning_handles.append(handle)
            self.line_planning_pick_cid = self.canvas.mpl_connect('pick_event', self._on_line_planning_handle_pick)
            self.line_planning_motion_cid = self.canvas.mpl_connect('motion_notify_event', self._on_line_planning_handle_motion)
            self.line_planning_release_cid = self.canvas.mpl_connect('button_release_event', self._on_line_planning_handle_release)
            self.line_edit_btn.setText("Click to Stop Editing Line Planning")
            self.canvas_widget.setCursor(Qt.CursorShape.SizeAllCursor)
            self.set_line_info_text("You can drag the red (start), green (waypoints), and blue (end) points to edit the line planning route.")
            self._publish_drag_handles()
        else:
            if self.line_planning_handles:
                self._plot_survey_plan(preserve_view_limits=True)
                self.line_planning_handles = []
            if hasattr(self, 'line_planning_pick_cid'):
                self.canvas.mpl_disconnect(self.line_planning_pick_cid)
            if hasattr(self, 'line_planning_motion_cid'):
                self.canvas.mpl_disconnect(self.line_planning_motion_cid)
            if hasattr(self, 'line_planning_release_cid'):
                self.canvas.mpl_disconnect(self.line_planning_release_cid)
            self.line_edit_btn.setText("Edit Line Planning")
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            self.dragging_line_planning_handle = None
            self._plot_survey_plan(preserve_view_limits=True)
            self._draw_line_planning_profile()
            try:
                geod = pyproj.Geod(ellps="WGS84")
                num_segments = len(self.line_planning_points) - 1
                total_length_m = 0.0
                for i in range(1, len(self.line_planning_points)):
                    lat1, lon1 = self.line_planning_points[i-1]
                    lat2, lon2 = self.line_planning_points[i]
                    _, _, d = geod.inv(lon1, lat1, lon2, lat2)
                    total_length_m += d
                try:
                    speed_knots = float(self.line_survey_speed_entry.text())
                except Exception:
                    speed_knots = 8.0
                speed_m_per_h = speed_knots * 1852
                time_hours = total_length_m / speed_m_per_h if speed_m_per_h > 0 else 0
                time_minutes = time_hours * 60
                summary = (f"Updated Line Planning Summary:\nSegments: {num_segments}\nTotal Length: {total_length_m:.1f} m\nTotal Length: {total_length_m/1000:.3f} km\nTotal Length: {total_length_m/1852:.3f} nautical miles\nTime to Run: {time_minutes:.1f} min\nTime to Run: {time_hours:.2f} hr")
                self.set_line_info_text(summary)
            except Exception as e:
                self.set_line_info_text(f"Error calculating updated line planning summary: {e}")

    def _on_line_planning_handle_pick(self, event):
        if not self.edit_line_planning_mode or event.mouseevent.button != 1:
            return
        for i, handle in enumerate(self.line_planning_handles):
            if event.artist == handle:
                self.dragging_line_planning_handle = i
                break

    def _on_line_planning_handle_motion(self, event):
        if not self.edit_line_planning_mode or self.dragging_line_planning_handle is None or event.inaxes != self.ax or event.xdata is None or event.ydata is None:
            return
        handle_idx = self.dragging_line_planning_handle
        if handle_idx < len(self.line_planning_handles) and self.line_planning_handles[handle_idx] is not None:
            self.line_planning_handles[handle_idx].set_offsets([[event.xdata, event.ydata]])
            self.line_planning_points[handle_idx] = (event.ydata, event.xdata)
        if hasattr(self, 'line_planning_edit_line') and self.line_planning_edit_line is not None:
            lats = [p[0] for p in self.line_planning_points]
            lons = [p[1] for p in self.line_planning_points]
            self.line_planning_edit_line.set_data(lons, lats)
        else:
            lats = [p[0] for p in self.line_planning_points]
            lons = [p[1] for p in self.line_planning_points]
            self.line_planning_edit_line, = self.ax.plot(lons, lats, color='orange', linewidth=2, zorder=9)
        self.canvas.draw_idle()

    def _on_line_planning_handle_release(self, event):
        if not self.edit_line_planning_mode:
            return
        if self.dragging_line_planning_handle is not None:
            if hasattr(self, 'line_planning_edit_line') and self.line_planning_edit_line is not None:
                self.line_planning_edit_line.remove()
                self.line_planning_edit_line = None
            self._plot_survey_plan(preserve_view_limits=True)
            self.line_planning_handles = []
            for i, (lat, lon) in enumerate(self.line_planning_points):
                color = 'red' if i == 0 else 'blue' if i == len(self.line_planning_points) - 1 else 'green'
                handle = self.ax.scatter([lon], [lat], color=color, s=100, marker='o', edgecolors='black', linewidth=2, zorder=10, picker=5)
                self.line_planning_handles.append(handle)
            self.dragging_line_planning_handle = None
            self._publish_drag_handles()
            if hasattr(self, "_update_line_info_depth_labels"):
                self._update_line_info_depth_labels()

    def _reset_line_planning_tab(self):
        self.line_planning_points = []
        self.line_planning_mode = False
        self.add_line_waypoint_mode = False
        self.remove_line_waypoint_mode = False
        self.edit_line_planning_mode = False
        if hasattr(self, 'line_planning_line') and self.line_planning_line is not None:
            self.line_planning_line.remove()
            self.line_planning_line = None
        if hasattr(self, 'line_planning_temp_line') and self.line_planning_temp_line is not None:
            self.line_planning_temp_line.remove()
            self.line_planning_temp_line = None
        if hasattr(self, 'line_planning_edit_line') and self.line_planning_edit_line is not None:
            self.line_planning_edit_line.remove()
            self.line_planning_edit_line = None
        if hasattr(self, 'line_planning_info_text') and self.line_planning_info_text is not None:
            self.line_planning_info_text.set_visible(False)
            self.line_planning_info_text = None
        self.line_planning_handles = []
        self.dragging_line_planning_handle = None
        if hasattr(self, 'line_survey_speed_entry'):
            self.line_survey_speed_entry.clear()
            self.line_survey_speed_entry.setText("8")
        if hasattr(self, 'line_start_draw_btn'):
            self.line_start_draw_btn.setText("Start Drawing Line")
        if hasattr(self, 'line_edit_btn'):
            self.line_edit_btn.setEnabled(False)
        if hasattr(self, 'line_remove_waypoint_btn'):
            self.line_remove_waypoint_btn.setEnabled(False)
            self.line_remove_waypoint_btn.setText("Remove Waypoint")
        if hasattr(self, 'line_add_waypoint_btn'):
            self.line_add_waypoint_btn.setEnabled(False)
            self.line_add_waypoint_btn.setText("Add Waypoint")
        if hasattr(self, 'canvas_widget'):
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
        self._update_line_planning_button_states()
        self._plot_survey_plan(preserve_view_limits=True)
        if hasattr(self, "_update_line_info_depth_labels"):
            self._update_line_info_depth_labels()

    _LINE_PLAN_PROFILE_SEG_SAMPLES = 50

    def _line_plan_profile_arrays(self, points=None):
        """Return (dists, elevations, slopes, waypoint_distances) along sampled polyline, or None.

        Sampling matches ``_draw_line_planning_profile`` (geodesic distance, GeoTIFF / fallback).
        ``points`` defaults to the line-plan polyline.
        """
        if points is None:
            points = getattr(self, "line_planning_points", None)
        points = list(points or [])
        if len(points) < 2:
            return None
        if pyproj is None:
            return None
        nseg = self._LINE_PLAN_PROFILE_SEG_SAMPLES
        geod = pyproj.Geod(ellps="WGS84")
        lats, lons, dists = [], [], [0.0]
        total_dist = 0.0
        waypoint_distances = [0.0]
        for i in range(1, len(points)):
            lat1, lon1 = points[i - 1]
            lat2, lon2 = points[i]
            seg_lats = np.linspace(lat1, lat2, nseg)
            seg_lons = np.linspace(lon1, lon2, nseg)
            if i == 1:
                lats.extend(seg_lats)
                lons.extend(seg_lons)
            else:
                lats.extend(seg_lats[1:])
                lons.extend(seg_lons[1:])
            for j in range(1, nseg):
                _, _, d = geod.inv(seg_lons[j - 1], seg_lats[j - 1], seg_lons[j], seg_lats[j])
                if not np.isnan(d) and not np.isinf(d):
                    total_dist += d
                dists.append(total_dist)
            waypoint_distances.append(total_dist)
        lats = np.array(lats)
        lons = np.array(lons)
        dists = np.array(dists)
        self._last_profile_sample_lats = lats
        self._last_profile_sample_lons = lons
        elevations, slopes, _ = self._get_profile_data_from_geotiff(lats, lons)
        if elevations is None:
            if self.geotiff_data_array is None or self.geotiff_extent is None:
                return None
            left, right, bottom, top = tuple(self.geotiff_extent)
            nrows, ncols = self.geotiff_data_array.shape
            rows = ((top - lats) / (top - bottom) * (nrows - 1)).clip(0, nrows - 1)
            cols = ((lons - left) / (right - left) * (ncols - 1)).clip(0, ncols - 1)
            elevations, slopes = [], []
            for r, c in zip(rows, cols):
                ir, ic = int(round(r)), int(round(c))
                elev = self.geotiff_data_array[ir, ic]
                elevations.append(elev)
                slope = np.nan
                if 0 < ir < nrows - 1 and 0 < ic < ncols - 1:
                    center_lat_geotiff = (self.geotiff_extent[2] + self.geotiff_extent[3]) / 2
                    m_per_deg_lat, m_per_deg_lon = 111320.0, 111320.0 * np.cos(np.radians(center_lat_geotiff))
                    res_lat_deg = (self.geotiff_extent[3] - self.geotiff_extent[2]) / nrows
                    res_lon_deg = (self.geotiff_extent[1] - self.geotiff_extent[0]) / ncols
                    dx_m, dy_m = res_lon_deg * m_per_deg_lon, res_lat_deg * m_per_deg_lat
                    window = self.geotiff_data_array[ir - 1 : ir + 2, ic - 1 : ic + 2]
                    if window.shape == (3, 3) and not np.all(np.isnan(window)):
                        dz_dy, dz_dx = np.gradient(window, dy_m, dx_m)
                        slope = np.degrees(np.arctan(np.sqrt(dz_dx[1, 1] ** 2 + dz_dy[1, 1] ** 2)))
                slopes.append(slope)
            elevations = np.array(elevations)
            slopes = np.array(slopes)
        return dists, elevations, slopes, np.array(waypoint_distances, dtype=float)

    def _line_plan_profile_waypoint_labels(self, dists, waypoint_distances):
        """One label per profile row: ``WP1``… at nearest unused sample to each waypoint distance."""
        n = len(dists)
        labels = [""] * n
        used = set()
        wd_list = list(np.asarray(waypoint_distances, dtype=float).flat)
        for j, wd in enumerate(wd_list):
            err = np.abs(dists - wd)
            order = np.argsort(err)
            for k in order:
                k = int(k)
                if k not in used:
                    labels[k] = f"WP{j + 1}"
                    used.add(k)
                    break
        return labels

    def _line_survey_along_line_stats(self):
        """Shallowest / maximum depth (m) and min / max slope (deg) along the full line survey polyline.

        Uses the same samples as ``_line_plan_profile_arrays`` (geodesic resampling along segments).
        Depth convention matches Pitch Line Info (positive magnitudes from bathy elevations).
        """
        prof = self._line_plan_profile_arrays()
        if prof is None:
            return None
        _dists, elevations, slopes, _wp = prof
        elevations = np.asarray(elevations)
        slopes = np.asarray(slopes, dtype=float)
        if not np.any(~np.isnan(elevations)):
            return None
        min_val = np.nanmin(elevations)
        max_val = np.nanmax(elevations)
        valid_count = int(np.sum(~np.isnan(elevations)))
        slope_min_deg = None
        slope_max_deg = None
        finite_sl = np.isfinite(slopes) & ~np.isnan(slopes)
        if np.any(finite_sl):
            slope_min_deg = float(np.min(slopes[finite_sl]))
            slope_max_deg = float(np.max(slopes[finite_sl]))
        return {
            "shallowest": abs(max_val),
            "maximum": abs(min_val),
            "slope_min_deg": slope_min_deg,
            "slope_max_deg": slope_max_deg,
            "valid_count": valid_count,
        }

    def _format_line_survey_info_text(self, pd):
        """Human-readable block for Survey Info and *_info.txt (matches Line Info groupbox)."""
        if pd is None:
            return ""
        smin = f"{pd['slope_min_deg']:.2f}" if pd["slope_min_deg"] is not None else "-"
        smax = f"{pd['slope_max_deg']:.2f}" if pd["slope_max_deg"] is not None else "-"
        return (
            "Along-line bathymetry profile samples\n"
            f"Shallowest Depth (m): {pd['shallowest']:.2f}  Maximum Depth (m): {pd['maximum']:.2f}\n"
            f"Minimum Slope (deg): {smin}  Maximum Slope (deg): {smax}\n"
            f"({pd['valid_count']} samples)\n"
        )

    def _update_line_info_depth_labels(self):
        """Refresh Line Info: depth extremes and slope range along the full line."""
        if not hasattr(self, "line_shallowest_depth_label"):
            return
        pd = self._line_survey_along_line_stats()
        if pd is not None:
            self.line_shallowest_depth_label.setText(f"{pd['shallowest']:.2f}")
            self.line_max_depth_label.setText(f"{pd['maximum']:.2f}")
            if hasattr(self, "line_min_slope_label"):
                self.line_min_slope_label.setText(
                    f"{pd['slope_min_deg']:.2f}" if pd["slope_min_deg"] is not None else "-"
                )
            if hasattr(self, "line_max_slope_label"):
                self.line_max_slope_label.setText(
                    f"{pd['slope_max_deg']:.2f}" if pd["slope_max_deg"] is not None else "-"
                )
        else:
            self.line_shallowest_depth_label.setText("-")
            self.line_max_depth_label.setText("-")
            if hasattr(self, "line_min_slope_label"):
                self.line_min_slope_label.setText("-")
            if hasattr(self, "line_max_slope_label"):
                self.line_max_slope_label.setText("-")

    def _on_geotiff_loaded_line_info_depth(self):
        """After bathymetry loads or reloads, refresh Line Info depths if a line plan exists."""
        if hasattr(self, "_update_line_info_depth_labels"):
            self._update_line_info_depth_labels()

    def _draw_line_planning_profile(self):
        try:
            self.profile_ax.clear()
            for ax in self.profile_fig.get_axes():
                if ax != self.profile_ax:
                    ax.remove()
            self.profile_ax.set_title("Line Planning Elevation Profile", fontsize=8)
            self.profile_ax.set_xlabel("Distance (m)", fontsize=8)
            self.profile_ax.set_ylabel("Elevation (m)", fontsize=8)
            self.profile_ax.tick_params(axis='both', which='major', labelsize=7)
            slope_ax = None
            if not (hasattr(self, 'line_planning_points') and len(self.line_planning_points) >= 2):
                self.profile_fig.tight_layout(pad=1.0)
                if hasattr(self, 'profile_canvas'):
                    self.profile_canvas.draw_idle()
                self._clear_profile_track()
                return
            prof = self._line_plan_profile_arrays()
            if prof is None:
                self.profile_fig.tight_layout(pad=1.0)
                if hasattr(self, 'profile_canvas'):
                    self.profile_canvas.draw_idle()
                self._clear_profile_track()
                return
            dists, elevations, slopes, waypoint_distances = prof
            self.profile_ax.plot(dists, elevations, color='orange', lw=1, label='Elevation')
            waypoint_elevations = []
            for wd in waypoint_distances:
                k = int(np.argmin(np.abs(dists - wd)))
                waypoint_elevations.append(elevations[k])
            self.profile_ax.plot(waypoint_distances, waypoint_elevations, 'o', color='orange', markersize=6, label='Waypoints')
            if self._show_slope_on_profile() and np.any(~np.isnan(slopes)):
                slope_ax = self.profile_ax.twinx()
                slope_ax.plot(dists, slopes, color='teal', lw=1, linestyle='--', label='Slope (deg)')
                slope_ax.set_ylabel('Slope (deg)', fontsize=8)
                slope_ax.tick_params(axis='y', labelsize=7)
                slope_ax.grid(False)
            if len(dists) > 0 and not (np.isnan(dists[0]) or np.isinf(dists[0]) or np.isnan(dists[-1]) or np.isinf(dists[-1])):
                self.profile_ax.set_xlim(dists[0], dists[-1])
            if np.any(~np.isnan(elevations)):
                self.profile_ax.set_ylim(np.nanmin(elevations), np.nanmax(elevations))
            if slope_ax and np.any(~np.isnan(slopes)):
                slope_ax.set_ylim(0, np.nanmax(slopes[~np.isnan(slopes)]) * 1.1)
            handles, labels = self.profile_ax.get_legend_handles_labels()
            if slope_ax:
                slope_handles, slope_labels = slope_ax.get_legend_handles_labels()
                handles.extend(slope_handles)
                labels.extend(slope_labels)
            if handles:
                self.profile_ax.legend(handles, labels, fontsize=10, loc='upper right')
            self._remember_profile_track(
                dists,
                self._last_profile_sample_lats,
                self._last_profile_sample_lons,
                elevations,
                slopes,
            )
            self.profile_fig.tight_layout(pad=1.0)
            self.profile_canvas.draw_idle()
        finally:
            self._update_line_info_depth_labels()

    def _calculate_line_planning_statistics(self):
        if not self.line_planning_points or len(self.line_planning_points) < 2:
            return None
        try:
            if pyproj is not None:
                geod = pyproj.Geod(ellps="WGS84")
                total_distance = 0.0
                segment_distances = []
                for i in range(len(self.line_planning_points) - 1):
                    lat1, lon1 = self.line_planning_points[i]
                    lat2, lon2 = self.line_planning_points[i + 1]
                    fwd_az, back_az, dist = geod.inv(lon1, lat1, lon2, lat2)
                    segment_distances.append(dist)
                    total_distance += dist
                if len(self.line_planning_points) >= 2:
                    lat1, lon1 = self.line_planning_points[0]
                    lat2, lon2 = self.line_planning_points[1]
                    fwd_az, back_az, _ = geod.inv(lon1, lat1, lon2, lat2)
                    heading, reciprocal_heading = fwd_az % 360, back_az % 360
                else:
                    heading, reciprocal_heading = 0, 0
                try:
                    speed_knots = float(self.line_survey_speed_entry.text()) if self.line_survey_speed_entry.text() else 8.0
                except Exception:
                    speed_knots = 8.0
                speed_ms = speed_knots * 0.514444
                total_time_seconds = total_distance / speed_ms
                total_time_minutes = total_time_seconds / 60
                total_time_hours = total_time_minutes / 60
                pd_line = self._line_survey_along_line_stats()
                depth_info = self._format_line_survey_info_text(pd_line)
                return {'num_points': len(self.line_planning_points), 'total_distance_m': total_distance, 'total_distance_km': total_distance / 1000, 'total_distance_nm': total_distance / 1852, 'heading': heading, 'reciprocal_heading': reciprocal_heading, 'speed_knots': speed_knots, 'total_time_minutes': total_time_minutes, 'total_time_hours': total_time_hours, 'depth_info': depth_info, 'segment_distances': segment_distances}
            return None
        except Exception as e:
            print(f"Error calculating line planning statistics: {e}")
            return None

    def _show_line_information(self):
        stats = self._calculate_line_planning_statistics()
        if not stats:
            self._show_message("warning", "No Line Data", "No line has been drawn. Please draw a line first.")
            return
        stats_text = "LINE PLANNING STATISTICS\n" + "=" * 30 + "\n\n"
        stats_text += f"Number of Points: {stats['num_points']}\n"
        stats_text += f"Total Distance: {stats['total_distance_m']:.1f} m ({stats['total_distance_km']:.3f} km, {stats['total_distance_nm']:.3f} nm)\n"
        stats_text += f"Survey Speed: {stats['speed_knots']:.1f} knots\n"
        stats_text += f"Estimated Time: {stats['total_time_minutes']:.1f} min ({stats['total_time_hours']:.2f} hr)\n\n"
        if stats['depth_info']:
            stats_text += stats['depth_info']
        if len(stats['segment_distances']) > 1:
            stats_text += "\nSEGMENT DISTANCE AND HEADINGS\n" + "-" * 30 + "\n"
            for i in range(len(self.line_planning_points) - 1):
                lat1, lon1 = self.line_planning_points[i]
                lat2, lon2 = self.line_planning_points[i + 1]
                if pyproj is not None:
                    geod = pyproj.Geod(ellps="WGS84")
                    fwd_az, back_az, dist = geod.inv(lon1, lat1, lon2, lat2)
                    stats_text += f"Segment {i+1}: {dist:.1f} m ({dist/1000:.3f} km, {dist/1852:.3f} nm) - Heading: {fwd_az % 360:.1f}°\n"
                else:
                    stats_text += f"Segment {i+1}: {stats['segment_distances'][i]:.1f} m - Heading: Unable to calculate\n"
        if self.line_planning_points:
            dmm_heading = "Line Plan Waypoints (DMM)"
            stats_text += f"\n{dmm_heading}\n"
            stats_text += "-" * len(dmm_heading) + "\n"
            for i, (lat, lon) in enumerate(self.line_planning_points):
                stats_text += f"WP{i+1}: {decimal_degrees_to_ddm(lat, True)}, {decimal_degrees_to_ddm(lon, False)}\n"
            ddd_heading = "Line Plan Waypoints (DDD)"
            stats_text += f"\n{ddd_heading}\n"
            stats_text += "-" * len(ddd_heading) + "\n"
            for i, (lat, lon) in enumerate(self.line_planning_points):
                stats_text += f"WP{i+1}: {lat:.6f}, {lon:.6f}\n"
        show_statistics_dialog(self, "Survey Info", stats_text)
