"""
GeoTIFF loading, display mode, dynamic resolution, and contour controls.
"""
import logging
import os
import csv
import json
import traceback
import datetime
import re
import time
import xml.etree.ElementTree as ET
import numpy as np
from PyQt6.QtWidgets import (
    QApplication,
    QColorDialog,
    QDialog,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QProgressBar,
    QPushButton,
    QVBoxLayout,
    QWidget,
)
from PyQt6.QtCore import Qt, QTimer
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure

from sat_planner.dyn_vert_exag_dialog import DynVertExagDialog
from sat_planner.constants import (
    DEFAULT_SHADED_RELIEF_CMAP,
    GEOSPATIAL_LIBS_AVAILABLE,
    GMRT_NODATA_VALUE,
    KONGSBERG_DEPTH_MODE_DISPLAY_LABELS,
    REALISTIC_ELEVATION_MAX_M,
    REALISTIC_ELEVATION_MIN_M,
    GRID_VIEW_MARGIN_FACTOR,
    MAX_GRID_LONG_SIDE_PX,
    WORKING_GRID_LONG_SIDE_PX,
    LineString,
    RasterioIOError,
    Resampling,
    Window,
    window_bounds,
    rowcol,
    reproject,
    transform,
    pyproj,
    rasterio,
)
from sat_planner import export_utils
from sat_planner.utils_geo import decimal_degrees_to_ddm
from sat_planner.utils_geo import lat_lon_decimal_from_survey_csv_row
from sat_planner.utils_ui import show_statistics_dialog


logger = logging.getLogger(__name__)


def working_grid_shape(native_rows, native_cols, long_side_px=WORKING_GRID_LONG_SIDE_PX):
    """Fit a grid window to the on-screen pixel budget.

    Returns (rows, cols, downsample_factor). A window already within the
    budget stays at its native cell size so a zoomed-in view keeps real cells.
    """
    native_rows = max(1, int(native_rows))
    native_cols = max(1, int(native_cols))
    budget = max(1, int(long_side_px))
    long_side = max(native_rows, native_cols)
    if long_side <= budget:
        return native_rows, native_cols, 1
    scale = budget / float(long_side)
    out_rows = max(1, int(round(native_rows * scale)))
    out_cols = max(1, int(round(native_cols * scale)))
    shown = max(out_rows, out_cols)
    factor = max(2, int(round(long_side / float(shown))))
    return out_rows, out_cols, factor


def screen_grid_budget(screen_long_px):
    """Longest grid side for a map whose longest side is screen_long_px device pixels."""
    try:
        wanted = float(screen_long_px) * GRID_VIEW_MARGIN_FACTOR
    except (TypeError, ValueError):
        return WORKING_GRID_LONG_SIDE_PX
    if not np.isfinite(wanted):
        return WORKING_GRID_LONG_SIDE_PX
    return int(min(MAX_GRID_LONG_SIDE_PX, max(WORKING_GRID_LONG_SIDE_PX, round(wanted))))


class GeoTIFFMixin:
    """Mixin providing GeoTIFF load/remove, display mode, dynamic resolution, and contours."""

    def _map_screen_long_px(self):
        """Longest side of the map in device pixels (window size times screen scaling)."""
        view = getattr(self, "map_view", None)
        if view is None:
            return None
        try:
            width = int(view.width())
            height = int(view.height())
            ratio = float(view.devicePixelRatioF())
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return None
        if width < 50 or height < 50:
            return None
        return max(width, height) * max(1.0, ratio)

    def _grid_long_side_budget(self):
        """Longest side of the elevation grid and map picture for the current map size."""
        return screen_grid_budget(self._map_screen_long_px() or 0)

    def _dynamic_resolution_reference_extent(self):
        """Return the full GeoTIFF extent to use for zoom/resolution calculations."""
        if hasattr(self, "geotiff_original_extent") and self.geotiff_original_extent is not None:
            return self.geotiff_original_extent
        return getattr(self, "geotiff_extent", None)

    def _set_geotiff_zoom_level_for_window(self, xlim, ylim):
        """Match dynamic-resolution downsampling to a settled longitude/latitude window."""
        if not getattr(self, "dynamic_resolution_enabled", True):
            self.geotiff_zoom_level = 1.0
            return
        ref_extent = self._dynamic_resolution_reference_extent()
        if ref_extent is None:
            return
        full_width = ref_extent[1] - ref_extent[0]
        full_height = ref_extent[3] - ref_extent[2]
        current_width = abs(float(xlim[1]) - float(xlim[0]))
        current_height = abs(float(ylim[1]) - float(ylim[0]))
        width_ratio = current_width / full_width if full_width > 0 else 1.0
        height_ratio = current_height / full_height if full_height > 0 else 1.0
        self.geotiff_zoom_level = max(0.01, min(10.0, max(width_ratio, height_ratio)))

    def _loaded_geotiff_matches_view(self, xlim, ylim):
        """True when the grid in memory already covers this view at screen resolution."""
        data = getattr(self, "geotiff_data_array", None)
        extent = getattr(self, "geotiff_extent", None)
        dataset = getattr(self, "geotiff_dataset_original", None)
        if data is None or extent is None or dataset is None or not getattr(self, "dynamic_resolution_enabled", True):
            return False
        if getattr(self, "show_contours_var", False) or getattr(self, "show_eez_var", False):
            return False
        ref = self._dynamic_resolution_reference_extent()
        if ref is None:
            return False
        try:
            west, east = float(min(xlim)), float(max(xlim))
            south, north = float(min(ylim)), float(max(ylim))
            left, right, bottom, top = (float(v) for v in extent)
            ref_left, ref_right, ref_bottom, ref_top = (float(v) for v in ref)
        except (TypeError, ValueError):
            return False
        view_w = east - west
        view_h = north - south
        full_w = ref_right - ref_left
        full_h = ref_top - ref_bottom
        if min(view_w, view_h, full_w, full_h, right - left, top - bottom) <= 0:
            return False
        tol_x = max(1e-9, view_w * 1e-4)
        tol_y = max(1e-9, view_h * 1e-4)
        if west < left - tol_x or east > right + tol_x or south < bottom - tol_y or north > top + tol_y:
            return False
        loaded_rows, loaded_cols = data.shape[:2]
        loaded_step_x = (right - left) / max(1, loaded_cols)
        loaded_step_y = (top - bottom) / max(1, loaded_rows)
        native_step_x = full_w / max(1, int(dataset.width))
        native_step_y = full_h / max(1, int(dataset.height))
        budget = float(self._grid_long_side_budget())
        # Coarser than native only while the window still has more cells than the screen.
        desired_step_x = max(native_step_x, view_w / budget)
        desired_step_y = max(native_step_y, view_h / budget)
        # The loader keeps a margin around the view, so its cells are a little
        # coarser than view/budget. A real zoom still exceeds this margin.
        if loaded_step_x > desired_step_x * 1.4 or loaded_step_y > desired_step_y * 1.4:
            return False
        return True

    def _transform_bounds_to_wgs84(self, left, bottom, right, top, src_crs):
        """Transform bounds to WGS84 using densified edges for better large-area alignment."""
        if src_crs is None or str(src_crs) == "EPSG:4326":
            return float(left), float(bottom), float(right), float(top)
        try:
            out_left, out_bottom, out_right, out_top = rasterio.warp.transform_bounds(
                src_crs,
                "EPSG:4326",
                float(left),
                float(bottom),
                float(right),
                float(top),
                densify_pts=21,
            )
            return out_left, out_bottom, out_right, out_top
        except Exception:
            transformer = pyproj.Transformer.from_crs(src_crs, "EPSG:4326", always_xy=True)
            out_left, out_bottom = transformer.transform(left, bottom)
            out_right, out_top = transformer.transform(right, top)
            return out_left, out_bottom, out_right, out_top

    def _get_geotiff_nan_cutoff(self):
        """Return current lower-bound cutoff for setting GeoTIFF values to NaN."""
        try:
            return float(getattr(self, "geotiff_nan_value", -99999.0))
        except (TypeError, ValueError):
            return -99999.0

    def _detect_geotiff_nan_cutoff_from_dataset(self):
        """Choose default NaN cutoff from loaded dataset nodata when available."""
        ds = getattr(self, "geotiff_dataset_original", None)
        if ds is not None:
            nodata_val = getattr(ds, "nodata", None)
            try:
                if nodata_val is not None and np.isfinite(float(nodata_val)):
                    return float(nodata_val)
            except (TypeError, ValueError):
                pass
        return -99999.0

    def _get_backscatter_nan_cutoff(self):
        """Return current backscatter NaN sentinel value."""
        try:
            return float(getattr(self, "backscatter_nan_value", -9999.0))
        except (TypeError, ValueError):
            return -9999.0

    def _detect_backscatter_nan_cutoff_from_dataset(self, dataset=None):
        """Choose default backscatter NaN cutoff from dataset nodata when available."""
        ds = dataset
        if ds is None:
            path = getattr(self, "backscatter_geotiff_path", None)
            if path and os.path.isfile(path):
                try:
                    with rasterio.open(path) as src:
                        return self._detect_backscatter_nan_cutoff_from_dataset(src)
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            return -9999.0
        nodata_val = getattr(ds, "nodata", None)
        try:
            if nodata_val is not None and np.isfinite(float(nodata_val)):
                return float(nodata_val)
        except (TypeError, ValueError):
            pass
        return -9999.0

    @staticmethod
    def _normalize_backscatter_slope_color_hex(color_value):
        """Normalize overlay color to #RRGGBB and fallback to magenta."""
        fallback = "#ff00ff"
        if color_value is None:
            return fallback
        text = str(color_value).strip()
        if not text:
            return fallback
        if not text.startswith("#"):
            text = f"#{text}"
        if len(text) != 7:
            return fallback
        try:
            int(text[1:], 16)
            return text.lower()
        except ValueError:
            return fallback

    def _update_backscatter_slope_color_button(self):
        """Refresh normalization color swatch button."""
        btn = getattr(self, "backscatter_slope_areas_color_btn", None)
        if btn is None:
            return
        color_hex = self._normalize_backscatter_slope_color_hex(
            getattr(self, "backscatter_slope_areas_color_hex", "#ff00ff")
        )
        self.backscatter_slope_areas_color_hex = color_hex
        btn.setStyleSheet(f"QPushButton {{ background-color: {color_hex}; border: 1px solid #555; }}")

    def _on_backscatter_slope_color_button_clicked(self):
        """Pick normalization area overlay color and redraw if visible."""
        chosen = QColorDialog.getColor(parent=self, title="Choose Normalization Area Color")
        if not chosen.isValid():
            return
        self.backscatter_slope_areas_color_hex = self._normalize_backscatter_slope_color_hex(chosen.name())
        self._update_backscatter_slope_color_button()
        if not getattr(self, "backscatter_slope_areas_show_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _calculate_backscatter_line_statistics(self):
        """Compute survey statistics for the backscatter centerline (with lead-in/out)."""
        segment = getattr(self, "_get_backscatter_centerline_with_lead_in", lambda: None)()
        centerline = getattr(self, "backscatter_box_centerline", None)
        if (
            not segment
            or len(segment) != 2
            or segment[0] is None
            or segment[1] is None
            or not centerline
            or len(centerline) != 2
            or centerline[0] is None
            or centerline[1] is None
        ):
            return None
        try:
            (lat1, lon1), (lat2, lon2) = segment
            (a_lat, a_lon), (b_lat, b_lon) = centerline
            geod = pyproj.Geod(ellps="WGS84")
            fwd_az, back_az, total_distance = geod.inv(lon1, lat1, lon2, lat2)
            _, _, lead_in_m = geod.inv(lon1, lat1, a_lon, a_lat)
            _, _, lead_out_m = geod.inv(b_lon, b_lat, lon2, lat2)
            try:
                speed_knots = float(self.backscatter_survey_speed_entry.text()) if self.backscatter_survey_speed_entry.text() else 8.0
            except Exception:
                speed_knots = 8.0
            speed_ms = speed_knots * 0.514444
            total_time_seconds = total_distance / speed_ms if speed_ms > 0 else 0.0
            total_time_minutes = total_time_seconds / 60.0
            total_time_hours = total_time_minutes / 60.0
            _, _, centerline_distance_m = geod.inv(a_lon, a_lat, b_lon, b_lat)
            centerline_time_seconds = centerline_distance_m / speed_ms if speed_ms > 0 else 0.0

            dists, elevations, slopes = (None, None, None)
            if hasattr(self, "_profile_arrays_along_segment_endpoints"):
                dists, elevations, slopes = self._profile_arrays_along_segment_endpoints(lat1, lon1, lat2, lon2, n=250)
            centerline_elevations = None
            if hasattr(self, "_profile_arrays_along_segment_endpoints"):
                _, centerline_elevations, _ = self._profile_arrays_along_segment_endpoints(a_lat, a_lon, b_lat, b_lon, n=250)
            depth_info = ""
            mean_depth_m = None
            if elevations is not None and np.size(elevations) > 0 and np.any(np.isfinite(elevations)):
                valid_e = elevations[np.isfinite(elevations)]
                shallowest_depth_m = float(np.min(np.abs(valid_e)))
                max_depth_m = float(np.max(np.abs(valid_e)))
                depth_info += f"Shallowest Depth: {shallowest_depth_m:.1f} m\n"
                depth_info += f"Maximum Depth: {max_depth_m:.1f} m\n"
            if centerline_elevations is not None and np.size(centerline_elevations) > 0 and np.any(np.isfinite(centerline_elevations)):
                mean_depth_m = float(np.nanmean(np.abs(centerline_elevations[np.isfinite(centerline_elevations)])))
                depth_info += f"Mean Depth (Centerline): {mean_depth_m:.1f} m\n"
            if slopes is not None and np.size(slopes) > 0 and np.any(np.isfinite(slopes)):
                valid_s = slopes[np.isfinite(slopes)]
                depth_info += f"Minimum Slope: {float(np.min(valid_s)):.2f} deg\n"
                depth_info += f"Maximum Slope: {float(np.max(valid_s)):.2f} deg\n"

            try:
                swath_ang_deg = float(self.backscatter_swath_ang_entry.text()) if self.backscatter_swath_ang_entry.text() else float(getattr(self, "backscatter_swath_ang_deg", 75.0))
            except Exception:
                swath_ang_deg = float(getattr(self, "backscatter_swath_ang_deg", 75.0))
            try:
                sv_mps = float(self.backscatter_sv_entry.text()) if self.backscatter_sv_entry.text() else float(getattr(self, "backscatter_sv_mps", 1500.0))
            except Exception:
                sv_mps = float(getattr(self, "backscatter_sv_mps", 1500.0))
            swath_ang_deg = max(1e-6, min(179.0, float(swath_ang_deg)))
            sv_mps = max(1e-6, float(sv_mps))
            ping_time_seconds = None
            centerline_ping_count = None
            if mean_depth_m is not None and mean_depth_m > 0.0:
                half_angle_rad = np.radians(swath_ang_deg / 2.0)
                slant_range_m = mean_depth_m / max(np.cos(half_angle_rad), 1e-6)
                # Two-way time to farthest edge used as ping interval estimate.
                ping_time_seconds = (2.0 * slant_range_m) / sv_mps
                if ping_time_seconds > 0.0:
                    centerline_ping_count = centerline_time_seconds / ping_time_seconds

            area_half_width_m = None
            area_width_m = None
            try:
                half_w = getattr(self, "backscatter_box_half_width_m", None)
                if half_w is not None:
                    area_half_width_m = float(half_w)
                    if area_half_width_m > 0:
                        area_width_m = 2.0 * area_half_width_m
            except (TypeError, ValueError):
                area_half_width_m = None
                area_width_m = None

            return {
                "total_distance_m": float(total_distance),
                "total_distance_km": float(total_distance / 1000.0),
                "total_distance_nm": float(total_distance / 1852.0),
                "heading": float(fwd_az % 360.0),
                "reciprocal_heading": float(back_az % 360.0),
                "area_half_width_m": area_half_width_m,
                "area_width_m": area_width_m,
                "lead_in_m": float(lead_in_m),
                "lead_out_m": float(lead_out_m),
                "speed_knots": float(speed_knots),
                "total_time_minutes": float(total_time_minutes),
                "total_time_hours": float(total_time_hours),
                "centerline_distance_m": float(centerline_distance_m),
                "centerline_time_seconds": float(centerline_time_seconds),
                "mean_depth_m": None if mean_depth_m is None else float(mean_depth_m),
                "swath_ang_deg": float(swath_ang_deg),
                "sv_mps": float(sv_mps),
                "ping_time_seconds": None if ping_time_seconds is None else float(ping_time_seconds),
                "centerline_ping_count": None if centerline_ping_count is None else float(centerline_ping_count),
                "depth_info": depth_info.strip(),
                "line_waypoints": [(lat1, lon1), (a_lat, a_lon), (b_lat, b_lon), (lat2, lon2)],
                "area_corners": list(getattr(self, "backscatter_box_vertices", []) or []),
            }
        except Exception as e:
            print(f"Error calculating backscatter line statistics: {e}")
            return None

    def _build_backscatter_info_text(self, stats):
        """Build the Backscatter Survey Info text for dialog and export."""
        stats_text = "BACKSCATTER LINE STATISTICS\n" + "=" * 31 + "\n\n"
        stats_text += (
            f"Total Distance: {stats['total_distance_m']:.1f} m "
            f"({stats['total_distance_km']:.3f} km, {stats['total_distance_nm']:.3f} nm)\n"
        )
        stats_text += f"Heading: {stats['heading']:.1f}° (Reciprocal {stats['reciprocal_heading']:.1f}°)\n"
        if stats.get("area_width_m") is not None:
            aw = float(stats["area_width_m"])
            stats_text += (
                f"Normalization Area Width: {aw:.1f} m "
                f"({aw / 1000.0:.3f} km, {aw / 1852.0:.3f} nm)\n"
            )
        stats_text += (
            f"Lead-in/out Length: {stats['lead_in_m']:.1f} m / {stats['lead_out_m']:.1f} m "
            f"({stats['lead_in_m']/1852.0:.3f} / {stats['lead_out_m']/1852.0:.3f} nm)\n"
        )
        stats_text += f"Survey Speed: {stats['speed_knots']:.1f} knots\n"
        stats_text += (
            f"Total Time: {stats['total_time_minutes']:.1f} min "
            f"({stats['total_time_hours']:.2f} hr)\n"
        )
        if stats.get("centerline_time_seconds") is not None:
            centerline_time_seconds = float(stats["centerline_time_seconds"])
            centerline_time_minutes = centerline_time_seconds / 60.0
            centerline_time_hours = centerline_time_minutes / 60.0
            stats_text += (
                f"Centerline Run Time (no lead-in/out): "
                f"{centerline_time_seconds:.1f} s | "
                f"{centerline_time_minutes:.2f} min | "
                f"{centerline_time_hours:.3f} hr\n"
            )
        if stats.get("ping_time_seconds") is not None and stats.get("mean_depth_m") is not None:
            stats_text += (
                f"Ping Time for the Mean Depth of {stats['mean_depth_m']:.1f} m: "
                f"{stats['ping_time_seconds']:.4f} s "
                f"(Swath Ang {stats['swath_ang_deg']:.1f}°, SV {stats['sv_mps']:.1f} m/sec)\n"
            )
        if stats.get("centerline_ping_count") is not None:
            stats_text += f"Total Centerline Pings (no lead-in/out): {stats['centerline_ping_count']:.1f}\n"
        stats_text += "\n"
        if stats["depth_info"]:
            stats_text += stats["depth_info"] + "\n\n"

        line_waypoints = stats.get("line_waypoints", [])
        if len(line_waypoints) == 4:
            dmm_heading = "Backscatter Line Waypoints (DMM)"
            stats_text += f"{dmm_heading}\n" + "-" * len(dmm_heading) + "\n"
            labels = ["BS1LI", "BS1S", "BS1E", "BS1LO"]
            for i, (lat, lon) in enumerate(line_waypoints):
                stats_text += f"{labels[i]}: {decimal_degrees_to_ddm(lat, True)}, {decimal_degrees_to_ddm(lon, False)}\n"
            ddd_heading = "Backscatter Line Waypoints (DDD)"
            stats_text += f"\n{ddd_heading}\n" + "-" * len(ddd_heading) + "\n"
            for i, (lat, lon) in enumerate(line_waypoints):
                stats_text += f"{labels[i]}: {lat:.6f}, {lon:.6f}\n"

        area_corners = stats.get("area_corners", [])
        if len(area_corners) == 4:
            dmm_heading = "Backscatter Area Corners (DMM)"
            stats_text += f"\n{dmm_heading}\n" + "-" * len(dmm_heading) + "\n"
            for i, (lon, lat) in enumerate(area_corners):
                stats_text += f"C{i+1}: {decimal_degrees_to_ddm(lat, True)}, {decimal_degrees_to_ddm(lon, False)}\n"
            ddd_heading = "Backscatter Area Corners (DDD)"
            stats_text += f"\n{ddd_heading}\n" + "-" * len(ddd_heading) + "\n"
            for i, (lon, lat) in enumerate(area_corners):
                stats_text += f"C{i+1}: {lat:.6f}, {lon:.6f}\n"
        return stats_text

    def _show_backscatter_line_information(self):
        """Show survey info dialog for backscatter line (with lead-in/out)."""
        stats = self._calculate_backscatter_line_statistics()
        if not stats:
            self._show_message("warning", "No Backscatter Line", "No backscatter line is defined. Select an area/line first.")
            return
        stats_text = self._build_backscatter_info_text(stats)
        show_statistics_dialog(self, "Survey Info", stats_text)

    def _update_backscatter_export_name_default(self):
        """Set default backscatter export name: BS_YYYYMMDD_<mean depth along line>.
        User-customized names are left untouched.
        """
        if not hasattr(self, "backscatter_export_name_entry"):
            return
        current = (self.backscatter_export_name_entry.text() or "").strip()
        if current and not re.match(r"^BS_\d{8}_-?\d+(?:\.\d+)?$", current, re.IGNORECASE):
            return
        date_str = datetime.datetime.now().strftime("%Y%m%d")
        mean_depth_m = 0.0
        try:
            segment = getattr(self, "_get_backscatter_centerline_with_lead_in", lambda: None)()
            if segment and len(segment) == 2 and segment[0] is not None and segment[1] is not None:
                (lat1, lon1), (lat2, lon2) = segment
                dists, elevations, _ = self._profile_arrays_along_segment_endpoints(lat1, lon1, lat2, lon2, n=250)
                if elevations is not None and np.size(elevations) > 0 and np.any(np.isfinite(elevations)):
                    mean_depth_m = float(np.nanmean(np.abs(elevations[np.isfinite(elevations)])))
        except Exception:
            mean_depth_m = 0.0
        self.backscatter_export_name_entry.setText(f"BS_{date_str}_{mean_depth_m:.0f}")

    def _download_and_load_gmrt_after_backscatter_import(self):
        """Download and load GMRT data around imported backscatter line extent."""
        segment = getattr(self, "_get_backscatter_centerline_with_lead_in", lambda: None)()
        if not segment or len(segment) != 2 or segment[0] is None or segment[1] is None:
            self._show_message("warning", "GMRT Download", "No backscatter line to compute extent.")
            return
        (lat1, lon1), (lat2, lon2) = segment
        west, east, south, north = self._gmrt_download_extent_from_points(
            [(lat1, lon1), (lat2, lon2)], prefix="backscatter"
        )
        split_topo_depths = self._gmrt_split_topo_depths_for_prefix("backscatter")
        self._download_gmrt_and_load(
            west, east, south, north,
            resolution=self._gmrt_import_resolution_meters("backscatter"),
            layer="topo",
            default_filename_prefix="GMRT_Bathy",
            log_func=lambda msg, append=True: self.set_line_info_text(msg, append=append) if hasattr(self, "set_line_info_text") else None,
            default_directory=getattr(self, "last_backscatter_import_dir", None),
            split_topo_depths=split_topo_depths,
            gmrt_button=self._active_import_button(),
        )

    def _import_backscatter_line(self):
        """Import backscatter line/area from supported survey files + optional params sidecar."""
        # If a GMRT download kicked off by a previous import is still in flight,
        # the import button is showing "Downloading GMRT" -- a click means "cancel".
        if hasattr(self, "_gmrt_is_downloading") and self._gmrt_is_downloading():
            self._gmrt_cancel_active_download()
            return
        file_path, _ = QFileDialog.getOpenFileName(
            self, "Select Backscatter Line File to Import", self.last_backscatter_import_dir,
            "Known Line Files (*_DMS.txt *_DMM.txt *_DDD.txt *.lnw *_DDD.csv *_DMM.csv *_DMS.csv *.csv *.geojson *.json *.gpx *.shp *.gpkg);;"
            "Shapefile (*.shp);;GeoPackage (*.gpkg);;"
            "All files (*.*)"
        )
        if not file_path:
            return
        import_dir = os.path.dirname(file_path)
        if import_dir and os.path.isdir(import_dir):
            self.last_backscatter_import_dir = import_dir
            if hasattr(self, "_save_last_backscatter_import_dir"):
                self._save_last_backscatter_import_dir()

        points = []
        imported_topo_path = None
        ext = os.path.splitext(file_path)[1].lower()
        try:
            if file_path.lower().endswith("_ddd.txt") and hasattr(self, "_parse_ddd_txt_file_as_polyline"):
                points = self._parse_ddd_txt_file_as_polyline(file_path) or []
            elif file_path.lower().endswith("_dms.txt") and hasattr(self, "_parse_dms_txt_file_as_polyline"):
                points = self._parse_dms_txt_file_as_polyline(file_path) or []
            elif file_path.lower().endswith("_dmm.txt") and hasattr(self, "_parse_dmm_txt_file_as_polyline"):
                points = self._parse_dmm_txt_file_as_polyline(file_path) or []
            elif ext == ".lnw" and hasattr(self, "_parse_lnw_file_as_polyline"):
                from .survey_parsers_mixin import UTMZoneDialog
                utm_dialog = UTMZoneDialog.for_file(self, file_path)
                if utm_dialog.exec() != QDialog.DialogCode.Accepted:
                    return
                zone, hem = utm_dialog.get_utm_info()
                points = self._parse_lnw_file_as_polyline(file_path, zone, hem) or []
            elif ext == ".gpx" and hasattr(self, "_parse_gpx_file_as_polyline"):
                points = self._parse_gpx_file_as_polyline(file_path) or []
            elif ext == ".csv":
                with open(file_path, "r", encoding="utf-8") as csvfile:
                    reader = csv.DictReader(csvfile)
                    for row in reader:
                        try:
                            lat, lon = lat_lon_decimal_from_survey_csv_row(row)
                            points.append((lat, lon))
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                            continue
            elif ext in [".geojson", ".json"]:
                with open(file_path, "r", encoding="utf-8") as f:
                    gj = json.load(f)
                feats = gj.get("features", []) if gj.get("type") == "FeatureCollection" else []
                if gj.get("type") == "FeatureCollection":
                    imported_topo_path = (gj.get("properties") or {}).get("topography_geotiff_path")
                    if hasattr(self, "_apply_layer_visibility_from_document"):
                        self._apply_layer_visibility_from_document(gj.get("properties") or {}, overview=False)
                for feat in feats:
                    geom = feat.get("geometry", {})
                    if geom.get("type") == "LineString":
                        for coord in geom.get("coordinates", []):
                            if len(coord) >= 2:
                                points.append((coord[1], coord[0]))
            elif ext in (".shp", ".gpkg") and hasattr(self, "_parse_vector_file_as_polyline_or_polygon"):
                parsed = self._parse_vector_file_as_polyline_or_polygon(file_path)
                if parsed is None:
                    return
                points = parsed
            if len(points) < 2:
                self._show_message("warning", "Import Warning", "Imported backscatter line must contain at least 2 points.")
                return

            # Backscatter exports write "<export_name>_params.json", but imported geometry might be
            # "<export_name>_DDD.csv" / "_DMM.csv" / etc. Strip common suffixes so we can still find metadata.
            import_base_name = os.path.splitext(os.path.basename(file_path))[0]
            base_name_candidates = [import_base_name]
            for suffix in ("_DDD", "_DMM", "_DMS", "_DD", "_DM"):
                if import_base_name.endswith(suffix):
                    base_name_candidates.append(import_base_name[: -len(suffix)])

            params = {}
            for candidate in base_name_candidates:
                params_path = os.path.join(import_dir, f"{candidate}_params.json")
                if not os.path.exists(params_path):
                    continue
                try:
                    with open(params_path, "r", encoding="utf-8") as pf:
                        loaded = json.load(pf)
                    if isinstance(loaded, dict):
                        params = loaded
                    break
                except Exception:
                    params = {}

            if "backscatter_centerline" in params and "backscatter_half_width_m" in params and "backscatter_vertices" in params:
                cl = params.get("backscatter_centerline") or []
                if len(cl) == 2:
                    self.backscatter_box_centerline = ((float(cl[0][0]), float(cl[0][1])), (float(cl[1][0]), float(cl[1][1])))
                self.backscatter_box_half_width_m = float(params.get("backscatter_half_width_m", 0.0))
                verts = params.get("backscatter_vertices") or []
                if len(verts) == 4:
                    self.backscatter_box_vertices = [(float(v[0]), float(v[1])) for v in verts]
                wp = params.get("backscatter_width_point")
                if wp and len(wp) == 2:
                    self.backscatter_box_width_point = (float(wp[0]), float(wp[1]))
                self.backscatter_lead_in_m = float(params.get("backscatter_lead_in_m", self.backscatter_lead_in_m))
                self.backscatter_survey_speed_kn = float(params.get("backscatter_survey_speed_kn", self.backscatter_survey_speed_kn))
                self.backscatter_swath_ang_deg = float(params.get("backscatter_swath_ang_deg", self.backscatter_swath_ang_deg))
                self.backscatter_sv_mps = float(params.get("backscatter_sv_mps", self.backscatter_sv_mps))
                self._set_deferred_field_by_attr(
                    "backscatter_lead_in_entry", f"{self.backscatter_lead_in_m:g}"
                )
                self._set_deferred_field_by_attr(
                    "backscatter_survey_speed_entry", f"{self.backscatter_survey_speed_kn:g}"
                )
                self._set_deferred_field_by_attr(
                    "backscatter_swath_ang_entry", f"{self.backscatter_swath_ang_deg:g}"
                )
                self._set_deferred_field_by_attr(
                    "backscatter_sv_entry", f"{self.backscatter_sv_mps:g}"
                )
            else:
                self.backscatter_box_centerline = (points[0], points[-1])
                self.backscatter_box_half_width_m = 0.0
                self.backscatter_box_vertices = None

            # Restore saved NaN sentinel and backscatter criteria (when present).
            if params.get("geotiff_nan_value") is not None and hasattr(self, "_set_geotiff_nan_cutoff"):
                self._set_geotiff_nan_cutoff(params.get("geotiff_nan_value"), update_entry=True)
            self._apply_geotiff_viz_params_from_params(params)
            self._apply_contour_params_from_params(
                params,
                lambda text: self._set_deferred_field_by_attr("contour_interval_entry", text),
            )

            try:
                if "backscatter_slope_filter_enabled_var" in params:
                    self.backscatter_slope_filter_enabled_var = bool(params.get("backscatter_slope_filter_enabled_var"))
                if "backscatter_slope_min_deg" in params:
                    self.backscatter_slope_min_deg = float(params.get("backscatter_slope_min_deg"))
                if "backscatter_slope_max_deg" in params:
                    self.backscatter_slope_max_deg = float(params.get("backscatter_slope_max_deg"))
                if hasattr(self, "backscatter_slope_filter_checkbox"):
                    self.backscatter_slope_filter_checkbox.blockSignals(True)
                    self.backscatter_slope_filter_checkbox.setChecked(bool(self.backscatter_slope_filter_enabled_var))
                    self.backscatter_slope_filter_checkbox.blockSignals(False)
                if hasattr(self, "backscatter_slope_min_spin"):
                    self.backscatter_slope_min_spin.blockSignals(True)
                    self.backscatter_slope_min_spin.setValue(float(self.backscatter_slope_min_deg))
                    self.backscatter_slope_min_spin.blockSignals(False)
                if hasattr(self, "backscatter_slope_max_spin"):
                    self.backscatter_slope_max_spin.blockSignals(True)
                    self.backscatter_slope_max_spin.setValue(float(self.backscatter_slope_max_deg))
                    self.backscatter_slope_max_spin.blockSignals(False)
            except (TypeError, ValueError):
                pass

            if "backscatter_slope_areas_show_var" in params:
                self.backscatter_slope_areas_show_var = bool(params.get("backscatter_slope_areas_show_var"))
                if hasattr(self, "backscatter_show_slope_areas_checkbox"):
                    self.backscatter_show_slope_areas_checkbox.blockSignals(True)
                    self.backscatter_show_slope_areas_checkbox.setChecked(self.backscatter_slope_areas_show_var)
                    self.backscatter_show_slope_areas_checkbox.blockSignals(False)
            if params.get("backscatter_nan_value") is not None:
                self._set_backscatter_nan_cutoff(params.get("backscatter_nan_value"), update_entry=True)
            if params.get("backscatter_slope_areas_opacity_percent") is not None:
                try:
                    opacity_pct = float(params.get("backscatter_slope_areas_opacity_percent"))
                    self.backscatter_slope_areas_opacity_percent = max(0.0, min(100.0, opacity_pct))
                except (TypeError, ValueError):
                    pass
                if hasattr(self, "backscatter_slope_areas_opacity_spin"):
                    self.backscatter_slope_areas_opacity_spin.blockSignals(True)
                    self.backscatter_slope_areas_opacity_spin.setValue(float(self.backscatter_slope_areas_opacity_percent))
                    self.backscatter_slope_areas_opacity_spin.blockSignals(False)
            if params.get("backscatter_slope_areas_color_hex") is not None:
                self.backscatter_slope_areas_color_hex = self._normalize_backscatter_slope_color_hex(
                    params.get("backscatter_slope_areas_color_hex")
                )
            if hasattr(self, "_update_backscatter_slope_color_button"):
                self._update_backscatter_slope_color_button()

            if "backscatter_depth_filter_enabled_var" in params:
                self.backscatter_depth_filter_enabled_var = bool(params.get("backscatter_depth_filter_enabled_var"))
            if params.get("backscatter_depth_min_m") is not None:
                try:
                    self.backscatter_depth_min_m = float(params.get("backscatter_depth_min_m"))
                except (TypeError, ValueError):
                    pass
            if params.get("backscatter_depth_max_m") is not None:
                try:
                    self.backscatter_depth_max_m = float(params.get("backscatter_depth_max_m"))
                except (TypeError, ValueError):
                    pass
            if hasattr(self, "backscatter_depth_filter_checkbox"):
                self.backscatter_depth_filter_checkbox.blockSignals(True)
                self.backscatter_depth_filter_checkbox.setChecked(bool(self.backscatter_depth_filter_enabled_var))
                self.backscatter_depth_filter_checkbox.blockSignals(False)
            self._set_deferred_field_by_attr(
                "backscatter_depth_min_m_entry", f"{self.backscatter_depth_min_m:g}"
            )
            self._set_deferred_field_by_attr(
                "backscatter_depth_max_m_entry", f"{self.backscatter_depth_max_m:g}"
            )

            if "backscatter_min_area_enabled_var" in params:
                self.backscatter_min_area_enabled_var = bool(params.get("backscatter_min_area_enabled_var"))
            if params.get("backscatter_min_area_m2") is not None:
                try:
                    self.backscatter_min_area_m2 = float(params.get("backscatter_min_area_m2"))
                except (TypeError, ValueError):
                    pass
            if hasattr(self, "backscatter_min_area_checkbox"):
                self.backscatter_min_area_checkbox.blockSignals(True)
                self.backscatter_min_area_checkbox.setChecked(bool(self.backscatter_min_area_enabled_var))
                self.backscatter_min_area_checkbox.blockSignals(False)
            self._set_deferred_field_by_attr(
                "backscatter_min_area_m2_entry", f"{self.backscatter_min_area_m2:g}"
            )

            if "backscatter_extent_filter_enabled_var" in params:
                self.backscatter_extent_filter_enabled_var = bool(params.get("backscatter_extent_filter_enabled_var"))
            if params.get("backscatter_min_width_m") is not None:
                try:
                    self.backscatter_min_width_m = float(params.get("backscatter_min_width_m"))
                except (TypeError, ValueError):
                    pass
            if params.get("backscatter_min_height_m") is not None:
                try:
                    self.backscatter_min_height_m = float(params.get("backscatter_min_height_m"))
                except (TypeError, ValueError):
                    pass
            if hasattr(self, "backscatter_extent_checkbox"):
                self.backscatter_extent_checkbox.blockSignals(True)
                self.backscatter_extent_checkbox.setChecked(bool(self.backscatter_extent_filter_enabled_var))
                self.backscatter_extent_checkbox.blockSignals(False)
            self._set_deferred_field_by_attr(
                "backscatter_min_width_m_entry", f"{self.backscatter_min_width_m:g}"
            )
            self._set_deferred_field_by_attr(
                "backscatter_min_height_m_entry", f"{self.backscatter_min_height_m:g}"
            )

            if "backscatter_percent_clip_enabled" in params:
                self.backscatter_percent_clip_enabled = bool(params.get("backscatter_percent_clip_enabled"))
            if params.get("backscatter_percent_clip_min") is not None:
                try:
                    self.backscatter_percent_clip_min = float(params.get("backscatter_percent_clip_min"))
                except (TypeError, ValueError):
                    pass
            if params.get("backscatter_percent_clip_max") is not None:
                try:
                    self.backscatter_percent_clip_max = float(params.get("backscatter_percent_clip_max"))
                except (TypeError, ValueError):
                    pass
            if hasattr(self, "backscatter_percent_clip_checkbox"):
                self.backscatter_percent_clip_checkbox.blockSignals(True)
                self.backscatter_percent_clip_checkbox.setChecked(bool(self.backscatter_percent_clip_enabled))
                self.backscatter_percent_clip_checkbox.blockSignals(False)
            self._set_deferred_field_by_attr(
                "backscatter_percent_clip_min_entry", f"{self.backscatter_percent_clip_min:g}"
            )
            self._set_deferred_field_by_attr(
                "backscatter_percent_clip_max_entry", f"{self.backscatter_percent_clip_max:g}"
            )

            if "show_backscatter_var" in params:
                self.show_backscatter_var = bool(params.get("show_backscatter_var"))
                if hasattr(self, "show_backscatter_checkbox"):
                    self.show_backscatter_checkbox.blockSignals(True)
                    self.show_backscatter_checkbox.setChecked(self.show_backscatter_var)
                    self.show_backscatter_checkbox.blockSignals(False)

            # Restore bathymetry/backscatter rasters when paths were saved.
            geotiff_path = params.get("geotiff_path")
            if geotiff_path and hasattr(self, "_resolve_import_sidecar_path"):
                geotiff_path = self._resolve_import_sidecar_path(geotiff_path, import_dir)
            if geotiff_path and os.path.isfile(geotiff_path):
                try:
                    self._load_geotiff_from_path(geotiff_path, use_background_loading=False)
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            bs_geotiff_path = params.get("backscatter_geotiff_path")
            if bs_geotiff_path and hasattr(self, "_resolve_import_sidecar_path"):
                bs_geotiff_path = self._resolve_import_sidecar_path(bs_geotiff_path, import_dir)
            if bs_geotiff_path and os.path.isfile(bs_geotiff_path):
                try:
                    self._load_backscatter_geotiff_from_path(bs_geotiff_path)
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            self._maybe_load_topography_geotiff(
                params.get("topography_geotiff_path") or imported_topo_path, import_dir
            )

            self.backscatter_box_stats = self._compute_backscatter_box_stats()
            self._plot_survey_plan(preserve_view_limits=True)
            self._zoom_to_backscatter_line_or_area()
            if hasattr(self, "_draw_current_profile"):
                self._draw_current_profile()
            self._update_backscatter_export_name_default()
            self._sync_backscatter_box_width_entry()
            if hasattr(self, "_deferred_sync_all_bound_params"):
                self._deferred_sync_all_bound_params()
            self._update_backscatter_area_button_states()
            imported_geotiff_path = geotiff_path
            self._maybe_prompt_gmrt_download_after_import(
                geotiff_path=imported_geotiff_path,
                download_callback=self._download_and_load_gmrt_after_backscatter_import,
            )
        except Exception as e:
            self._show_message("error", "Import Error", f"Failed to import backscatter line: {e}")

    def _export_backscatter_line(self):
        """Export backscatter line/area using Export Types and include backscatter statistics image."""
        centerline = getattr(self, "backscatter_box_centerline", None)
        if not centerline or centerline[0] is None or centerline[1] is None:
            self._show_message("warning", "No Backscatter Line", "Select an area/line first.")
            return
        export_name = "BS_export"
        if hasattr(self, "backscatter_export_name_entry"):
            export_name = self.backscatter_export_name_entry.text().strip() or export_name
            self.backscatter_export_name_entry.setText(export_name)
        export_dir = self._select_export_directory(
            getattr(self, "last_backscatter_export_dir", None) or self.last_export_dir
        )
        if not export_dir:
            return
        self.last_backscatter_export_dir = export_dir
        if hasattr(self, "_save_last_backscatter_export_dir"):
            self._save_last_backscatter_export_dir()

        geojson_file_path = None
        area_geojson_file_path = None
        csv_file_path = None
        ddm_file_path = None
        dms_file_path = None
        txt_file_path = None
        ddm_txt_file_path = None
        dms_txt_file_path = None
        lnw_file_path = None
        sis_file_path = None
        gpx_file_path = None
        kml_file_path = None
        shapefile_path = None
        area_shapefile_path = None
        map_png_path = None
        profile_png_path = None
        stats_png_path = None
        params_json_path = None
        info_txt_path = None
        export_errors = {}
        exported_geotiff_path = None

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
                else (self.current_geotiff_path if hasattr(self, "current_geotiff_path") else None)
            )
            line_points = list(getattr(self, "_calculate_backscatter_line_statistics", lambda: {})().get("line_waypoints", []))
            if len(line_points) < 2:
                line_points = [centerline[0], centerline[1]]
            waypoint_names = ["BS1LI", "BS1S", "BS1E", "BS1LO"]
            rows = []
            for i, (lat, lon) in enumerate(line_points):
                point_name = waypoint_names[i] if i < len(waypoint_names) else f"BS1P{i+1}"
                rows.append((1, "BackscatterLine", point_name, lat, lon))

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

            geojson_file_path = os.path.join(export_dir, f"{export_name}.geojson")
            gj_features = [{
                "type": "Feature",
                "geometry": {"type": "LineString", "coordinates": [[lon, lat] for lat, lon in line_points]},
                "properties": {
                    "line_num": 1,
                    "survey_speed": float(getattr(self, "backscatter_survey_speed_kn", 8.0)),
                },
            }]
            geojson_collection = {
                "type": "FeatureCollection",
                "properties": {
                    "geotiff_path": params_geotiff_path,
                    "geotiff_nan_value": float(getattr(self, "geotiff_nan_value", -99999.0)),
                },
                "features": gj_features,
            }
            self._stamp_topography_export_path(geojson_collection["properties"], export_dir)
            try:
                export_utils.remove_export_file(geojson_file_path)
                with open(geojson_file_path, "w", encoding="utf-8") as f:
                    json.dump(geojson_collection, f, indent=2)
            except Exception as e:
                export_errors[geojson_file_path] = str(e)

            csv_file_path = os.path.join(export_dir, f"{export_name}_DDD.csv")
            ddm_file_path = os.path.join(export_dir, f"{export_name}_DMM.csv")
            dms_file_path = os.path.join(export_dir, f"{export_name}_DMS.csv")
            ddm_txt_file_path = os.path.join(export_dir, f"{export_name}_DMM.txt")
            dms_txt_file_path = os.path.join(export_dir, f"{export_name}_DMS.txt")
            txt_file_path = os.path.join(export_dir, f"{export_name}_DDD.txt")
            if export_text_csv:
                try:
                    export_utils.write_ddd_csv(csv_file_path, rows, newline="")
                    export_utils.write_dmm_csv(ddm_file_path, rows)
                    export_utils.write_dms_csv(dms_file_path, rows)
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
            if export_text_txt:
                try:
                    export_utils.write_dmm_txt(ddm_txt_file_path, rows)
                    export_utils.write_dms_txt(dms_txt_file_path, rows)
                    export_utils.write_ddd_txt(txt_file_path, rows)
                except Exception:
                    logger.debug("Error ignored", exc_info=True)

            # Export normalization area polygon (if present) as separate GeoJSON.
            area_geojson_file_path = None
            area_vertices = list(getattr(self, "backscatter_box_vertices", []) or [])
            if len(area_vertices) == 4:
                polygon_ring = [[float(lon), float(lat)] for lon, lat in area_vertices]
                if polygon_ring[0] != polygon_ring[-1]:
                    polygon_ring.append(polygon_ring[0])
                area_geojson_file_path = os.path.join(export_dir, f"{export_name}_area.geojson")
                area_geojson_collection = {
                    "type": "FeatureCollection",
                    "features": [
                        {
                            "type": "Feature",
                            "geometry": {"type": "Polygon", "coordinates": [polygon_ring]},
                            "properties": {"name": "BackscatterNormalizationArea"},
                        }
                    ],
                }
                try:
                    export_utils.remove_export_file(area_geojson_file_path)
                    with open(area_geojson_file_path, "w", encoding="utf-8") as f:
                        json.dump(area_geojson_collection, f, indent=2)
                except Exception as e:
                    export_errors[area_geojson_file_path] = str(e)

            if export_hypack:
                lnw_lines = [("BACKSCATTER", [line_points[0], line_points[-1]])]
                zone, hem = export_utils.compute_utm_zone_from_points([line_points[0], line_points[-1]])
                lnw_file_path = os.path.join(export_dir, f"{export_name}_UTM{zone}{'N' if hem == 'North' else 'S'}.lnw")
                if not export_utils.write_lnw(lnw_file_path, lnw_lines):
                    lnw_file_path = None

            sis_file_path = os.path.join(export_dir, f"{export_name}.asciiplan")
            if export_sis:
                try:
                    export_utils.write_asciiplan(
                        sis_file_path,
                        [("BackscatterLine", [line_points[0], line_points[-1]])],
                    )
                except Exception as e:
                    export_errors[sis_file_path] = str(e)

            gpx_file_path = os.path.join(export_dir, f"{export_name}.gpx")
            if export_gpx:
                try:
                    gpx_ok = export_utils.write_gpx(gpx_file_path, [("BackscatterLine", line_points)])
                    if not gpx_ok:
                        export_errors[gpx_file_path] = "GPX writer returned False"
                except Exception as e:
                    export_errors[gpx_file_path] = str(e)

            kml_file_path = os.path.join(export_dir, f"{export_name}.kml")
            if export_kml:
                try:
                    if not export_utils.write_kml(
                        kml_file_path,
                        [("BackscatterLine", line_points)],
                        document_name=export_name,
                    ):
                        export_errors[kml_file_path] = "KML writer returned False"
                except Exception as e:
                    export_errors[kml_file_path] = str(e)

            shapefile_path = os.path.join(export_dir, f"{export_name}.shp")
            if (export_shapefile or export_gpkg) and LineString is not None:
                try:
                    from shapely.geometry import mapping
                    import fiona
                    schema = {"geometry": "LineString", "properties": {"line_num": "int", "line_name": "str"}}
                    features = [{
                        "geometry": mapping(LineString([(lon, lat) for lat, lon in line_points])),
                        "properties": {"line_num": 1, "line_name": "BackscatterLine"},
                    }]
                    if export_shapefile:
                        export_utils.remove_export_file(shapefile_path)
                        with fiona.open(shapefile_path, "w", driver="ESRI Shapefile", crs="EPSG:4326", schema=schema) as collection:
                            collection.writerecords(features)
                    else:
                        shapefile_path = None
                    self._write_gpkg_if_enabled(os.path.join(export_dir, f"{export_name}.shp"), schema, features, crs="EPSG:4326")
                except Exception:
                    shapefile_path = None

            # Export normalization area polygon (if present) as separate shapefile / GeoPackage.
            if (export_shapefile or export_gpkg) and LineString is not None and len(area_vertices) == 4:
                try:
                    from shapely.geometry import mapping, Polygon
                    import fiona
                    area_schema = {"geometry": "Polygon", "properties": {"name": "str"}}
                    area_shp_target = os.path.join(export_dir, f"{export_name}_area.shp")
                    area_features = [{
                        "geometry": mapping(Polygon([(float(lon), float(lat)) for lon, lat in area_vertices])),
                        "properties": {"name": "BackscatterNormalizationArea"},
                    }]
                    if export_shapefile:
                        area_shapefile_path = area_shp_target
                        export_utils.remove_export_file(area_shapefile_path)
                        with fiona.open(area_shapefile_path, "w", driver="ESRI Shapefile", crs="EPSG:4326", schema=area_schema) as collection:
                            collection.writerecords(area_features)
                    self._write_gpkg_if_enabled(area_shp_target, area_schema, area_features, crs="EPSG:4326")
                except Exception:
                    area_shapefile_path = None

            map_png_path = os.path.join(export_dir, f"{export_name}_map.png")
            if export_map_png and hasattr(self, "figure"):
                self._save_export_map_png(
                    map_png_path, dpi=300, bbox_inches=None, facecolor=None
                )
            profile_png_path = os.path.join(export_dir, f"{export_name}_profiles.png")
            if export_profiles_png and hasattr(self, "profile_fig"):
                self._save_export_profile_png(
                    profile_png_path, dpi=300, bbox_inches=None, facecolor=None
                )

            if getattr(self, "backscatter_box_stats", None) is None:
                self.backscatter_box_stats = self._compute_backscatter_box_stats()
            self._show_backscatter_stats_dialog()
            stats_png_path = os.path.join(export_dir, f"{export_name}_backscatter_stats.png")
            if export_map_png and hasattr(self, "backscatter_stats_canvas") and self.backscatter_stats_canvas is not None:
                save_stats_high = (
                    self._export_type_enabled("map_png_high")
                    if hasattr(self, "_export_type_enabled")
                    else True
                )
                save_stats_low = (
                    self._export_type_enabled("map_png_low")
                    if hasattr(self, "_export_type_enabled")
                    else True
                )
                self._save_backscatter_stats_png_without_hover(
                    stats_png_path,
                    dpi=300,
                    save_high=save_stats_high,
                    save_low=save_stats_low,
                )

            params_json_path = os.path.join(export_dir, f"{export_name}_params.json")
            payload = {
                "backscatter_centerline": list(getattr(self, "backscatter_box_centerline", []) or []),
                "backscatter_half_width_m": float(getattr(self, "backscatter_box_half_width_m", 0.0) or 0.0),
                "backscatter_vertices": list(getattr(self, "backscatter_box_vertices", []) or []),
                "backscatter_width_point": list(getattr(self, "backscatter_box_width_point", []) or []) if getattr(self, "backscatter_box_width_point", None) else None,
                "backscatter_lead_in_m": float(getattr(self, "backscatter_lead_in_m", 0.0) or 0.0),
                "backscatter_survey_speed_kn": float(getattr(self, "backscatter_survey_speed_kn", 8.0) or 8.0),
                "backscatter_swath_ang_deg": float(getattr(self, "backscatter_swath_ang_deg", 75.0) or 75.0),
                "backscatter_sv_mps": float(getattr(self, "backscatter_sv_mps", 1500.0) or 1500.0),
                "backscatter_slope_areas_show_var": bool(getattr(self, "backscatter_slope_areas_show_var", False)),
                "backscatter_slope_filter_enabled_var": bool(getattr(self, "backscatter_slope_filter_enabled_var", True)),
                "backscatter_slope_areas_opacity_percent": float(getattr(self, "backscatter_slope_areas_opacity_percent", 40.0)),
                "backscatter_slope_areas_color_hex": self._normalize_backscatter_slope_color_hex(
                    getattr(self, "backscatter_slope_areas_color_hex", "#ff00ff")
                ),
                "backscatter_slope_min_deg": float(getattr(self, "backscatter_slope_min_deg", 0.0) or 0.0),
                "backscatter_slope_max_deg": float(getattr(self, "backscatter_slope_max_deg", 2.0) or 2.0),
                "backscatter_depth_filter_enabled_var": bool(getattr(self, "backscatter_depth_filter_enabled_var", False)),
                "backscatter_depth_min_m": float(getattr(self, "backscatter_depth_min_m", 0.0) or 0.0),
                "backscatter_depth_max_m": float(getattr(self, "backscatter_depth_max_m", 11000.0) or 11000.0),
                "backscatter_min_area_enabled_var": bool(getattr(self, "backscatter_min_area_enabled_var", False)),
                "backscatter_min_area_m2": float(getattr(self, "backscatter_min_area_m2", 0.0) or 0.0),
                "backscatter_extent_filter_enabled_var": bool(getattr(self, "backscatter_extent_filter_enabled_var", False)),
                "backscatter_min_width_m": float(getattr(self, "backscatter_min_width_m", 0.0) or 0.0),
                "backscatter_min_height_m": float(getattr(self, "backscatter_min_height_m", 0.0) or 0.0),
                "show_backscatter_var": bool(getattr(self, "show_backscatter_var", False)),
                "backscatter_percent_clip_enabled": bool(getattr(self, "backscatter_percent_clip_enabled", True)),
                "backscatter_percent_clip_min": float(getattr(self, "backscatter_percent_clip_min", 0.5) or 0.5),
                "backscatter_percent_clip_max": float(getattr(self, "backscatter_percent_clip_max", 0.5) or 0.5),
                "backscatter_nan_value": float(getattr(self, "backscatter_nan_value", -9999.0)),
                "geotiff_path": params_geotiff_path,
                "backscatter_geotiff_path": (
                    self._path_for_params_sidecar(
                        self.backscatter_geotiff_path if hasattr(self, "backscatter_geotiff_path") else None,
                        export_dir,
                    )
                    if hasattr(self, "_path_for_params_sidecar")
                    else (self.backscatter_geotiff_path if hasattr(self, "backscatter_geotiff_path") else None)
                ),
                "geotiff_nan_value": float(getattr(self, "geotiff_nan_value", -99999.0)),
                "show_contours_var": bool(getattr(self, "show_contours_var", False)),
                "contour_interval_m": (
                    float(self.contour_interval_entry.text())
                    if hasattr(self, "contour_interval_entry") and self.contour_interval_entry.text()
                    else 200.0
                ),
            }
            self._stamp_topography_export_path(payload, export_dir)
            self._add_geotiff_viz_params_to_params(payload)
            export_utils.remove_export_file(params_json_path)
            with open(params_json_path, "w", encoding="utf-8") as f:
                json.dump(payload, f, indent=2)

            if hasattr(self, "set_line_info_text"):
                self.set_line_info_text(f"Backscatter line exported to {export_dir}", append=False)

            try:
                info_stats = self._calculate_backscatter_line_statistics()
                if info_stats:
                    info_txt_path = os.path.join(export_dir, f"{export_name}_info.txt")
                    export_utils.remove_export_file(info_txt_path)
                    with open(info_txt_path, "w", encoding="utf-8") as info_file:
                        info_file.write(self._build_backscatter_info_text(info_stats))
            except Exception:
                logger.debug("Error ignored", exc_info=True)

            if hasattr(self, "set_line_info_text"):
                results = []
                def _add_result(path):
                    if not path:
                        return
                    ok = os.path.exists(path)
                    err = export_errors.get(path)
                    if ok and not err:
                        results.append(f"OK: {os.path.basename(path)}")
                    elif err:
                        results.append(f"FAILED: {os.path.basename(path)} ({err})")
                    else:
                        results.append(f"FAILED: {os.path.basename(path)}")

                _add_result(geojson_file_path)
                _add_result(area_geojson_file_path)
                if export_text_csv:
                    _add_result(csv_file_path)
                    _add_result(ddm_file_path)
                    _add_result(dms_file_path)
                if export_text_txt:
                    _add_result(txt_file_path)
                    _add_result(ddm_txt_file_path)
                    _add_result(dms_txt_file_path)
                if export_hypack:
                    _add_result(lnw_file_path)
                if export_sis:
                    _add_result(sis_file_path)
                if export_gpx:
                    _add_result(gpx_file_path)
                if export_kml:
                    _add_result(kml_file_path)
                if export_shapefile:
                    _add_result(shapefile_path)
                    _add_result(area_shapefile_path)
                if export_map_png:
                    _add_result(map_png_path)
                    _add_result(stats_png_path)
                if export_profiles_png:
                    _add_result(profile_png_path)
                _add_result(params_json_path)
                _add_result(info_txt_path)
                _add_result(exported_geotiff_path)
                if results:
                    self.set_line_info_text("Backscatter export results:\n" + "\n".join(results), append=True)
        except Exception as e:
            self._show_message("error", "Export Error", f"Failed to export backscatter line: {e}")

    def _set_geotiff_nan_cutoff(self, value, update_entry=True):
        """Persist NaN cutoff and optionally synchronize the UI entry."""
        try:
            cutoff = float(value)
        except (TypeError, ValueError):
            return False
        self.geotiff_nan_value = cutoff
        if update_entry:
            if hasattr(self, "_set_deferred_field_by_attr"):
                self._set_deferred_field_by_attr("geotiff_nan_entry", f"{cutoff:g}")
            elif hasattr(self, "geotiff_nan_entry"):
                self.geotiff_nan_entry.blockSignals(True)
                self.geotiff_nan_entry.setText(f"{cutoff:g}")
                self.geotiff_nan_entry.blockSignals(False)
        return True

    def _apply_geotiff_nan_filter(self, data_array):
        """Apply configured NaN sentinel filtering in place and return the array.

        Also drops elevations outside the realistic Earth range. GMRT stores empty
        cells as -99999, and bilinear resampling turns that fill into other huge
        negative values that would otherwise become the color-scale minimum.
        """
        if data_array is None:
            return data_array
        cutoff = self._get_geotiff_nan_cutoff()
        # Float32 cannot always hold the sentinel exactly; allow one ulp at 1e5.
        atol = max(1e-3, abs(cutoff) * 1e-6)
        data_array[np.isclose(data_array, cutoff, rtol=0.0, atol=atol)] = np.nan
        data_array[np.isclose(data_array, GMRT_NODATA_VALUE, rtol=0.0, atol=1.0)] = np.nan
        data_array[data_array < REALISTIC_ELEVATION_MIN_M] = np.nan
        data_array[data_array > REALISTIC_ELEVATION_MAX_M] = np.nan
        return data_array

    def _elevation_source_nodata(self, dataset):
        """Nodata value to honor while resampling an elevation grid.

        A finite band nodata tag is used as-is. GMRT split files tag nodata as
        NaN but still store empty cells as -99999, which bilinear resampling
        would otherwise blend into real depths.
        """
        nodata = getattr(dataset, "nodata", None)
        try:
            if nodata is not None and np.isfinite(float(nodata)):
                return float(nodata)
        except (TypeError, ValueError):
            pass
        return float(GMRT_NODATA_VALUE)

    def _read_elevation_array(self, dataset, out_height, out_width, window=None):
        """Read one elevation band, optionally resampled, without blending fill values."""
        out_height = max(1, int(out_height))
        out_width = max(1, int(out_width))
        if window is None:
            native_h = int(dataset.height)
            native_w = int(dataset.width)
            left, bottom, right, top = (
                dataset.bounds.left,
                dataset.bounds.bottom,
                dataset.bounds.right,
                dataset.bounds.top,
            )
        else:
            native_h = max(1, int(round(window.height)))
            native_w = max(1, int(round(window.width)))
            left, bottom, right, top = window_bounds(window, dataset.transform)

        src_nodata = self._elevation_source_nodata(dataset)
        band_nodata = getattr(dataset, "nodata", None)
        band_nodata_matches = False
        try:
            band_nodata_matches = (
                band_nodata is not None
                and np.isfinite(float(band_nodata))
                and abs(float(band_nodata) - src_nodata) <= 1.0
            )
        except (TypeError, ValueError):
            band_nodata_matches = False

        needs_resample = native_h != out_height or native_w != out_width
        # Downsampling a grid whose nodata tag does not cover the fill blends
        # -99999 into neighboring depths and pins the color scale to the fill.
        if needs_resample and not band_nodata_matches and getattr(dataset, "crs", None) is not None:
            try:
                from rasterio.vrt import WarpedVRT

                dst_transform = transform.from_bounds(left, bottom, right, top, out_width, out_height)
                with WarpedVRT(
                    dataset,
                    src_crs=dataset.crs,
                    crs=dataset.crs,
                    transform=dst_transform,
                    width=out_width,
                    height=out_height,
                    resampling=Resampling.bilinear,
                    src_nodata=src_nodata,
                    nodata=src_nodata,
                ) as warped:
                    return warped.read(1)
            except Exception:
                traceback.print_exc()

        read_kwargs = {}
        if window is not None:
            read_kwargs["window"] = window
        if needs_resample:
            read_kwargs["out_shape"] = (out_height, out_width)
            read_kwargs["resampling"] = Resampling.bilinear
        return dataset.read(1, **read_kwargs)

    def _set_backscatter_nan_cutoff(self, value, update_entry=True):
        """Persist backscatter NaN cutoff and optionally synchronize the UI entry."""
        try:
            cutoff = float(value)
        except (TypeError, ValueError):
            return False
        self.backscatter_nan_value = cutoff
        if update_entry:
            if hasattr(self, "_set_deferred_field_by_attr"):
                self._set_deferred_field_by_attr("backscatter_nan_entry", f"{cutoff:g}")
            elif hasattr(self, "backscatter_nan_entry"):
                self.backscatter_nan_entry.blockSignals(True)
                self.backscatter_nan_entry.setText(f"{cutoff:g}")
                self.backscatter_nan_entry.blockSignals(False)
        return True

    def _apply_backscatter_nan_filter(self, data_array):
        """Apply configured backscatter NaN sentinel filtering in place and return the array."""
        if data_array is None:
            return data_array
        cutoff = self._get_backscatter_nan_cutoff()
        atol = max(1e-6, abs(cutoff) * 1e-9)
        data_array[np.isclose(data_array, cutoff, rtol=0.0, atol=atol)] = np.nan
        return data_array

    def _on_backscatter_nan_value_changed(self):
        """Debounce backscatter NaN sentinel edits before applying to loaded backscatter raster."""
        if not hasattr(self, "_backscatter_nan_update_timer"):
            self._backscatter_nan_update_timer = QTimer()
            self._backscatter_nan_update_timer.setSingleShot(True)
            self._backscatter_nan_update_timer.timeout.connect(self._apply_backscatter_nan_value_changed)
        self._backscatter_nan_update_timer.stop()
        self._backscatter_nan_update_timer.start(450)

    def _apply_backscatter_nan_value_changed(self):
        """Apply user-entered backscatter NaN sentinel and refresh backscatter overlay if loaded."""
        if not hasattr(self, "backscatter_nan_entry"):
            return
        raw = self.backscatter_nan_entry.text().strip()
        if not raw:
            return
        try:
            cutoff = float(raw)
        except ValueError:
            return
        if not self._set_backscatter_nan_cutoff(cutoff, update_entry=True):
            return
        if getattr(self, "backscatter_geotiff_path", None) and self.geotiff_data_array is not None:
            self._rewarp_backscatter_align_to_bathy()
            # Invalidate cached area stats so histogram/image use the new NaN cutoff.
            self.backscatter_box_stats = None
            try:
                xlim = self.ax.get_xlim()
                ylim = self.ax.get_ylim()
                self._plot_survey_plan(preserve_view_limits=True)
                if xlim and ylim:
                    self.ax.set_xlim(xlim)
                    self.ax.set_ylim(ylim)
                self.canvas.draw_idle()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            # If stats dialog is open, recompute and refresh immediately.
            if getattr(self, "backscatter_stats_dialog", None) is not None:
                try:
                    self.backscatter_box_stats = self._compute_backscatter_box_stats()
                    self._show_backscatter_stats_dialog()
                except Exception:
                    logger.debug("Error ignored", exc_info=True)

    def _on_geotiff_nan_value_changed(self):
        """Debounce NaN threshold edits before applying to the loaded raster."""
        if not hasattr(self, "_geotiff_nan_update_timer"):
            self._geotiff_nan_update_timer = QTimer()
            self._geotiff_nan_update_timer.setSingleShot(True)
            self._geotiff_nan_update_timer.timeout.connect(self._apply_geotiff_nan_value_changed)
        self._geotiff_nan_update_timer.stop()
        self._geotiff_nan_update_timer.start(450)

    def _apply_geotiff_nan_value_changed(self):
        """Apply user-entered NaN threshold and refresh loaded GeoTIFF if needed."""
        if not hasattr(self, "geotiff_nan_entry"):
            return
        raw = self.geotiff_nan_entry.text().strip()
        if not raw:
            return
        try:
            cutoff = float(raw)
        except ValueError:
            return
        if not self._set_geotiff_nan_cutoff(cutoff, update_entry=True):
            return
        if self.geotiff_dataset_original is not None:
            self._reload_geotiff_at_current_zoom()

    def _cancel_geotiff_loading(self):
        """Cancel the current GeoTIFF loading operation."""
        self.loading_cancelled = True
        if hasattr(self, 'set_cal_info_text'):
            self.set_cal_info_text("GeoTIFF loading cancelled.")
        elif hasattr(self, 'set_ref_info_text'):
            self.set_ref_info_text("GeoTIFF loading cancelled.")

    def _window_read_shape(self, native_rows, native_cols):
        """Rows, columns and downsample factor for reading a window."""
        if self.dynamic_resolution_enabled:
            return working_grid_shape(native_rows, native_cols, self._grid_long_side_budget())
        return max(1, native_rows), max(1, native_cols), 1

    def _read_wgs84_window(self, dataset, expanded_xlim, expanded_ylim):
        """Read the window of a lat/lon grid that covers the view."""
        plot_left, plot_right = expanded_xlim
        plot_bottom, plot_top = expanded_ylim

        # Calculate pixel indices for the visible region
        transform_obj = dataset.transform
        row_min, col_min = rowcol(transform_obj, plot_left, plot_top)
        row_max, col_max = rowcol(transform_obj, plot_right, plot_bottom)

        # Ensure bounds are within dataset and handle edge cases
        row_min = max(0, int(row_min))
        row_max = min(dataset.height, int(row_max))
        col_min = max(0, int(col_min))
        col_max = min(dataset.width, int(col_max))

        # Ensure we have a valid region (at least 1 pixel)
        if row_max <= row_min:
            row_max = min(row_min + 1, dataset.height)
        if col_max <= col_min:
            col_max = min(col_min + 1, dataset.width)

        # Add additional padding around the visible region to ensure full coverage
        padding = max(100, min(200, (row_max - row_min) // 2))
        row_min = max(0, row_min - padding)
        row_max = min(dataset.height, row_max + padding)
        col_min = max(0, col_min - padding)
        col_max = min(dataset.width, col_max + padding)

        # Final validation - ensure we have a reasonable region size
        if (row_max - row_min) < 10 or (col_max - col_min) < 10:
            print(f"Warning: Region too small ({row_max-row_min}x{col_max-col_min}), using full dataset")
            row_min, row_max = 0, dataset.height
            col_min, col_max = 0, dataset.width

        # Fit the visible window to the screen. A window already that small
        # stays at native resolution.
        out_height, out_width, downsample_factor = self._window_read_shape(
            row_max - row_min, col_max - col_min
        )

        # Read the visible region, resampling instead of keeping every nth cell.
        window = Window.from_slices((row_min, row_max), (col_min, col_max))
        data = self._read_elevation_array(dataset, out_height, out_width, window=window)
        left, bottom, right, top = window_bounds(window, dataset.transform)
        return data, [left, right, bottom, top], downsample_factor

    def _read_projected_window_as_wgs84(self, dataset, expanded_xlim, expanded_ylim, full_extent):
        """Read a projected grid under the view and reproject it to lat/lon.

        The lat/lon box is the view with its margin, cut to the grid's lat/lon
        bounds. The cells read are those whose area covers that box, found by
        tracing its edges into the grid's projection, not just its corners.
        The cells are reduced to the screen budget first and then reprojected,
        so the cost stays close to that of a plain read.

        Returns (data, [west, east, south, north], downsample_factor), or None
        when the view misses the grid.
        """
        full_w, full_e, full_s, full_n = (float(v) for v in full_extent)
        west = max(float(min(expanded_xlim)), full_w)
        east = min(float(max(expanded_xlim)), full_e)
        south = max(float(min(expanded_ylim)), full_s)
        north = min(float(max(expanded_ylim)), full_n)
        if east <= west or north <= south:
            return None

        # Cells whose area covers the lat/lon box, plus two for bilinear.
        x0, y0, x1, y1 = rasterio.warp.transform_bounds(
            "EPSG:4326", dataset.crs, west, south, east, north, densify_pts=21
        )
        inv = ~dataset.transform
        cols, rows = zip(*(inv * (x, y) for x in (x0, x1) for y in (y0, y1)))
        pad = 2
        row_min = max(0, int(np.floor(min(rows))) - pad)
        row_max = min(int(dataset.height), int(np.ceil(max(rows))) + pad)
        col_min = max(0, int(np.floor(min(cols))) - pad)
        col_max = min(int(dataset.width), int(np.ceil(max(cols))) + pad)
        if row_max <= row_min or col_max <= col_min:
            return None

        native_rows = row_max - row_min
        native_cols = col_max - col_min
        out_height, out_width, downsample_factor = self._window_read_shape(native_rows, native_cols)
        window = Window.from_slices((row_min, row_max), (col_min, col_max))
        data = np.asarray(
            self._read_elevation_array(dataset, out_height, out_width, window=window),
            dtype=float,
        )
        self._apply_geotiff_nan_filter(data)
        src_left, src_bottom, src_right, src_top = window_bounds(window, dataset.transform)

        # Lat/lon cells about as fine as the cells read: the window's lat/lon
        # span over the cells read gives degrees per cell.
        win_w, win_s, win_e, win_n = self._transform_bounds_to_wgs84(
            src_left, src_bottom, src_right, src_top, dataset.crs
        )
        step_x = max((win_e - win_w) / data.shape[1], 1e-12)
        step_y = max((win_n - win_s) / data.shape[0], 1e-12)
        dst_cols = max(2, int(np.ceil((east - west) / step_x)))
        dst_rows = max(2, int(np.ceil((north - south) / step_y)))

        destination = np.full((dst_rows, dst_cols), np.nan, dtype=float)
        reproject(
            source=data,
            destination=destination,
            src_transform=transform.from_bounds(
                src_left, src_bottom, src_right, src_top, data.shape[1], data.shape[0]
            ),
            src_crs=dataset.crs,
            src_nodata=np.nan,
            dst_transform=transform.from_bounds(west, south, east, north, dst_cols, dst_rows),
            dst_crs="EPSG:4326",
            dst_nodata=np.nan,
            resampling=Resampling.bilinear,
        )
        return destination, [west, east, south, north], downsample_factor

    def _load_geotiff_at_resolution(self, zoom_level=None):
        """Load GeoTIFF data at the specified resolution based on zoom level."""
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_dataset_original is None:
            return False

        # Dynamic resolution fits the visible window to the screen. Full
        # resolution of that window is used once it is already small enough.
        # zoom_level is retained for callers that still track the view ratio.
        if zoom_level is not None and self.dynamic_resolution_enabled:
            self.geotiff_zoom_level = max(0.01, min(10.0, float(zoom_level)))

        try:
            # Use current axes limits (call canvas.draw() before this if limits just changed)
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()

            # Get the full extent of the original GeoTIFF
            if self.geotiff_dataset_original.crs != "EPSG:4326":
                bounds = self.geotiff_dataset_original.bounds
                left, bottom, right, top = self._transform_bounds_to_wgs84(
                    bounds.left,
                    bounds.bottom,
                    bounds.right,
                    bounds.top,
                    self.geotiff_dataset_original.crs,
                )
                full_extent = [left, right, bottom, top]
            else:
                bounds = self.geotiff_dataset_original.bounds
                full_extent = [bounds.left, bounds.right, bounds.bottom, bounds.top]

            # Calculate the visible region in the original dataset
            left, right, bottom, top = full_extent

            # Add a buffer to the view extent to ensure full coverage (10% of view size)
            view_width = xlim[1] - xlim[0]
            view_height = ylim[1] - ylim[0]
            buffer_x = view_width * 0.1
            buffer_y = view_height * 0.1

            # Expand view limits with buffer
            expanded_xlim = (xlim[0] - buffer_x, xlim[1] + buffer_x)
            expanded_ylim = (ylim[0] - buffer_y, ylim[1] + buffer_y)

            dataset = self.geotiff_dataset_original
            started = time.perf_counter()
            if dataset.crs is not None and dataset.crs != "EPSG:4326":
                # Projected grid (UTM, Web Mercator...): read the cells under
                # the view, then reproject them onto a lat/lon grid. Stretching
                # the projected window onto a lat/lon box puts features in the
                # wrong place, most of all away from a UTM zone's centre.
                loaded = self._read_projected_window_as_wgs84(
                    dataset, expanded_xlim, expanded_ylim, full_extent
                )
                if loaded is None:
                    return False
                data, region_extent, downsample_factor = loaded
            else:
                data, region_extent, downsample_factor = self._read_wgs84_window(
                    dataset, expanded_xlim, expanded_ylim
                )
            logger.debug(
                "GeoTIFF window loaded: %dx%d in %.0f ms%s",
                data.shape[1], data.shape[0], (time.perf_counter() - started) * 1000.0,
                " (reprojected)" if dataset.crs is not None and dataset.crs != "EPSG:4326" else "",
            )

            # Filter Z-values (user-configurable sentinel and grid-fill values)
            data = np.asarray(data, dtype=float)
            self._apply_geotiff_nan_filter(data)

            # Validate the extent to prevent flipping
            if region_extent[1] <= region_extent[0] or region_extent[3] <= region_extent[2]:
                print(f"Warning: Invalid extent calculated: {region_extent}. Skipping resolution update.")
                return False

            # Update the current data and extent
            self.geotiff_data_array = data.astype(float)
            self.geotiff_extent = region_extent
            self.geotiff_current_resolution = downsample_factor

            if hasattr(self, "_rewarp_backscatter_align_to_bathy"):
                self._rewarp_backscatter_align_to_bathy()

            return True

        except Exception as e:
            print(f"Error loading GeoTIFF at resolution: {e}")
            return False

    def _reload_geotiff_at_current_zoom(self):
        """Reload GeoTIFF data at the current zoom level."""
        if self.geotiff_dataset_original is not None:
            # Use the last user-set view limits (from zoom/pan operations) instead of current limits
            # This ensures we preserve the user's intended zoom level
            if hasattr(self, '_last_user_xlim') and hasattr(self, '_last_user_ylim'):
                current_xlim = self._last_user_xlim
                current_ylim = self._last_user_ylim
            else:
                # Fallback to current limits if not set
                current_xlim = self.ax.get_xlim()
                current_ylim = self.ax.get_ylim()

            # Store the current view limits for restoration
            self._current_view_limits = (current_xlim, current_ylim)

            success = self._load_geotiff_at_resolution()
            if success:
                # The visible lines stay. Only the depth image is replaced.
                terrain_only = getattr(self, "map_view", None) is not None
                if terrain_only:
                    self._maplibre_terrain_only = True
                try:
                    self._plot_survey_plan(preserve_view_limits=True)
                finally:
                    if terrain_only:
                        self._maplibre_terrain_only = False
                if hasattr(self, "_on_geotiff_loaded_line_info_depth"):
                    self._on_geotiff_loaded_line_info_depth()
                if hasattr(self, "_update_roll_line_info_labels"):
                    self._update_roll_line_info_labels()

                # Ensure limits are set correctly (in case _plot_survey_plan didn't preserve them due to aspect ratio)
                # Use the stored limits to maintain user's zoom level
                self.ax.set_xlim(current_xlim)
                self.ax.set_ylim(current_ylim)

                if getattr(self, "map_view", None) is None:
                    self.canvas.draw_idle()

                # Update info text to show current resolution
                if not self.dynamic_resolution_enabled:
                    resolution_text = "GeoTIFF resolution: Full resolution (dynamic resolution disabled)"
                else:
                    resolution_text = f"GeoTIFF resolution: {self.geotiff_current_resolution}x downsampling"

                if hasattr(self, 'set_cal_info_text'):
                    self.set_cal_info_text(resolution_text)
                elif hasattr(self, 'set_ref_info_text'):
                    self.set_ref_info_text(resolution_text)
            else:
                # Fallback: keep current view and show warning
                if hasattr(self, 'set_cal_info_text'):
                    self.set_cal_info_text("Warning: Could not update GeoTIFF resolution. Using current view.")
                elif hasattr(self, 'set_ref_info_text'):
                    self.set_ref_info_text("Warning: Could not update GeoTIFF resolution. Using current view.")

    def _apply_map_zoom_limits_and_reload_geotiff(self, xlim, ylim):
        """Set map limits, sync zoom/user state, and reload GeoTIFF for the view.

        Programmatic zoom (toolbar buttons) must update ``geotiff_zoom_level`` and
        redraw before ``_load_geotiff_at_resolution`` runs; otherwise dynamic
        resolution stays on the old (e.g. zoomed-out) downsampling and the
        raster looks blocky until a manual zoom refreshes it.
        """
        if hasattr(self, "_zoom_timer"):
            self._zoom_timer.stop()
        if hasattr(self, "_limit_change_timer"):
            self._limit_change_timer.stop()

        self.current_xlim = xlim
        self.current_ylim = ylim
        self._commit_map_limits(xlim, ylim)

        ref_extent = self._dynamic_resolution_reference_extent()
        if ref_extent is not None and self.geotiff_dataset_original is not None:
            if getattr(self, "dynamic_resolution_enabled", True):
                full_width = ref_extent[1] - ref_extent[0]
                full_height = ref_extent[3] - ref_extent[2]
                current_width = xlim[1] - xlim[0]
                current_height = ylim[1] - ylim[0]
                width_ratio = current_width / full_width if full_width > 0 else 1.0
                height_ratio = current_height / full_height if full_height > 0 else 1.0
                new_zoom_level = max(width_ratio, height_ratio)
                new_zoom_level = max(0.01, min(10.0, new_zoom_level))
                self.geotiff_zoom_level = new_zoom_level

            success = self._load_geotiff_at_resolution()
            if success:
                self._plot_survey_plan(preserve_view_limits=True)
                if hasattr(self, "_on_geotiff_loaded_line_info_depth"):
                    self._on_geotiff_loaded_line_info_depth()
                if hasattr(self, "_update_roll_line_info_labels"):
                    self._update_roll_line_info_labels()
            else:
                self.canvas.draw_idle()
        else:
            self.canvas.draw_idle()
        if hasattr(self, "_fit_maplibre_to_limits"):
            self._fit_maplibre_to_limits(xlim, ylim)
        elif hasattr(self, "_fit_maplibre_to_axes"):
            self._fit_maplibre_to_axes()

    def _commit_map_limits(self, xlim, ylim):
        """Apply a lon/lat window. A fixed-aspect axes would otherwise ignore it."""
        ax = getattr(self, "ax", None)
        self._setting_limits_programmatically = True
        try:
            if ax is not None:
                ax.set_aspect("auto")
                ax.set_xlim(xlim)
                ax.set_ylim(ylim)
        finally:
            self._setting_limits_programmatically = False
        self.current_xlim = xlim
        self.current_ylim = ylim
        self._last_user_xlim = xlim
        self._last_user_ylim = ylim

    def _clear_rapid_zoom_mode(self):
        """Clear the rapid zoom mode flag."""
        if hasattr(self, '_rapid_zoom_mode'):
            del self._rapid_zoom_mode
        # Reset cumulative zoom change after rapid zooming stops
        if hasattr(self, '_cumulative_zoom_change'):
            self._cumulative_zoom_change = 0.0
        if hasattr(self, '_zoom_operation_count'):
            self._zoom_operation_count = 0

        # Trigger a resolution update after rapid zooming stops to ensure proper resolution
        if (self.geotiff_dataset_original is not None and
            hasattr(self, 'geotiff_zoom_level')):
            # Use a short delay to ensure the view has settled
            if not hasattr(self, '_zoom_timer'):
                self._zoom_timer = QTimer()
                self._zoom_timer.setSingleShot(True)
                self._zoom_timer.timeout.connect(self._reload_geotiff_at_current_zoom)
            self._zoom_timer.stop()
            self._zoom_timer.start(500)

    def _clear_panning_mode(self):
        """Clear the panning mode flag."""
        if hasattr(self, '_panning_mode'):
            del self._panning_mode

    def _open_dyn_vert_exag_dialog(self):
        """Open dialog to edit dynamic vertical exaggeration breakpoint tables."""
        defaults = self._default_vert_exag_table()
        current = getattr(self, "vert_exag_table", None) or defaults
        dialog = DynVertExagDialog(self, current, defaults)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return

        self.vert_exag_table = self._normalize_vert_exag_table(dialog.get_table_rows())
        self._save_vert_exag_table()

        if hasattr(self, "set_cal_info_text") and hasattr(self, "param_notebook") and self.param_notebook.currentIndex() == 0:
            self.set_cal_info_text("Dynamic vertical exaggeration table updated.")
        elif hasattr(self, "set_ref_info_text") and hasattr(self, "param_notebook") and self.param_notebook.currentIndex() == 1:
            self.set_ref_info_text("Dynamic vertical exaggeration table updated.")
        elif hasattr(self, "set_line_info_text") and hasattr(self, "param_notebook") and self.param_notebook.currentIndex() == 2:
            self.set_line_info_text("Dynamic vertical exaggeration table updated.")

        if self.geotiff_data_array is not None and self.hillshade_vs_slope_viz_mode == "hillshade":
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan()
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()

    def _update_shaded_relief_cmap_button(self):
        combo = getattr(self, "shaded_relief_cmap_combo", None)
        if combo is None:
            return
        cmap_name = self._normalize_shaded_relief_cmap(
            getattr(self, "shaded_relief_cmap", DEFAULT_SHADED_RELIEF_CMAP)
        )
        index = combo.findData(cmap_name)
        if index < 0:
            return
        combo.blockSignals(True)
        combo.setCurrentIndex(index)
        combo.blockSignals(False)

    def _on_shaded_relief_cmap_changed(self, _index=None):
        """Apply the Shaded Relief colormap chosen in Map Options."""
        combo = getattr(self, "shaded_relief_cmap_combo", None)
        if combo is None:
            return
        cmap_name = self._normalize_shaded_relief_cmap(combo.currentData())
        if cmap_name == getattr(self, "shaded_relief_cmap", None):
            return
        self.shaded_relief_cmap = cmap_name
        self._save_shaded_relief_cmap()

        cmap_label = self._shaded_relief_cmap_label()
        msg = f"Shaded Relief colormap: {cmap_label}"
        if hasattr(self, "param_notebook"):
            current_tab = self.param_notebook.currentIndex()
            if current_tab == 0 and hasattr(self, "set_cal_info_text"):
                self.set_cal_info_text(msg)
            elif current_tab == 1 and hasattr(self, "set_ref_info_text"):
                self.set_ref_info_text(msg)
            elif current_tab == 2 and hasattr(self, "set_line_info_text"):
                self.set_line_info_text(msg)

        if self.geotiff_data_array is not None and self.geotiff_display_mode in ("elevation", "elevation_dyn"):
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan()
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()

    def _toggle_dynamic_resolution(self):
        """Toggle dynamic resolution feature on/off."""
        self.dynamic_resolution_enabled = not self.dynamic_resolution_enabled
        status = "ON" if self.dynamic_resolution_enabled else "OFF"

        # Update dynamic resolution button
        if hasattr(self, 'dynamic_resolution_btn'):
            self.dynamic_resolution_btn.setText(f"Dyn Res: {status}")

        # Update info text
        if hasattr(self, 'set_cal_info_text'):
            self.set_cal_info_text(f"Dynamic resolution: {status}")
        elif hasattr(self, 'set_ref_info_text'):
            self.set_ref_info_text(f"Dynamic resolution: {status}")

        # Reload GeoTIFF with new resolution settings if a GeoTIFF is loaded
        if self.geotiff_dataset_original is not None:
            print(f"DEBUG: Dynamic resolution toggled to {status}, reloading GeoTIFF")
            # Use a short delay to ensure the toggle is complete
            if hasattr(self, '_zoom_timer'):
                self._zoom_timer.stop()
            self._zoom_timer = QTimer()
            self._zoom_timer.setSingleShot(True)
            self._zoom_timer.timeout.connect(self._reload_geotiff_at_current_zoom)
            self._zoom_timer.start(100)
        else:
            print(f"DEBUG: Dynamic resolution toggled to {status}, but no GeoTIFF loaded")

    def _reset_to_consistent_view(self):
        """Reset the plot view to the consistent limits that maintain window size."""
        if self.geotiff_extent is None:
            # No GeoTIFF loaded, use global limits
            self.ax.set_xlim(self.fixed_xlim)
            self.ax.set_ylim(self.fixed_ylim)
        else:
            # Use the calculated consistent limits
            self.ax.set_xlim(self.current_xlim)
            self.ax.set_ylim(self.current_ylim)
        self.canvas.draw_idle()

    def _sync_topography_button(self):
        """Enable Remove Topography GeoTIFF only while a land grid is loaded."""
        button = getattr(self, "remove_topography_btn", None)
        if button is None:
            return
        button.setEnabled(getattr(self, "topography_data_array", None) is not None)

    def _toggle_topography_geotiff(self):
        """Open a file selector and load a land GeoTIFF."""
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot load GeoTIFF.")
            return
        start_dir = getattr(self, "last_geotiff_dir", "") or ""
        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "Select Topography GeoTIFF",
            start_dir,
            "GeoTIFF files (*.tif *.tiff);;All files (*.*)",
        )
        if not file_path:
            return
        self.last_geotiff_dir = os.path.dirname(file_path)
        if hasattr(self, "_save_last_geotiff_dir"):
            self._save_last_geotiff_dir()
        self._load_topography_geotiff_from_path(file_path)

    def _unload_topography_geotiff(self):
        """Remove the land underlay."""
        self.topography_geotiff_path = None
        self.topography_data_array = None
        self.topography_extent = None
        self.topography_hillshade_plot = None
        self.topography_image_plot = None
        self._sync_topography_button()
        self._replot_after_topography_change()

    def _load_topography_geotiff_from_path(self, file_path, replot=True):
        """Read a topography GeoTIFF into its own grid and redraw the map."""
        if not file_path or not os.path.isfile(file_path):
            return False
        if not GEOSPATIAL_LIBS_AVAILABLE or rasterio is None:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot load GeoTIFF.")
            return False
        try:
            data, extent = self._read_wgs84_geotiff_array(file_path)
        except Exception as e:
            self._show_message("error", "Topography GeoTIFF", f"Could not load topography GeoTIFF:\n{e}")
            return False
        if data is None or not np.any(np.isfinite(data)):
            self._show_message("warning", "Topography GeoTIFF", "The selected GeoTIFF has no usable elevation values.")
            return False
        self.topography_data_array = data
        self.topography_extent = extent
        self.topography_geotiff_path = file_path
        self._sync_topography_button()
        if replot:
            self._replot_after_topography_change()
        return True

    def _replot_after_topography_change(self):
        if not hasattr(self, "canvas") or not hasattr(self, "_plot_survey_plan"):
            return
        try:
            preserve = getattr(self, "geotiff_data_array", None) is not None
            xlim = self.ax.get_xlim() if preserve and hasattr(self, "ax") else None
            ylim = self.ax.get_ylim() if preserve and hasattr(self, "ax") else None
            self._plot_survey_plan(preserve_view_limits=preserve)
            if preserve and xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            traceback.print_exc()

    def _read_wgs84_geotiff_array(self, file_path):
        """Return (array, [left, right, bottom, top]) in WGS84 for a GeoTIFF."""
        with rasterio.open(file_path) as src:
            target_h, target_w, _downsample = working_grid_shape(
                src.height, src.width, self._grid_long_side_budget()
            )
            data = src.read(1, out_shape=(target_h, target_w), resampling=Resampling.bilinear)
            data = data.astype(float)
            nodata = getattr(src, "nodata", None)
            try:
                if nodata is not None and np.isfinite(float(nodata)):
                    atol = max(1e-6, abs(float(nodata)) * 1e-9)
                    data[np.isclose(data, float(nodata), rtol=0.0, atol=atol)] = np.nan
            except (TypeError, ValueError):
                pass
            cutoff = self._get_geotiff_nan_cutoff() if hasattr(self, "_get_geotiff_nan_cutoff") else -99999.0
            data[np.isclose(data, float(cutoff), rtol=0.0, atol=1e-6)] = np.nan

            src_crs = src.crs
            bounds = src.bounds
            if src_crs is None or src_crs == "EPSG:4326":
                return data, [bounds.left, bounds.right, bounds.bottom, bounds.top]

            dst_left, dst_bottom, dst_right, dst_top = rasterio.warp.transform_bounds(
                src_crs, "EPSG:4326",
                float(bounds.left), float(bounds.bottom), float(bounds.right), float(bounds.top),
                densify_pts=21,
            )
            scaled_transform = src.transform * src.transform.scale(
                src.width / data.shape[1],
                src.height / data.shape[0],
            )
            destination = np.full(data.shape, np.nan, dtype=float)
            reproject(
                source=data,
                destination=destination,
                src_transform=scaled_transform,
                src_crs=src_crs,
                src_nodata=np.nan,
                dst_transform=transform.from_bounds(
                    dst_left, dst_bottom, dst_right, dst_top, data.shape[1], data.shape[0]
                ),
                dst_crs="EPSG:4326",
                dst_nodata=np.nan,
                resampling=Resampling.bilinear,
            )
            return destination, [dst_left, dst_right, dst_bottom, dst_top]

    def _topography_path_for_export(self, export_dir=None):
        """Portable topography GeoTIFF path for a survey GeoJSON, or None."""
        path = getattr(self, "topography_geotiff_path", None)
        if not path or not os.path.isfile(path):
            return None
        if hasattr(self, "_path_for_params_sidecar"):
            return self._path_for_params_sidecar(path, export_dir)
        return os.path.abspath(path)

    def _stamp_topography_export_path(self, properties, export_dir=None):
        """Add topography_geotiff_path to a GeoJSON properties dict when a land file is loaded."""
        if not isinstance(properties, dict):
            return properties
        if hasattr(self, "_stamp_layer_visibility"):
            self._stamp_layer_visibility(properties, overview=False)
        path = self._topography_path_for_export(export_dir)
        if path:
            properties["topography_geotiff_path"] = path
        return properties

    def _maybe_load_topography_geotiff(self, stored_path, base_dir=None):
        """Load a topography GeoTIFF saved in a survey file, when the path still exists."""
        if not stored_path:
            return False
        path = stored_path
        if hasattr(self, "_resolve_import_sidecar_path"):
            path = self._resolve_import_sidecar_path(stored_path, base_dir)
        if not path or not os.path.isfile(path):
            return False
        existing = getattr(self, "topography_geotiff_path", None)
        if (
            existing
            and getattr(self, "topography_data_array", None) is not None
            and os.path.normcase(os.path.abspath(existing)) == os.path.normcase(os.path.abspath(path))
        ):
            return True
        return bool(self._load_topography_geotiff_from_path(path))

    def _load_geotiff(self):
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot load GeoTIFF.")
            return

        file_path, _ = QFileDialog.getOpenFileName(
            self,
            "Select GeoTIFF File",
            self.last_geotiff_dir,
            "GeoTIFF files (*.tif *.tiff);;All files (*.*)"
        )
        if not file_path:
            return
        self.last_geotiff_dir = os.path.dirname(file_path)
        self._save_last_geotiff_dir()

        # Check file size before loading
        file_size_mb = os.path.getsize(file_path) / (1024 * 1024)
        use_background_loading = False

        if file_size_mb > 1000:  # 1GB threshold - use background loading
            response = self._ask_yes_no(
                "Very Large File Warning",
                f"GeoTIFF file is {file_size_mb:.1f} MB. This is a very large file that may take several minutes to load.\n\n"
                "Would you like to load it in the background? (Recommended)\n"
                "Or cancel and use a smaller file for better performance."
            )
            if not response:
                return
            use_background_loading = True
        elif file_size_mb > 500:  # 500MB threshold
            response = self._ask_yes_no(
                "Large File Warning",
                f"GeoTIFF file is {file_size_mb:.1f} MB. Large files may take a long time to load and could cause the application to freeze.\n\n"
                "Would you like to continue? Consider using a smaller or downsampled file for better performance."
            )
            if not response:
                return

        self._load_geotiff_from_path(
            file_path,
            use_background_loading=use_background_loading,
            bathy_source_tag=None,
        )

    def _load_geotiff_from_path(self, file_path, use_background_loading=False,
                                auto_zoom_to_geotiff=True, bathy_source_tag=None):
        """Load and display a GeoTIFF from the given path. Used by Load
        GeoTIFF and by GMRT download.

        ``bathy_source_tag`` is the short Download Data origin tag for export
        filenames (``GMRT``, ``GEBCO``, ``NCEI``, ``CCOM``), or ``None`` when
        the grid came from Load GeoTIFF / import / unknown.

        ``auto_zoom_to_geotiff`` (default ``True``) controls whether the map
        view snaps to the GeoTIFF's bounds after loading. Direct "Load
        GeoTIFF" actions want this; the post-import GMRT callback passes
        ``False`` so that the previously established plan-bounds zoom is
        preserved (the GMRT-callback re-zooms to the active tab's plan
        explicitly after the load completes)."""
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot load GeoTIFF.")
            return
        if not file_path or not os.path.isfile(file_path):
            return
        self.current_geotiff_bathy_source_tag = bathy_source_tag
        self.last_geotiff_dir = os.path.dirname(file_path)
        if hasattr(self, '_save_last_geotiff_dir'):
            self._save_last_geotiff_dir()

        file_size_mb = os.path.getsize(file_path) / (1024 * 1024)

        # Show loading progress
        progress_window = QDialog(self)
        progress_window.setWindowTitle("Loading GeoTIFF")
        progress_window.setModal(True)
        progress_layout = QVBoxLayout(progress_window)

        progress_label = QLabel("Opening GeoTIFF file...")
        progress_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        progress_layout.addWidget(progress_label)

        progress_bar = QProgressBar()
        progress_bar.setRange(0, 0)  # Indeterminate mode
        progress_layout.addWidget(progress_bar)

        # Add cancel button for background loading
        if use_background_loading:
            cancel_button = QPushButton("Cancel Loading")
            cancel_button.clicked.connect(lambda: setattr(self, 'loading_cancelled', True))
            cancel_button.clicked.connect(progress_window.reject)
            progress_layout.addWidget(cancel_button)
            self.loading_cancelled = False

        progress_window.show()
        QApplication.processEvents()

        try:
            if self.geotiff_dataset_original:  # Close previously opened dataset
                self.geotiff_dataset_original.close()

            # Update progress
            progress_label.setText("Opening raster dataset...")
            QApplication.processEvents()

            # Add timeout for opening large files
            timeout_seconds = 30 if file_size_mb > 500 else 10

            # For very large files, just proceed with normal loading but show progress
            # The timeout will be handled by the progress window and user can cancel
            self.geotiff_dataset_original = rasterio.open(file_path)
            self._profile_grid_cache = None

            # Fit the first view to the screen. Zooming in loads the real cells
            # for that smaller window, up to the same pixel budget.
            src_height = self.geotiff_dataset_original.height
            src_width = self.geotiff_dataset_original.width
            target_height, target_width, downsample_factor = working_grid_shape(
                src_height, src_width, self._grid_long_side_budget()
            )
            if downsample_factor > 1:
                progress_label.setText(
                    f"Large file detected. Resampling to {target_width}×{target_height} for display..."
                )
                QApplication.processEvents()

            # Check if loading was cancelled
            if hasattr(self, 'loading_cancelled') and self.loading_cancelled:
                progress_window.close()
                return

            # Reproject GeoTIFF data to WGS84 (EPSG:4326) for consistent plotting
            src_crs = self.geotiff_dataset_original.crs
            dst_crs = "EPSG:4326"

            if src_crs != dst_crs:
                progress_label.setText(f"Reprojecting from {src_crs} to {dst_crs}...")
                QApplication.processEvents()

                # Calculate destination transform and dimensions
                left, bottom, right, top = self.geotiff_dataset_original.bounds.left, self.geotiff_dataset_original.bounds.bottom, \
                    self.geotiff_dataset_original.bounds.right, self.geotiff_dataset_original.bounds.top

                # Transform bounds to destination CRS using densified edges for accuracy.
                try:
                    dst_left, dst_bottom, dst_right, dst_top = rasterio.warp.transform_bounds(
                        src_crs,
                        dst_crs,
                        float(left),
                        float(bottom),
                        float(right),
                        float(top),
                        densify_pts=21,
                    )
                except Exception:
                    transformer_bounds = pyproj.Transformer.from_crs(src_crs, dst_crs, always_xy=True)
                    dst_left, dst_bottom = transformer_bounds.transform(left, bottom)
                    dst_right, dst_top = transformer_bounds.transform(right, top)

                # Resample while reprojecting so the overview matches the screen grid size.
                reprojected_data = np.empty((target_height, target_width), dtype=np.float32)
                nodata_arg = self._elevation_source_nodata(self.geotiff_dataset_original)

                # Check if loading was cancelled before reprojection
                if hasattr(self, 'loading_cancelled') and self.loading_cancelled:
                    progress_window.close()
                    return

                reproject_kwargs = {
                    "src_nodata": nodata_arg,
                    "dst_nodata": nodata_arg,
                }
                reproject(
                    source=rasterio.band(self.geotiff_dataset_original, 1),
                    destination=reprojected_data,
                    src_transform=self.geotiff_dataset_original.transform,
                    src_crs=src_crs,
                    dst_transform=transform.from_bounds(dst_left, dst_bottom, dst_right, dst_top, target_width, target_height),
                    dst_crs=dst_crs,
                    resampling=Resampling.bilinear,
                    **reproject_kwargs,
                )
                self.geotiff_data_array = reprojected_data.astype(float)
                self.geotiff_extent = [dst_left, dst_right, dst_bottom, dst_top]
                # Store original full extent for profile calculations (always use full extent for profiles)
                self.geotiff_original_extent = [dst_left, dst_right, dst_bottom, dst_top]

                # Create transformers for picking if reprojection happened
                self.wgs84_to_geotiff_transformer = pyproj.Transformer.from_crs(dst_crs, src_crs, always_xy=True)
                self.geotiff_to_wgs84_transformer = pyproj.Transformer.from_crs(src_crs, dst_crs, always_xy=True)

            else:  # Already WGS84
                progress_label.setText("Reading GeoTIFF data...")
                QApplication.processEvents()

                data = self._read_elevation_array(
                    self.geotiff_dataset_original,
                    target_height,
                    target_width,
                )
                self.geotiff_data_array = data.astype(float)

                bounds = self.geotiff_dataset_original.bounds
                self.geotiff_extent = [bounds.left, bounds.right, bounds.bottom, bounds.top]
                # Store original full extent for profile calculations (always use full extent for profiles)
                self.geotiff_original_extent = [bounds.left, bounds.right, bounds.bottom, bounds.top]
                self.wgs84_to_geotiff_transformer = None
                self.geotiff_to_wgs84_transformer = None

            # Filter Z-values: user-configurable low cutoff and non-negative values
            progress_label.setText("Processing elevation data...")
            QApplication.processEvents()
            self._set_geotiff_nan_cutoff(self._detect_geotiff_nan_cutoff_from_dataset(), update_entry=True)
            self._apply_geotiff_nan_filter(self.geotiff_data_array)

            # Store the full resolution data for dynamic loading
            self.geotiff_full_resolution = self.geotiff_data_array.copy()
            self.geotiff_current_resolution = downsample_factor
            self.geotiff_zoom_level = 1.0  # Start at full resolution

            # Close progress window
            progress_window.close()

            # Remember path for suggested export names (e.g. after calibration import)
            if hasattr(self, 'current_geotiff_path'):
                self.current_geotiff_path = file_path

            # Enable Remove GeoTIFF, Pick Center, and Zoom to GeoTIFF buttons
            if hasattr(self, 'remove_geotiff_btn'):
                self.remove_geotiff_btn.setEnabled(True)
            if hasattr(self, 'pick_center_btn'):
                self.pick_center_btn.setEnabled(True)
            if hasattr(self, 'performance_pick_center_btn'):
                self.performance_pick_center_btn.setEnabled(True)
            if hasattr(self, 'adcp_pick_circle1_center_btn'):
                self.adcp_pick_circle1_center_btn.setEnabled(True)
            if hasattr(self, '_update_adcp_button_states'):
                self._update_adcp_button_states()
            if hasattr(self, 'zoom_to_geotiff_btn'):
                self.zoom_to_geotiff_btn.setEnabled(True)
                # Make "Pick Center from GeoTIFF" button bold and orange after loading GeoTIFF
                self.pick_center_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
                if hasattr(self, 'performance_pick_center_btn'):
                    self.performance_pick_center_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
                if hasattr(self, 'adcp_pick_circle1_center_btn'):
                    self.adcp_pick_circle1_center_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
            # Reset Load GeoTIFF button to normal style after successful loading
            if hasattr(self, 'load_geotiff_btn'):
                self.load_geotiff_btn.setStyleSheet("")  # Reset to default style
            # Make "Draw Pitch Line" button bold and orange after loading GeoTIFF
            if hasattr(self, 'pick_pitch_line_btn'):
                self.pick_pitch_line_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
            # Make "Start Drawing Line" button bold and orange after loading GeoTIFF
            if hasattr(self, 'line_start_draw_btn'):
                self.line_start_draw_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")

            # Show success message
            filename = os.path.basename(file_path)
            if downsample_factor > 1:
                success_msg = f"GeoTIFF '{filename}' loaded successfully (resampled {downsample_factor}x for performance). Dynamic resolution enabled - zoom in for higher detail."
            else:
                success_msg = f"GeoTIFF '{filename}' loaded successfully. Dynamic resolution enabled - zoom in for higher detail."

            # Show message in activity log based on current tab
            current_tab = self.param_notebook.currentIndex() if hasattr(self, 'param_notebook') else 0
            if current_tab == 0 and hasattr(self, 'set_cal_info_text'):
                self.set_cal_info_text(success_msg)
            elif current_tab == 1 and hasattr(self, 'set_ref_info_text'):
                self.set_ref_info_text(success_msg)
            elif current_tab == 2 and hasattr(self, 'set_line_info_text'):
                self.set_line_info_text(success_msg)
            else:
                # Fallback: try to use any available method
                if hasattr(self, 'set_cal_info_text'):
                    self.set_cal_info_text(success_msg)
                elif hasattr(self, 'set_ref_info_text'):
                    self.set_ref_info_text(success_msg)
                elif hasattr(self, 'set_line_info_text'):
                    self.set_line_info_text(success_msg)

            if hasattr(self, "_rewarp_backscatter_align_to_bathy"):
                self._rewarp_backscatter_align_to_bathy()

            # Update the plot and zoom after loading
            self._plot_survey_plan()
            # Store the initial limits after first plot
            self.initial_geotiff_xlim = self.current_xlim
            self.initial_geotiff_ylim = self.current_ylim
            if auto_zoom_to_geotiff:
                self._zoom_to_geotiff()

            if hasattr(self, "_on_geotiff_loaded_performance_depth"):
                self._on_geotiff_loaded_performance_depth()
            if hasattr(self, "_on_geotiff_loaded_line_info_depth"):
                self._on_geotiff_loaded_line_info_depth()
            if hasattr(self, "_update_roll_line_info_labels"):
                self._update_roll_line_info_labels()

        except RasterioIOError as e:
            progress_window.destroy()
            self._show_message("error", "GeoTIFF Error", f"Could not open GeoTIFF file: {e}")
            self._clear_plot(full_clear=True)
        except Exception as e:
            progress_window.destroy()
            self._show_message("error", "GeoTIFF Error", f"An unexpected error occurred while loading GeoTIFF: {e}")
            self._clear_plot(full_clear=True)

        # Update profile window for active tab and refresh canvas
        if hasattr(self, '_draw_current_profile'):
            self._draw_current_profile()
        else:
            self._draw_crossline_profile()
        if hasattr(self, 'profile_canvas'):
            self.profile_canvas.draw()

    def _on_geotiff_display_mode_changed(self, mode_text):
        """Handle display mode selection from combo box."""
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot change display mode.")
            # Reset to previous mode
            if hasattr(self, 'elevation_slope_combo'):
                self._update_display_mode_combo()
            return

        if self.geotiff_data_array is None:
            self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first to change display mode.")
            # Reset to previous mode
            if hasattr(self, 'elevation_slope_combo'):
                self._update_display_mode_combo()
            return

        # Map combo box text to internal display modes.
        # A Kongsberg entry colors bathymetry by that system's depth modes.
        depth_system = next(
            (system for system, label in KONGSBERG_DEPTH_MODE_DISPLAY_LABELS.items() if label == mode_text),
            None,
        )
        if depth_system is not None:
            self.show_depth_modes_var = True
            self.depth_mode_system_var = depth_system
            self.geotiff_display_mode = "elevation_dyn"
            self.hillshade_vs_slope_viz_mode = "hillshade"
        elif mode_text == "Shaded Relief":
            self.show_depth_modes_var = False
            self.geotiff_display_mode = "elevation_dyn"
            self.hillshade_vs_slope_viz_mode = "hillshade"
        elif mode_text == "Shaded Slope":
            self.show_depth_modes_var = False
            self.geotiff_display_mode = "slope"
            self.hillshade_vs_slope_viz_mode = "hillshade"
        elif mode_text == "Hillshade":
            self.show_depth_modes_var = False
            self.geotiff_display_mode = "hillshade_only"
            self.hillshade_vs_slope_viz_mode = "hillshade"
        elif mode_text == "Slope":
            self.show_depth_modes_var = False
            self.geotiff_display_mode = "slope_viz"
            self.hillshade_vs_slope_viz_mode = "slope_viz"

        # --- Preserve current plot area ---
        xlim = self.ax.get_xlim()
        ylim = self.ax.get_ylim()
        self._plot_survey_plan()  # Re-plot with new display mode
        # Restore previous plot area if valid
        if xlim and ylim:
            self.ax.set_xlim(xlim)
            self.ax.set_ylim(ylim)
        self.canvas.draw_idle()

        # Report the current layer in the info/error box
        msg = f"Layer shown: {mode_text}"
        if hasattr(self, 'set_cal_info_text') and self.param_notebook.currentIndex() == 0:
            self.set_cal_info_text(msg)
        elif hasattr(self, 'set_ref_info_text') and self.param_notebook.currentIndex() == 1:
            self.set_ref_info_text(msg)

    def _update_display_mode_combo(self):
        """Update the combo box to reflect the current display mode."""
        if not hasattr(self, 'elevation_slope_combo'):
            return

        # Map internal display mode to combo box text
        depth_label = None
        if getattr(self, "show_depth_modes_var", False):
            depth_label = KONGSBERG_DEPTH_MODE_DISPLAY_LABELS.get(
                getattr(self, "depth_mode_system_var", None)
            )
        if depth_label:
            mode_text = depth_label
        elif self.geotiff_display_mode in ("elevation", "elevation_dyn"):
            mode_text = "Shaded Relief"
        elif self.geotiff_display_mode == "slope":
            mode_text = "Shaded Slope"
        elif self.geotiff_display_mode == "hillshade_only":
            mode_text = "Hillshade"
        elif self.geotiff_display_mode == "slope_viz":
            mode_text = "Slope"
        else:
            mode_text = "Shaded Relief"  # Default

        # Block signals to prevent triggering the change handler
        self.elevation_slope_combo.blockSignals(True)
        self.elevation_slope_combo.setCurrentText(mode_text)
        self.elevation_slope_combo.blockSignals(False)

    def _on_high_res_screenshot_changed(self, _state=None):
        """Use a larger on-screen depth picture while contours are shown."""
        checkbox = getattr(self, "high_res_screenshot_checkbox", None)
        self.high_res_screenshot_var = bool(checkbox.isChecked()) if checkbox is not None else True
        if hasattr(self, "_save_high_res_display"):
            self._save_high_res_display()
        if not getattr(self, "show_contours_var", False):
            return
        if getattr(self, "geotiff_data_array", None) is None:
            return
        if hasattr(self, "_sync_maplibre_bathymetry"):
            self._sync_maplibre_bathymetry()

    def _on_contour_checkbox_changed(self):
        """Handle checkbox change for showing/hiding contours."""
        # Get the checkbox state
        if hasattr(self, 'show_contours_checkbox'):
            is_checked = self.show_contours_checkbox.isChecked()
        else:
            is_checked = False

        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot show contours.")
            self.show_contours_var = False
            if hasattr(self, 'show_contours_checkbox'):
                self.show_contours_checkbox.setChecked(False)
            return

        if self.geotiff_data_array is None:
            self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first to show contours.")
            self.show_contours_var = False
            if hasattr(self, 'show_contours_checkbox'):
                self.show_contours_checkbox.setChecked(False)
            return

        # Update the variable based on checkbox state
        self.show_contours_var = is_checked

        # Preserve current plot area
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            # Restore previous plot area if valid
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            pass  # Silently handle errors

    def _on_contour_interval_changed(self):
        """Handle contour interval entry change with a short typing debounce."""
        if not hasattr(self, '_contour_interval_update_timer'):
            self._contour_interval_update_timer = QTimer()
            self._contour_interval_update_timer.setSingleShot(True)
            self._contour_interval_update_timer.timeout.connect(self._apply_contour_interval_changed)
        self._contour_interval_update_timer.start(450)

    def _apply_contour_interval_changed(self):
        """Apply contour interval updates after debounce delay."""
        # Keep all entry fields synchronized.
        # Sync all entry fields (calibration, reference, and line planning)
        try:
            if getattr(self, '_syncing_contour_interval', False):
                return  # Prevent infinite loop
            self._syncing_contour_interval = True
            try:
                # Try to get the value from whichever entry field exists and was changed
                val = None
                if hasattr(self, 'contour_interval_entry') and self.contour_interval_entry is not None:
                    val = self.contour_interval_entry.text()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            finally:
                self._syncing_contour_interval = False
        except Exception:
            logger.debug("Error ignored", exc_info=True)

        if not (hasattr(self, 'show_contours_var') and self.show_contours_var):
            return  # Don't update if contours are not enabled

        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return

        # Preserve current plot area and update contours
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            # Restore previous plot area if valid
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            pass  # Silently handle errors

    def _on_slope_overlay_checkbox_changed(self):
        """Handle checkbox change for showing/hiding slope overlay."""
        # Get the checkbox state
        if hasattr(self, 'show_slope_overlay_checkbox'):
            is_checked = self.show_slope_overlay_checkbox.isChecked()
        else:
            is_checked = False

        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot show slope overlay.")
            self.show_slope_overlay_var = False
            if hasattr(self, 'show_slope_overlay_checkbox'):
                self.show_slope_overlay_checkbox.setChecked(False)
            return

        if self.geotiff_data_array is None:
            self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first to show slope overlay.")
            self.show_slope_overlay_var = False
            if hasattr(self, 'show_slope_overlay_checkbox'):
                self.show_slope_overlay_checkbox.setChecked(False)
            return

        # Update the variable based on checkbox state
        self.show_slope_overlay_var = is_checked

        # Preserve current plot area
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            # Restore previous plot area if valid
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            pass  # Silently handle errors

    def _on_slope_overlay_min_changed(self, band_idx=0):
        """Handle slope overlay min entry change with a short typing debounce."""
        timers = getattr(self, "_slope_overlay_min_update_timers", None)
        if timers is None:
            self._slope_overlay_min_update_timers = {}
            timers = self._slope_overlay_min_update_timers
        if band_idx not in timers:
            timer = QTimer()
            timer.setSingleShot(True)
            timer.timeout.connect(lambda i=band_idx: self._apply_slope_overlay_bound_changed(i))
            timers[band_idx] = timer
        timers[band_idx].start(450)

    def _on_slope_overlay_max_changed(self, band_idx=0):
        """Handle slope overlay max entry change with a short typing debounce."""
        timers = getattr(self, "_slope_overlay_max_update_timers", None)
        if timers is None:
            self._slope_overlay_max_update_timers = {}
            timers = self._slope_overlay_max_update_timers
        if band_idx not in timers:
            timer = QTimer()
            timer.setSingleShot(True)
            timer.timeout.connect(lambda i=band_idx: self._apply_slope_overlay_bound_changed(i))
            timers[band_idx] = timer
        timers[band_idx].start(450)

    def _parse_slope_overlay_bound_text(self, text):
        """Parse a slope bound field; '-' / blank → None, else float."""
        raw = str(text or "").strip()
        if not raw or raw == "-":
            return None
        return float(raw)

    def _format_slope_overlay_bound(self, value):
        if value is None:
            return "-"
        try:
            return f"{float(value):g}"
        except (TypeError, ValueError):
            return "-"

    def _sync_slope_overlay_legacy_vars(self):
        """Keep band-0 aliases in sync for older code paths."""
        bands = getattr(self, "slope_overlay_bands", None) or []
        if not bands:
            return
        band0 = bands[0]
        self.slope_overlay_min_var = band0.get("min")
        self.slope_overlay_max_var = band0.get("max")
        self.slope_overlay_color_hex = band0.get("color_hex", "#00ff00")

    def _apply_slope_overlay_bound_changed(self, band_idx=0):
        """Apply slope overlay min/max updates after debounce delay."""
        bands = getattr(self, "slope_overlay_bands", None)
        if not bands or band_idx < 0 or band_idx >= len(bands):
            return
        min_entries = getattr(self, "slope_overlay_min_entries", None) or []
        max_entries = getattr(self, "slope_overlay_max_entries", None) or []
        try:
            if band_idx < len(min_entries):
                bands[band_idx]["min"] = self._parse_slope_overlay_bound_text(min_entries[band_idx].text())
            if band_idx < len(max_entries):
                bands[band_idx]["max"] = self._parse_slope_overlay_bound_text(max_entries[band_idx].text())
        except (ValueError, AttributeError):
            pass
        self._sync_slope_overlay_legacy_vars()
        if hasattr(self, "_save_slope_overlay_bands"):
            self._save_slope_overlay_bands()

        if not (hasattr(self, "show_slope_overlay_var") and self.show_slope_overlay_var):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return

        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _normalize_slope_overlay_color_hex(self, color_value, fallback="#00ff00"):
        """Normalize a #rrggbb slope overlay color string."""
        text = str(color_value or "").strip()
        if not text:
            return fallback
        if not text.startswith("#"):
            text = f"#{text}"
        if len(text) != 7:
            return fallback
        try:
            int(text[1:], 16)
            return text.lower()
        except ValueError:
            return fallback

    def _sync_slope_overlay_band_widgets(self):
        """Push slope_overlay_bands into min/max/color widgets."""
        bands = getattr(self, "slope_overlay_bands", None)
        if not bands:
            return
        min_entries = getattr(self, "slope_overlay_min_entries", None) or []
        max_entries = getattr(self, "slope_overlay_max_entries", None) or []
        color_btns = getattr(self, "slope_overlay_color_btns", None) or []
        for i, band in enumerate(bands):
            if i < len(min_entries):
                min_entries[i].blockSignals(True)
                min_entries[i].setText(self._format_slope_overlay_bound(band.get("min")))
                min_entries[i].blockSignals(False)
            if i < len(max_entries):
                max_entries[i].blockSignals(True)
                max_entries[i].setText(self._format_slope_overlay_bound(band.get("max")))
                max_entries[i].blockSignals(False)
            if i < len(color_btns):
                color_hex = self._normalize_slope_overlay_color_hex(
                    band.get("color_hex"),
                    fallback=("#00ff00", "#1e90ff", "#ff4500")[min(i, 2)],
                )
                band["color_hex"] = color_hex
                color_btns[i].setStyleSheet(
                    f"QPushButton {{ background-color: {color_hex}; border: 1px solid #555; }}"
                )
        self._sync_slope_overlay_legacy_vars()

    def _update_slope_overlay_color_button(self, band_idx=None):
        """Refresh GeoTIFF slope overlay color swatch button(s)."""
        if band_idx is None:
            self._sync_slope_overlay_band_widgets()
            return
        bands = getattr(self, "slope_overlay_bands", None) or []
        color_btns = getattr(self, "slope_overlay_color_btns", None) or []
        if band_idx < 0 or band_idx >= len(bands) or band_idx >= len(color_btns):
            return
        fallback = ("#00ff00", "#1e90ff", "#ff4500")[min(band_idx, 2)]
        color_hex = self._normalize_slope_overlay_color_hex(bands[band_idx].get("color_hex"), fallback=fallback)
        bands[band_idx]["color_hex"] = color_hex
        color_btns[band_idx].setStyleSheet(
            f"QPushButton {{ background-color: {color_hex}; border: 1px solid #555; }}"
        )
        self._sync_slope_overlay_legacy_vars()

    def _on_slope_overlay_color_button_clicked(self, band_idx=0):
        """Pick GeoTIFF slope overlay color for a band and redraw if visible."""
        bands = getattr(self, "slope_overlay_bands", None) or []
        if band_idx < 0 or band_idx >= len(bands):
            return
        chosen = QColorDialog.getColor(parent=self, title=f"Choose Slope Overlay Color (Range {band_idx + 1})")
        if not chosen.isValid():
            return
        fallback = ("#00ff00", "#1e90ff", "#ff4500")[min(band_idx, 2)]
        bands[band_idx]["color_hex"] = self._normalize_slope_overlay_color_hex(chosen.name(), fallback=fallback)
        self._update_slope_overlay_color_button(band_idx)
        if hasattr(self, "_save_slope_overlay_bands"):
            self._save_slope_overlay_bands()
        if not getattr(self, "show_slope_overlay_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_slope_overlay_opacity_changed(self, value):
        """Update GeoTIFF slope overlay opacity and redraw if visible."""
        try:
            opacity = max(0, min(100, int(value)))
        except (TypeError, ValueError):
            opacity = 40
        self.slope_overlay_opacity = opacity
        if hasattr(self, "slope_overlay_opacity_label"):
            self.slope_overlay_opacity_label.setText(f"Opacity: {opacity}%")
        if hasattr(self, "_save_slope_overlay_opacity"):
            self._save_slope_overlay_opacity()
        elif hasattr(self, "_save_slope_overlay_bands"):
            self._save_slope_overlay_bands()
        if not getattr(self, "show_slope_overlay_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _sync_slope_overlay_opacity_widget(self):
        """Push saved opacity into the slider/label."""
        try:
            opacity = max(0, min(100, int(getattr(self, "slope_overlay_opacity", 40))))
        except (TypeError, ValueError):
            opacity = 40
        self.slope_overlay_opacity = opacity
        slider = getattr(self, "slope_overlay_opacity_slider", None)
        if slider is not None:
            slider.blockSignals(True)
            slider.setValue(opacity)
            slider.blockSignals(False)
        label = getattr(self, "slope_overlay_opacity_label", None)
        if label is not None:
            label.setText(f"Opacity: {opacity}%")

    def _apply_slope_overlay_min_changed(self):
        """Backward-compatible alias for band 0 min updates."""
        self._apply_slope_overlay_bound_changed(0)

    def _apply_slope_overlay_max_changed(self):
        """Backward-compatible alias for band 0 max updates."""
        self._apply_slope_overlay_bound_changed(0)

    def _on_depth_overlay_checkbox_changed(self):
        """Handle checkbox change for showing/hiding depth overlay."""
        if hasattr(self, "show_depth_overlay_checkbox"):
            is_checked = self.show_depth_overlay_checkbox.isChecked()
        else:
            is_checked = False

        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message(
                "warning",
                "Disabled Feature",
                "Geospatial libraries not loaded. Cannot show depth overlay.",
            )
            self.show_depth_overlay_var = False
            if hasattr(self, "show_depth_overlay_checkbox"):
                self.show_depth_overlay_checkbox.setChecked(False)
            return

        if self.geotiff_data_array is None:
            self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first to show depth overlay.")
            self.show_depth_overlay_var = False
            if hasattr(self, "show_depth_overlay_checkbox"):
                self.show_depth_overlay_checkbox.setChecked(False)
            return

        self.show_depth_overlay_var = is_checked
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_depth_overlay_min_changed(self, band_idx=0):
        """Handle depth overlay min entry change with a short typing debounce."""
        timers = getattr(self, "_depth_overlay_min_update_timers", None)
        if timers is None:
            self._depth_overlay_min_update_timers = {}
            timers = self._depth_overlay_min_update_timers
        if band_idx not in timers:
            timer = QTimer()
            timer.setSingleShot(True)
            timer.timeout.connect(lambda i=band_idx: self._apply_depth_overlay_bound_changed(i))
            timers[band_idx] = timer
        timers[band_idx].start(450)

    def _on_depth_overlay_max_changed(self, band_idx=0):
        """Handle depth overlay max entry change with a short typing debounce."""
        timers = getattr(self, "_depth_overlay_max_update_timers", None)
        if timers is None:
            self._depth_overlay_max_update_timers = {}
            timers = self._depth_overlay_max_update_timers
        if band_idx not in timers:
            timer = QTimer()
            timer.setSingleShot(True)
            timer.timeout.connect(lambda i=band_idx: self._apply_depth_overlay_bound_changed(i))
            timers[band_idx] = timer
        timers[band_idx].start(450)

    def _parse_depth_overlay_bound_text(self, text):
        """Parse a depth bound field; '-' / blank → None, else float."""
        return self._parse_slope_overlay_bound_text(text)

    def _format_depth_overlay_bound(self, value):
        return self._format_slope_overlay_bound(value)

    def _depth_overlay_elevation_bounds(self, min_depth, max_depth):
        """Return (lo, hi) elevation bounds for GeoTIFF depth-overlay masking.

        Bathymetry GeoTIFFs store elevations as negative values. If the user
        enters two positive depths (e.g. 100 to 200), treat them as depths and
        convert to elevations (-200 to -100).
        """
        lo = float(min_depth)
        hi = float(max_depth)
        if lo > 0 and hi > 0:
            lo, hi = -lo, -hi
        if lo > hi:
            lo, hi = hi, lo
        return lo, hi

    def _apply_depth_overlay_bound_changed(self, band_idx=0):
        """Apply depth overlay min/max updates after debounce delay."""
        bands = getattr(self, "depth_overlay_bands", None)
        if not bands or band_idx < 0 or band_idx >= len(bands):
            return
        min_entries = getattr(self, "depth_overlay_min_entries", None) or []
        max_entries = getattr(self, "depth_overlay_max_entries", None) or []
        try:
            if band_idx < len(min_entries):
                bands[band_idx]["min"] = self._parse_depth_overlay_bound_text(min_entries[band_idx].text())
            if band_idx < len(max_entries):
                bands[band_idx]["max"] = self._parse_depth_overlay_bound_text(max_entries[band_idx].text())
        except (ValueError, AttributeError):
            pass
        if hasattr(self, "_save_depth_overlay_bands"):
            self._save_depth_overlay_bands()

        if not (hasattr(self, "show_depth_overlay_var") and self.show_depth_overlay_var):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return

        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _normalize_depth_overlay_color_hex(self, color_value, fallback="#fa8072"):
        """Normalize a #rrggbb depth overlay color string."""
        return self._normalize_slope_overlay_color_hex(color_value, fallback=fallback)

    def _sync_depth_overlay_band_widgets(self):
        """Push depth_overlay_bands into min/max/color widgets."""
        bands = getattr(self, "depth_overlay_bands", None)
        if not bands:
            return
        min_entries = getattr(self, "depth_overlay_min_entries", None) or []
        max_entries = getattr(self, "depth_overlay_max_entries", None) or []
        color_btns = getattr(self, "depth_overlay_color_btns", None) or []
        fallbacks = ("#fa8072", "#3cb371", "#6a5acd")
        for i, band in enumerate(bands):
            if i < len(min_entries):
                min_entries[i].blockSignals(True)
                min_entries[i].setText(self._format_depth_overlay_bound(band.get("min")))
                min_entries[i].blockSignals(False)
            if i < len(max_entries):
                max_entries[i].blockSignals(True)
                max_entries[i].setText(self._format_depth_overlay_bound(band.get("max")))
                max_entries[i].blockSignals(False)
            if i < len(color_btns):
                color_hex = self._normalize_depth_overlay_color_hex(
                    band.get("color_hex"),
                    fallback=fallbacks[min(i, 2)],
                )
                band["color_hex"] = color_hex
                color_btns[i].setStyleSheet(
                    f"QPushButton {{ background-color: {color_hex}; border: 1px solid #555; }}"
                )

    def _update_depth_overlay_color_button(self, band_idx=None):
        """Refresh GeoTIFF depth overlay color swatch button(s)."""
        if band_idx is None:
            self._sync_depth_overlay_band_widgets()
            return
        bands = getattr(self, "depth_overlay_bands", None) or []
        color_btns = getattr(self, "depth_overlay_color_btns", None) or []
        if band_idx < 0 or band_idx >= len(bands) or band_idx >= len(color_btns):
            return
        fallback = ("#fa8072", "#3cb371", "#6a5acd")[min(band_idx, 2)]
        color_hex = self._normalize_depth_overlay_color_hex(
            bands[band_idx].get("color_hex"), fallback=fallback
        )
        bands[band_idx]["color_hex"] = color_hex
        color_btns[band_idx].setStyleSheet(
            f"QPushButton {{ background-color: {color_hex}; border: 1px solid #555; }}"
        )

    def _on_depth_overlay_color_button_clicked(self, band_idx=0):
        """Pick GeoTIFF depth overlay color for a band and redraw if visible."""
        bands = getattr(self, "depth_overlay_bands", None) or []
        if band_idx < 0 or band_idx >= len(bands):
            return
        chosen = QColorDialog.getColor(
            parent=self, title=f"Choose Depth Overlay Color (Range {band_idx + 1})"
        )
        if not chosen.isValid():
            return
        fallback = ("#fa8072", "#3cb371", "#6a5acd")[min(band_idx, 2)]
        bands[band_idx]["color_hex"] = self._normalize_depth_overlay_color_hex(
            chosen.name(), fallback=fallback
        )
        self._update_depth_overlay_color_button(band_idx)
        if hasattr(self, "_save_depth_overlay_bands"):
            self._save_depth_overlay_bands()
        if not getattr(self, "show_depth_overlay_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_depth_overlay_opacity_changed(self, value):
        """Update GeoTIFF depth overlay opacity and redraw if visible."""
        try:
            opacity = max(0, min(100, int(value)))
        except (TypeError, ValueError):
            opacity = 40
        self.depth_overlay_opacity = opacity
        if hasattr(self, "depth_overlay_opacity_label"):
            self.depth_overlay_opacity_label.setText(f"Opacity: {opacity}%")
        if hasattr(self, "_save_depth_overlay_opacity"):
            self._save_depth_overlay_opacity()
        elif hasattr(self, "_save_depth_overlay_bands"):
            self._save_depth_overlay_bands()
        if not getattr(self, "show_depth_overlay_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _sync_depth_overlay_opacity_widget(self):
        """Push saved opacity into the depth slider/label."""
        try:
            opacity = max(0, min(100, int(getattr(self, "depth_overlay_opacity", 40))))
        except (TypeError, ValueError):
            opacity = 40
        self.depth_overlay_opacity = opacity
        slider = getattr(self, "depth_overlay_opacity_slider", None)
        if slider is not None:
            slider.blockSignals(True)
            slider.setValue(opacity)
            slider.blockSignals(False)
        label = getattr(self, "depth_overlay_opacity_label", None)
        if label is not None:
            label.setText(f"Opacity: {opacity}%")

    def _on_backscatter_slope_areas_checkbox_changed(self):
        """Show/hide Backscatter bathymetry slope band overlay (magenta)."""
        if hasattr(self, 'backscatter_show_slope_areas_checkbox'):
            is_checked = self.backscatter_show_slope_areas_checkbox.isChecked()
        else:
            is_checked = False

        if is_checked:
            if not GEOSPATIAL_LIBS_AVAILABLE:
                self._show_message(
                    "warning",
                    "Disabled Feature",
                    "Geospatial libraries are not loaded. Cannot show slope areas.",
                )
                self.backscatter_slope_areas_show_var = False
                if hasattr(self, 'backscatter_show_slope_areas_checkbox'):
                    self.backscatter_show_slope_areas_checkbox.blockSignals(True)
                    self.backscatter_show_slope_areas_checkbox.setChecked(False)
                    self.backscatter_show_slope_areas_checkbox.blockSignals(False)
                return
            if self.geotiff_data_array is None:
                self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first to show slope areas.")
                self.backscatter_slope_areas_show_var = False
                if hasattr(self, 'backscatter_show_slope_areas_checkbox'):
                    self.backscatter_show_slope_areas_checkbox.blockSignals(True)
                    self.backscatter_show_slope_areas_checkbox.setChecked(False)
                    self.backscatter_show_slope_areas_checkbox.blockSignals(False)
                return

        self.backscatter_slope_areas_show_var = is_checked
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_slope_min_max_changed(self, *_args):
        """Update Backscatter slope band from spin boxes and refresh overlay if visible."""
        if hasattr(self, 'backscatter_slope_min_spin'):
            self.backscatter_slope_min_deg = float(self.backscatter_slope_min_spin.value())
        if hasattr(self, 'backscatter_slope_max_spin'):
            self.backscatter_slope_max_deg = float(self.backscatter_slope_max_spin.value())
        if not getattr(self, 'backscatter_slope_areas_show_var', False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_slope_filter_checkbox_changed(self, *_args):
        """Enable/disable slope filtering for magenta normalization areas and refresh."""
        if hasattr(self, "backscatter_slope_filter_checkbox"):
            self.backscatter_slope_filter_enabled_var = self.backscatter_slope_filter_checkbox.isChecked()
        if not getattr(self, "backscatter_slope_areas_show_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_slope_area_opacity_changed(self, value):
        """Update magenta normalization area opacity and refresh overlay."""
        try:
            self.backscatter_slope_areas_opacity_percent = max(0.0, min(100.0, float(value)))
        except (TypeError, ValueError):
            return
        if not getattr(self, "backscatter_slope_areas_show_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_min_area_checkbox_changed(self, *_args):
        """Enable/disable minimum contiguous area filter for the magenta Backscatter overlay."""
        if hasattr(self, "backscatter_min_area_checkbox"):
            self.backscatter_min_area_enabled_var = self.backscatter_min_area_checkbox.isChecked()
        if hasattr(self, "backscatter_min_area_m2_entry"):
            raw = self.backscatter_min_area_m2_entry.text().strip()
            if raw:
                try:
                    v = float(raw)
                    if v >= 0:
                        self.backscatter_min_area_m2 = v
                except ValueError:
                    pass
        if not getattr(self, "backscatter_slope_areas_show_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_min_area_m2_text_changed(self, *_args):
        """Debounce minimum area (m²) typing before applying and redrawing."""
        if not hasattr(self, "_backscatter_min_area_m2_debounce_timer"):
            self._backscatter_min_area_m2_debounce_timer = QTimer()
            self._backscatter_min_area_m2_debounce_timer.setSingleShot(True)
            self._backscatter_min_area_m2_debounce_timer.timeout.connect(self._apply_backscatter_min_area_m2_text)
        self._backscatter_min_area_m2_debounce_timer.stop()
        self._backscatter_min_area_m2_debounce_timer.start(450)

    def _apply_backscatter_min_area_m2_text(self):
        """Parse minimum area from the line edit after debounce; replot when Show Areas + Min Area are on."""
        if not hasattr(self, "backscatter_min_area_m2_entry"):
            return
        raw = self.backscatter_min_area_m2_entry.text().strip()
        if not raw:
            return
        try:
            v = float(raw)
        except ValueError:
            return
        if v < 0:
            return
        self.backscatter_min_area_m2 = v
        if not getattr(self, "backscatter_slope_areas_show_var", False):
            return
        if not getattr(self, "backscatter_min_area_enabled_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_extent_m_text_changed(self, *_args):
        """Debounce min width/height (m) typing before applying and redrawing."""
        if not hasattr(self, "_backscatter_extent_m_debounce_timer"):
            self._backscatter_extent_m_debounce_timer = QTimer()
            self._backscatter_extent_m_debounce_timer.setSingleShot(True)
            self._backscatter_extent_m_debounce_timer.timeout.connect(self._apply_backscatter_extent_m_text)
        self._backscatter_extent_m_debounce_timer.stop()
        self._backscatter_extent_m_debounce_timer.start(450)

    def _apply_backscatter_extent_m_text(self):
        """Parse W/H from line edits after debounce; replot when Show Areas + extent filter are on."""
        if hasattr(self, "backscatter_min_width_m_entry"):
            tw = self.backscatter_min_width_m_entry.text().strip()
            if tw:
                try:
                    wv = float(tw)
                    if wv >= 0:
                        self.backscatter_min_width_m = wv
                except ValueError:
                    pass
        if hasattr(self, "backscatter_min_height_m_entry"):
            th = self.backscatter_min_height_m_entry.text().strip()
            if th:
                try:
                    hv = float(th)
                    if hv >= 0:
                        self.backscatter_min_height_m = hv
                except ValueError:
                    pass
        if not getattr(self, "backscatter_slope_areas_show_var", False):
            return
        if not getattr(self, "backscatter_extent_filter_enabled_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_extent_checkbox_changed(self, *_args):
        """Enable/disable minimum bounding width/height filter (meters) for the magenta overlay.
        W/H fields stay editable while the filter is off so thresholds can be set first."""
        if hasattr(self, "backscatter_extent_checkbox"):
            self.backscatter_extent_filter_enabled_var = self.backscatter_extent_checkbox.isChecked()
        if hasattr(self, "backscatter_min_width_m_entry"):
            tw = self.backscatter_min_width_m_entry.text().strip()
            if tw:
                try:
                    wv = float(tw)
                    if wv >= 0:
                        self.backscatter_min_width_m = wv
                except ValueError:
                    pass
        if hasattr(self, "backscatter_min_height_m_entry"):
            th = self.backscatter_min_height_m_entry.text().strip()
            if th:
                try:
                    hv = float(th)
                    if hv >= 0:
                        self.backscatter_min_height_m = hv
                except ValueError:
                    pass
        if not getattr(self, "backscatter_slope_areas_show_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_depth_filter_changed(self, *_args):
        """Enable/disable depth-range filter for magenta overlay and refresh."""
        if hasattr(self, "backscatter_depth_filter_checkbox"):
            self.backscatter_depth_filter_enabled_var = self.backscatter_depth_filter_checkbox.isChecked()
        if hasattr(self, "backscatter_depth_min_m_entry"):
            raw_min = self.backscatter_depth_min_m_entry.text().strip()
            if raw_min:
                try:
                    v = float(raw_min)
                    if v >= 0.0:
                        self.backscatter_depth_min_m = v
                except ValueError:
                    pass
        if hasattr(self, "backscatter_depth_max_m_entry"):
            raw_max = self.backscatter_depth_max_m_entry.text().strip()
            if raw_max:
                try:
                    v = float(raw_max)
                    if v >= 0.0:
                        self.backscatter_depth_max_m = v
                except ValueError:
                    pass
        if not getattr(self, "backscatter_slope_areas_show_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_depth_text_changed(self, *_args):
        """Debounce depth-range edits before refreshing magenta overlay."""
        if not hasattr(self, "_backscatter_depth_debounce_timer"):
            self._backscatter_depth_debounce_timer = QTimer()
            self._backscatter_depth_debounce_timer.setSingleShot(True)
            self._backscatter_depth_debounce_timer.timeout.connect(self._apply_backscatter_depth_text)
        self._backscatter_depth_debounce_timer.stop()
        self._backscatter_depth_debounce_timer.start(350)

    def _apply_backscatter_depth_text(self):
        """Parse depth min/max and redraw if magenta overlay is enabled."""
        if hasattr(self, "backscatter_depth_min_m_entry"):
            raw_min = self.backscatter_depth_min_m_entry.text().strip()
            if raw_min:
                try:
                    v = float(raw_min)
                    if v >= 0.0:
                        self.backscatter_depth_min_m = v
                except ValueError:
                    pass
        if hasattr(self, "backscatter_depth_max_m_entry"):
            raw_max = self.backscatter_depth_max_m_entry.text().strip()
            if raw_max:
                try:
                    v = float(raw_max)
                    if v >= 0.0:
                        self.backscatter_depth_max_m = v
                except ValueError:
                    pass
        if not getattr(self, "backscatter_slope_areas_show_var", False):
            return
        if not GEOSPATIAL_LIBS_AVAILABLE or self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _sync_backscatter_box_width_entry(self):
        """Update Box Width (m) field from saved area half-width without triggering apply."""
        if not hasattr(self, "backscatter_box_width_entry"):
            return
        self._backscatter_syncing_box_width_entry = True
        try:
            half_w = getattr(self, "backscatter_box_half_width_m", None)
            if half_w is not None:
                half_w = float(half_w)
                if half_w > 0.0:
                    if hasattr(self, "_set_deferred_field_by_attr"):
                        self._set_deferred_field_by_attr(
                            "backscatter_box_width_entry", f"{2.0 * half_w:g}"
                        )
                    else:
                        self.backscatter_box_width_entry.setText(f"{2.0 * half_w:g}")
                    return
            self.backscatter_box_width_entry.clear()
        except (TypeError, ValueError):
            self.backscatter_box_width_entry.clear()
        finally:
            self._backscatter_syncing_box_width_entry = False

    def _on_backscatter_line_info_text_changed(self, *_args):
        """Debounce line-info typing, then apply and redraw centerline if needed."""
        if not hasattr(self, "_backscatter_line_info_debounce_timer"):
            self._backscatter_line_info_debounce_timer = QTimer()
            self._backscatter_line_info_debounce_timer.setSingleShot(True)
            self._backscatter_line_info_debounce_timer.timeout.connect(self._apply_backscatter_line_info_text)
        self._backscatter_line_info_debounce_timer.stop()
        self._backscatter_line_info_debounce_timer.start(350)

    def _apply_backscatter_line_info_text(self):
        """Parse line-info values; refresh map if centerline is present."""
        if hasattr(self, "backscatter_lead_in_entry"):
            raw_lead = self.backscatter_lead_in_entry.text().strip()
            if raw_lead:
                try:
                    lead_m = float(raw_lead)
                    if lead_m >= 0.0:
                        self.backscatter_lead_in_m = lead_m
                except ValueError:
                    pass
        if hasattr(self, "backscatter_survey_speed_entry"):
            raw_speed = self.backscatter_survey_speed_entry.text().strip()
            if raw_speed:
                try:
                    speed_kn = float(raw_speed)
                    if speed_kn > 0.0:
                        self.backscatter_survey_speed_kn = speed_kn
                except ValueError:
                    pass
        if hasattr(self, "backscatter_swath_ang_entry"):
            raw_swath = self.backscatter_swath_ang_entry.text().strip()
            if raw_swath:
                try:
                    swath_deg = float(raw_swath)
                    if swath_deg > 0.0:
                        self.backscatter_swath_ang_deg = swath_deg
                except ValueError:
                    pass
        if hasattr(self, "backscatter_sv_entry"):
            raw_sv = self.backscatter_sv_entry.text().strip()
            if raw_sv:
                try:
                    sv_mps = float(raw_sv)
                    if sv_mps > 0.0:
                        self.backscatter_sv_mps = sv_mps
                except ValueError:
                    pass
        if hasattr(self, "backscatter_box_width_entry") and not getattr(
            self, "_backscatter_syncing_box_width_entry", False
        ):
            raw_width = self.backscatter_box_width_entry.text().strip()
            if raw_width:
                try:
                    box_width_m = float(raw_width)
                    if box_width_m > 0.0:
                        self.backscatter_box_half_width_m = box_width_m / 2.0
                except ValueError:
                    pass
        centerline = getattr(self, "backscatter_box_centerline", None)
        if not centerline or centerline[0] is None or centerline[1] is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            if self._backscatter_has_complete_area():
                self._refresh_backscatter_geometry_from_centerline()
                if getattr(self, "backscatter_box_move_waypoints_mode", False):
                    self._create_backscatter_move_waypoint_handles()
            else:
                self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)
        if hasattr(self, "_draw_current_profile"):
            self._draw_current_profile()
        if hasattr(self, "_update_backscatter_export_name_default"):
            self._update_backscatter_export_name_default()

    def _toggle_slope_visualization(self):
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature",
                               "Geospatial libraries not loaded. Cannot toggle slope visualization.")
            return

        if self.geotiff_data_array is None:
            self._show_message("warning", "No GeoTIFF", "Load a GeoTIFF first to toggle slope visualization.")
            return

        # When toggling slope visualization, if we were in the "elevation" overlay mode,
        # we don't need to change anything specifically because we're not toggling *overlay* anymore.
        # The relevant part is just switching the main hillshade vs. slope_viz mode.

        if self.hillshade_vs_slope_viz_mode == "hillshade":
            self.hillshade_vs_slope_viz_mode = "slope_viz"
            # Disable combo box in this mode
            if hasattr(self, 'elevation_slope_combo'):
                self.elevation_slope_combo.setEnabled(False)
        else:
            self.hillshade_vs_slope_viz_mode = "hillshade"
            # Re-enable combo box
            self.geotiff_display_mode = "elevation_dyn"  # Reset to Shaded Relief when going back to hillshade view
            if hasattr(self, 'elevation_slope_combo'):
                self.elevation_slope_combo.setEnabled(True)
                self._update_display_mode_combo()

        self._plot_survey_plan()

    def _remove_geotiff(self):
        """Remove the loaded GeoTIFF and clear it from the plot."""
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded.")
            return

        if self.geotiff_dataset_original is None:
            self._show_message("warning", "No GeoTIFF", "No GeoTIFF is currently loaded.")
            return

        # Clear the GeoTIFF using the existing clear plot method with full_clear=True
        self._clear_plot(full_clear=True)

        # Re-plot without GeoTIFF
        self._plot_survey_plan(preserve_view_limits=False)
        if hasattr(self, "_on_geotiff_loaded_line_info_depth"):
            self._on_geotiff_loaded_line_info_depth()
        if hasattr(self, "_update_roll_line_info_labels"):
            self._update_roll_line_info_labels()

        # Show message in activity log
        if hasattr(self, 'set_cal_info_text'):
            self.set_cal_info_text("GeoTIFF removed.")
        elif hasattr(self, 'set_ref_info_text'):
            self.set_ref_info_text("GeoTIFF removed.")

    def _reproject_backscatter_band_to_bathy_grid(self, src_ds, band_index=1):
        """Reproject one band of an open rasterio dataset onto the current bathymetry WGS84 grid."""
        nrows, ncols = self.geotiff_data_array.shape
        left, right, bottom, top = self.geotiff_extent
        dst_transform = transform.from_bounds(left, bottom, right, top, ncols, nrows)
        dst = np.full((nrows, ncols), np.nan, dtype=np.float32)
        user_nodata = self._get_backscatter_nan_cutoff()
        src_nodata = getattr(src_ds, "nodata", None)
        try:
            if src_nodata is None or not np.isfinite(float(src_nodata)):
                src_nodata = user_nodata
            else:
                src_nodata = float(src_nodata)
        except Exception:
            src_nodata = user_nodata
        # src_nodata must be representable in source dtype (e.g., uint8 cannot use -9999).
        try:
            src_dtype = np.dtype(src_ds.dtypes[int(band_index) - 1])
            if np.issubdtype(src_dtype, np.integer):
                limits = np.iinfo(src_dtype)
            else:
                limits = np.finfo(src_dtype)
            if not (np.isfinite(src_nodata) and limits.min <= src_nodata <= limits.max):
                src_nodata = None
        except Exception:
            src_nodata = None
        reproject(
            source=rasterio.band(src_ds, int(band_index)),
            destination=dst,
            src_transform=src_ds.transform,
            src_crs=src_ds.crs,
            dst_transform=dst_transform,
            dst_crs="EPSG:4326",
            resampling=Resampling.bilinear,
            src_nodata=src_nodata,
            dst_nodata=np.nan,
        )
        dst[np.isnan(self.geotiff_data_array)] = np.nan
        self._apply_backscatter_nan_filter(dst)
        return dst

    def _set_backscatter_band_controls_visibility(self, is_rgb):
        """Show/hide RGB band picker controls based on loaded backscatter type."""
        if hasattr(self, "backscatter_band_combo"):
            self.backscatter_band_combo.setVisible(bool(is_rgb))
            self.backscatter_band_combo.setEnabled(bool(is_rgb))
            if is_rgb:
                self.backscatter_band_combo.blockSignals(True)
                self.backscatter_band_combo.setCurrentIndex(max(0, min(2, int(getattr(self, "backscatter_selected_band", 1)) - 1)))
                self.backscatter_band_combo.blockSignals(False)

    def _on_backscatter_band_changed(self, *_args):
        """Switch displayed backscatter band for RGB rasters."""
        if not getattr(self, "backscatter_is_rgb", False):
            return
        if not hasattr(self, "backscatter_band_combo"):
            return
        idx = int(self.backscatter_band_combo.currentIndex())
        self.backscatter_selected_band = idx + 1
        bands = getattr(self, "backscatter_raster_bands", []) or []
        if 0 <= idx < len(bands):
            self.backscatter_raster_array = bands[idx]
        if self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _rewarp_backscatter_align_to_bathy(self):
        """Recompute backscatter_raster_array from backscatter_geotiff_path to match current bathymetry grid."""
        path = getattr(self, "backscatter_geotiff_path", None)
        if not path or not os.path.isfile(path):
            self.backscatter_raster_array = None
            self.backscatter_raster_bands = []
            self.backscatter_is_rgb = False
            self._set_backscatter_band_controls_visibility(False)
            return
        if self.geotiff_data_array is None or self.geotiff_extent is None:
            self.backscatter_raster_array = None
            self.backscatter_raster_bands = []
            self.backscatter_is_rgb = False
            self._set_backscatter_band_controls_visibility(False)
            return
        try:
            with rasterio.open(path) as src:
                if int(getattr(src, "count", 1)) >= 3:
                    self.backscatter_is_rgb = True
                    self.backscatter_raster_bands = [
                        self._reproject_backscatter_band_to_bathy_grid(src, 1),
                        self._reproject_backscatter_band_to_bathy_grid(src, 2),
                        self._reproject_backscatter_band_to_bathy_grid(src, 3),
                    ]
                    self.backscatter_selected_band = max(1, min(3, int(getattr(self, "backscatter_selected_band", 1))))
                    self.backscatter_raster_array = self.backscatter_raster_bands[self.backscatter_selected_band - 1]
                    self._set_backscatter_band_controls_visibility(True)
                else:
                    self.backscatter_is_rgb = False
                    self.backscatter_raster_bands = []
                    self.backscatter_selected_band = 1
                    self.backscatter_raster_array = self._reproject_backscatter_band_to_bathy_grid(src, 1)
                    self._set_backscatter_band_controls_visibility(False)
        except Exception as e:
            self.backscatter_raster_array = None
            self.backscatter_raster_bands = []
            self.backscatter_is_rgb = False
            self._set_backscatter_band_controls_visibility(False)
            self._show_message(
                "warning",
                "Backscatter GeoTIFF",
                f"Could not align backscatter grid to bathymetry: {e}",
            )

    def _load_backscatter_geotiff(self):
        """Prompt for a backscatter GeoTIFF and load it aligned to the bathymetry grid."""
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message(
                "warning",
                "Disabled Feature",
                "Geospatial libraries are not loaded. Cannot load backscatter GeoTIFF.",
            )
            return
        if self.geotiff_data_array is None or self.geotiff_extent is None:
            self._show_message(
                "warning",
                "No bathymetry grid",
                "Load the bathymetry GeoTIFF first. Backscatter is resampled to match its current grid size and extent.",
            )
            return
        start_dir = getattr(self, "last_backscatter_dir", os.path.expanduser("~"))
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Load Backscatter GeoTIFF",
            start_dir,
            "GeoTIFF (*.tif *.tiff *.gtiff);;All files (*.*)",
        )
        if not path:
            return
        self.last_backscatter_dir = os.path.dirname(path)
        if hasattr(self, "_save_last_backscatter_dir"):
            self._save_last_backscatter_dir()
        self._load_backscatter_geotiff_from_path(path)

    def _load_backscatter_geotiff_from_path(self, path):
        """Open path, warp band 1 to the current bathymetry grid, store path and array."""
        if not GEOSPATIAL_LIBS_AVAILABLE:
            return
        if self.geotiff_data_array is None or self.geotiff_extent is None:
            self._show_message("warning", "No bathymetry grid", "Load the bathymetry GeoTIFF first.")
            return
        try:
            with rasterio.open(path) as src:
                self._set_backscatter_nan_cutoff(
                    self._detect_backscatter_nan_cutoff_from_dataset(src),
                    update_entry=True,
                )
            self.last_backscatter_dir = os.path.dirname(path)
            if hasattr(self, "_save_last_backscatter_dir"):
                self._save_last_backscatter_dir()
        except Exception:
            logger.debug("Error ignored", exc_info=True)
        try:
            with rasterio.open(path) as src:
                self.backscatter_geotiff_path = path
                if int(getattr(src, "count", 1)) >= 3:
                    self.backscatter_is_rgb = True
                    self.backscatter_raster_bands = [
                        self._reproject_backscatter_band_to_bathy_grid(src, 1),
                        self._reproject_backscatter_band_to_bathy_grid(src, 2),
                        self._reproject_backscatter_band_to_bathy_grid(src, 3),
                    ]
                    self.backscatter_selected_band = 1  # default Red
                    self.backscatter_raster_array = self.backscatter_raster_bands[0]
                    self._set_backscatter_band_controls_visibility(True)
                else:
                    self.backscatter_is_rgb = False
                    self.backscatter_raster_bands = []
                    self.backscatter_selected_band = 1
                    self.backscatter_raster_array = self._reproject_backscatter_band_to_bathy_grid(src, 1)
                    self._set_backscatter_band_controls_visibility(False)
        except Exception as e:
            self.backscatter_geotiff_path = None
            self.backscatter_raster_array = None
            self.backscatter_raster_bands = []
            self.backscatter_is_rgb = False
            self._set_backscatter_band_controls_visibility(False)
            self._show_message("error", "Backscatter GeoTIFF", f"Could not load file: {e}")
            return

        nrows, ncols = self.geotiff_data_array.shape
        msg = (
            f"Loaded backscatter GeoTIFF ({os.path.basename(path)}), "
            f"resampled to bathymetry grid {nrows} × {ncols}."
        )
        if hasattr(self, "set_cal_info_text"):
            self.set_cal_info_text(msg)
        elif hasattr(self, "set_ref_info_text"):
            self.set_ref_info_text(msg)
        elif hasattr(self, "set_line_info_text"):
            self.set_line_info_text(msg)

        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_show_backscatter_checkbox_changed(self, *_args):
        """Toggle visibility of the backscatter raster overlay."""
        if hasattr(self, "show_backscatter_checkbox"):
            self.show_backscatter_var = self.show_backscatter_checkbox.isChecked()
        if self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_percent_clip_changed(self, *_args):
        """Debounce backscatter percent-clip control edits and refresh overlay."""
        if not hasattr(self, "_backscatter_percent_clip_debounce_timer"):
            self._backscatter_percent_clip_debounce_timer = QTimer()
            self._backscatter_percent_clip_debounce_timer.setSingleShot(True)
            self._backscatter_percent_clip_debounce_timer.timeout.connect(self._apply_backscatter_percent_clip_changed)
        self._backscatter_percent_clip_debounce_timer.stop()
        self._backscatter_percent_clip_debounce_timer.start(350)

    def _apply_backscatter_percent_clip_changed(self):
        """Apply percent-clip settings and redraw map when possible."""
        if hasattr(self, "backscatter_percent_clip_checkbox"):
            self.backscatter_percent_clip_enabled = self.backscatter_percent_clip_checkbox.isChecked()
        if hasattr(self, "backscatter_percent_clip_min_entry"):
            raw_min = self.backscatter_percent_clip_min_entry.text().strip()
            if raw_min:
                try:
                    v = float(raw_min)
                    if v >= 0.0:
                        self.backscatter_percent_clip_min = v
                except ValueError:
                    pass
        if hasattr(self, "backscatter_percent_clip_max_entry"):
            raw_max = self.backscatter_percent_clip_max_entry.text().strip()
            if raw_max:
                try:
                    v = float(raw_max)
                    if v >= 0.0:
                        self.backscatter_percent_clip_max = v
                except ValueError:
                    pass

        if self.geotiff_data_array is None:
            return
        try:
            xlim = self.ax.get_xlim()
            ylim = self.ax.get_ylim()
            self._plot_survey_plan(preserve_view_limits=True)
            if xlim and ylim:
                self.ax.set_xlim(xlim)
                self.ax.set_ylim(ylim)
            self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _backscatter_has_complete_area(self):
        """True when centerline and area half-width are defined."""
        centerline = getattr(self, "backscatter_box_centerline", None)
        if not centerline or len(centerline) != 2 or centerline[0] is None or centerline[1] is None:
            return False
        try:
            half_w = float(getattr(self, "backscatter_box_half_width_m", 0.0) or 0.0)
        except (TypeError, ValueError):
            return False
        return half_w > 0.0

    def _update_backscatter_area_button_states(self):
        """Enable area edit buttons when a saved backscatter area exists."""
        ready = self._backscatter_has_complete_area()
        if hasattr(self, "backscatter_move_waypoints_btn"):
            self.backscatter_move_waypoints_btn.setEnabled(ready)
        if hasattr(self, "backscatter_edit_width_btn"):
            has_centerline = bool(
                getattr(self, "backscatter_box_centerline", None)
                and len(getattr(self, "backscatter_box_centerline", []) or []) == 2
                and self.backscatter_box_centerline[0] is not None
                and self.backscatter_box_centerline[1] is not None
            )
            self.backscatter_edit_width_btn.setEnabled(has_centerline)

    def _stop_backscatter_move_waypoints_mode(self, *, redraw=True):
        """Exit move-waypoints mode and remove drag handles."""
        self.backscatter_box_move_waypoints_mode = False
        self.dragging_backscatter_move_handle = None
        if hasattr(self, "backscatter_move_pick_cid") and self.backscatter_move_pick_cid is not None:
            try:
                self.canvas.mpl_disconnect(self.backscatter_move_pick_cid)
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            self.backscatter_move_pick_cid = None
        if hasattr(self, "backscatter_move_motion_cid") and self.backscatter_move_motion_cid is not None:
            try:
                self.canvas.mpl_disconnect(self.backscatter_move_motion_cid)
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            self.backscatter_move_motion_cid = None
        if hasattr(self, "backscatter_move_release_cid") and self.backscatter_move_release_cid is not None:
            try:
                self.canvas.mpl_disconnect(self.backscatter_move_release_cid)
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            self.backscatter_move_release_cid = None
        for attr in ("backscatter_move_start_handle", "backscatter_move_end_handle"):
            handle = getattr(self, attr, None)
            if handle is not None:
                try:
                    handle.remove()
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
                setattr(self, attr, None)
        if hasattr(self, "backscatter_move_edit_line") and self.backscatter_move_edit_line is not None:
            try:
                self.backscatter_move_edit_line.remove()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            self.backscatter_move_edit_line = None
        if hasattr(self, "backscatter_move_waypoints_btn"):
            self.backscatter_move_waypoints_btn.blockSignals(True)
            self.backscatter_move_waypoints_btn.setChecked(False)
            self.backscatter_move_waypoints_btn.setText("Move Waypoints")
            self.backscatter_move_waypoints_btn.setStyleSheet("")
            self.backscatter_move_waypoints_btn.blockSignals(False)
        if redraw:
            try:
                self._plot_survey_plan(preserve_view_limits=True)
            except Exception:
                self.canvas.draw_idle()
            if hasattr(self, "_draw_current_profile"):
                self._draw_current_profile()

    def _refresh_backscatter_geometry_from_centerline(self):
        """Rebuild area polygon from centerline using saved half-width; replot lead-in/out line."""
        centerline = getattr(self, "backscatter_box_centerline", None)
        if not self._backscatter_has_complete_area():
            return
        (a_lat, a_lon), (b_lat, b_lon) = centerline
        half_width_m = float(self.backscatter_box_half_width_m)
        vertices = self._backscatter_oriented_box_vertices(a_lat, a_lon, b_lat, b_lon, half_width_m)
        if not vertices or len(vertices) != 4:
            return
        self.backscatter_box_vertices = vertices
        self.backscatter_box_stats = self._compute_backscatter_box_stats()
        self._plot_survey_plan(preserve_view_limits=True)
        if hasattr(self, "_draw_current_profile"):
            self._draw_current_profile()
        if hasattr(self, "_update_backscatter_export_name_default"):
            self._update_backscatter_export_name_default()
        self._sync_backscatter_box_width_entry()
        self._update_backscatter_area_button_states()

    def _create_backscatter_move_waypoint_handles(self):
        """Place draggable handles on centerline start/end (BS1S / BS1E)."""
        centerline = getattr(self, "backscatter_box_centerline", None)
        if not centerline or len(centerline) != 2 or centerline[0] is None or centerline[1] is None:
            return
        (start_lat, start_lon), (end_lat, end_lon) = centerline
        self.backscatter_move_start_handle = self.ax.scatter(
            [start_lon], [start_lat],
            color="cyan", s=100, marker="o",
            edgecolors="black", linewidth=2,
            zorder=45, picker=5,
        )
        self.backscatter_move_end_handle = self.ax.scatter(
            [end_lon], [end_lat],
            color="deepskyblue", s=100, marker="o",
            edgecolors="black", linewidth=2,
            zorder=45, picker=5,
        )
        self.canvas.draw_idle()
        self._publish_drag_handles()

    def _on_backscatter_move_waypoints_toggled(self, checked):
        """Enable dragging centerline endpoints; preserve area width on release."""
        if checked:
            if not self._backscatter_has_complete_area():
                self.backscatter_box_move_waypoints_mode = False
                if hasattr(self, "backscatter_move_waypoints_btn"):
                    self.backscatter_move_waypoints_btn.blockSignals(True)
                    self.backscatter_move_waypoints_btn.setChecked(False)
                    self.backscatter_move_waypoints_btn.blockSignals(False)
                self._show_message(
                    "info",
                    "Move Waypoints",
                    "Select an area/line with width first, then move centerline endpoints.",
                )
                return
            self.backscatter_box_move_waypoints_mode = True
            self.backscatter_box_draw_mode = False
            self.backscatter_box_edit_width_mode = False
            self.backscatter_box_stage = 0
            if hasattr(self, "backscatter_draw_box_btn"):
                self.backscatter_draw_box_btn.blockSignals(True)
                self.backscatter_draw_box_btn.setChecked(False)
                self.backscatter_draw_box_btn.blockSignals(False)
            if hasattr(self, "backscatter_edit_width_btn"):
                self.backscatter_edit_width_btn.blockSignals(True)
                self.backscatter_edit_width_btn.setChecked(False)
                self.backscatter_edit_width_btn.blockSignals(False)
            if hasattr(self, "_clear_backscatter_draw_tooltip"):
                self._clear_backscatter_draw_tooltip()
            if hasattr(self, "backscatter_move_waypoints_btn"):
                self.backscatter_move_waypoints_btn.setText("Click to Stop Moving Waypoints")
                self.backscatter_move_waypoints_btn.setStyleSheet(
                    "QPushButton { color: rgb(255, 165, 0); font-weight: bold; }"
                )
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            self._plot_survey_plan(preserve_view_limits=True)
            self._create_backscatter_move_waypoint_handles()
            self.backscatter_move_pick_cid = self.canvas.mpl_connect(
                "pick_event", self._on_backscatter_move_handle_pick
            )
            self.backscatter_move_motion_cid = self.canvas.mpl_connect(
                "motion_notify_event", self._on_backscatter_move_handle_motion
            )
            self.backscatter_move_release_cid = self.canvas.mpl_connect(
                "button_release_event", self._on_backscatter_move_handle_release
            )
        else:
            self._stop_backscatter_move_waypoints_mode(redraw=True)

    def _on_backscatter_move_handle_pick(self, event):
        if not getattr(self, "backscatter_box_move_waypoints_mode", False):
            return
        if event.mouseevent.button != 1:
            return
        if event.artist == getattr(self, "backscatter_move_start_handle", None):
            self.dragging_backscatter_move_handle = "start"
        elif event.artist == getattr(self, "backscatter_move_end_handle", None):
            self.dragging_backscatter_move_handle = "end"

    def _on_backscatter_move_handle_motion(self, event):
        if not getattr(self, "backscatter_box_move_waypoints_mode", False):
            return
        if not getattr(self, "dragging_backscatter_move_handle", None):
            return
        if event.inaxes != self.ax or event.xdata is None or event.ydata is None:
            return
        centerline = list(getattr(self, "backscatter_box_centerline", None) or [])
        if len(centerline) != 2:
            return
        if self.dragging_backscatter_move_handle == "start":
            centerline[0] = (event.ydata, event.xdata)
            if getattr(self, "backscatter_move_start_handle", None) is not None:
                self.backscatter_move_start_handle.set_offsets([[event.xdata, event.ydata]])
        elif self.dragging_backscatter_move_handle == "end":
            centerline[1] = (event.ydata, event.xdata)
            if getattr(self, "backscatter_move_end_handle", None) is not None:
                self.backscatter_move_end_handle.set_offsets([[event.xdata, event.ydata]])
        self.backscatter_box_centerline = (centerline[0], centerline[1])
        (a_lat, a_lon), (b_lat, b_lon) = self.backscatter_box_centerline
        if hasattr(self, "backscatter_move_edit_line") and self.backscatter_move_edit_line is not None:
            self.backscatter_move_edit_line.set_data([a_lon, b_lon], [a_lat, b_lat])
        else:
            self.backscatter_move_edit_line, = self.ax.plot(
                [a_lon, b_lon], [a_lat, b_lat],
                color="orange", linewidth=2, linestyle="-", zorder=44,
            )
        half_width_m = float(getattr(self, "backscatter_box_half_width_m", 0.0) or 0.0)
        if half_width_m > 0 and hasattr(self, "_backscatter_oriented_box_vertices"):
            vertices = self._backscatter_oriented_box_vertices(a_lat, a_lon, b_lat, b_lon, half_width_m)
            if vertices and hasattr(self, "_update_backscatter_box_patch"):
                self._update_backscatter_box_patch(vertices)
        self.canvas.draw_idle()

    def _on_backscatter_move_handle_release(self, event):
        if not getattr(self, "backscatter_box_move_waypoints_mode", False):
            return
        if not getattr(self, "dragging_backscatter_move_handle", None):
            return
        self.dragging_backscatter_move_handle = None
        if hasattr(self, "backscatter_move_edit_line") and self.backscatter_move_edit_line is not None:
            try:
                self.backscatter_move_edit_line.remove()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            self.backscatter_move_edit_line = None
        centerline = getattr(self, "backscatter_box_centerline", None)
        if centerline and len(centerline) == 2 and centerline[0] and centerline[1]:
            (a_lat, a_lon), (b_lat, b_lon) = centerline
            axis_len_m = self._approx_map_distance_m(a_lat, a_lon, b_lat, b_lon)
            if not np.isfinite(axis_len_m) or axis_len_m <= 0.05:
                self._show_message(
                    "warning",
                    "Move Waypoints",
                    "Centerline length is too small. Move endpoints farther apart.",
                )
                self._refresh_backscatter_geometry_from_centerline()
            else:
                self._refresh_backscatter_geometry_from_centerline()
        if getattr(self, "backscatter_box_move_waypoints_mode", False):
            self._create_backscatter_move_waypoint_handles()

    def _on_backscatter_draw_box_toggled(self, checked):
        """Enable/disable map box drawing mode for backscatter statistics."""
        self.backscatter_box_draw_mode = bool(checked)
        if self.backscatter_box_draw_mode:
            if getattr(self, "backscatter_box_move_waypoints_mode", False):
                self._stop_backscatter_move_waypoints_mode(redraw=False)
            self.backscatter_box_edit_width_mode = False
            if hasattr(self, "backscatter_edit_width_btn"):
                self.backscatter_edit_width_btn.blockSignals(True)
                self.backscatter_edit_width_btn.setChecked(False)
                self.backscatter_edit_width_btn.blockSignals(False)
            # Starting a new area/line draw should clear any previously saved
            # backscatter area geometry, but must not clear other survey types.
            had_existing_geometry = bool(
                getattr(self, "backscatter_box_centerline", None)
                or getattr(self, "backscatter_box_vertices", None)
                or getattr(self, "backscatter_box_patch", None)
                or getattr(self, "backscatter_box_centerline_line", None)
            )
            self.backscatter_box_stage = 0
            self.backscatter_box_centerline = None
            self.backscatter_box_width_point = None
            self.backscatter_box_vertices = None
            self.backscatter_box_half_width_m = None
            self.backscatter_box_stats = None
            if hasattr(self, "backscatter_box_patch") and self.backscatter_box_patch is not None:
                try:
                    self.backscatter_box_patch.remove()
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
                self.backscatter_box_patch = None
            if hasattr(self, "backscatter_box_centerline_line") and self.backscatter_box_centerline_line is not None:
                try:
                    self.backscatter_box_centerline_line.remove()
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
                self.backscatter_box_centerline_line = None
            if hasattr(self, "backscatter_stats_dialog") and self.backscatter_stats_dialog is not None:
                try:
                    self.backscatter_stats_dialog.close()
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
                self.backscatter_stats_dialog = None
                self.backscatter_stats_canvas = None
                self.backscatter_stats_img_ax = None
                self.backscatter_stats_ax = None
                self.backscatter_stats_text_label = None
            if hasattr(self, "backscatter_draw_box_btn"):
                self.backscatter_draw_box_btn.setText("Draw Center Line")
                self.backscatter_draw_box_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
            self.canvas_widget.setCursor(Qt.CursorShape.CrossCursor)
            if had_existing_geometry:
                try:
                    self._plot_survey_plan(preserve_view_limits=True)
                except Exception:
                    self.canvas.draw_idle()
        else:
            had_partial = int(getattr(self, "backscatter_box_stage", 0)) > 0
            self.backscatter_box_stage = 0
            if had_partial:
                self.backscatter_box_centerline = None
                self.backscatter_box_width_point = None
            if hasattr(self, "_clear_backscatter_draw_tooltip"):
                self._clear_backscatter_draw_tooltip()
            if hasattr(self, "backscatter_draw_box_btn"):
                self.backscatter_draw_box_btn.setText("Select Area/Line")
                self.backscatter_draw_box_btn.setStyleSheet("")
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            if had_partial:
                try:
                    self._plot_survey_plan(preserve_view_limits=True)
                except Exception:
                    self.canvas.draw_idle()

    def _on_backscatter_edit_width_toggled(self, checked):
        """Enable/disable width edit mode for an existing backscatter area centerline."""
        self.backscatter_box_edit_width_mode = bool(checked)
        if self.backscatter_box_edit_width_mode:
            if getattr(self, "backscatter_box_move_waypoints_mode", False):
                self._stop_backscatter_move_waypoints_mode(redraw=False)
            centerline = getattr(self, "backscatter_box_centerline", None)
            if not centerline or centerline[0] is None or centerline[1] is None:
                self.backscatter_box_edit_width_mode = False
                if hasattr(self, "backscatter_edit_width_btn"):
                    self.backscatter_edit_width_btn.blockSignals(True)
                    self.backscatter_edit_width_btn.setChecked(False)
                    self.backscatter_edit_width_btn.setText("Edit Area Width")
                    self.backscatter_edit_width_btn.setStyleSheet("")
                    self.backscatter_edit_width_btn.blockSignals(False)
                self._show_message("info", "Edit Area Width", "Select an area first, then edit width.")
                return
            self.backscatter_box_draw_mode = False
            self.backscatter_box_stage = 0
            if hasattr(self, "backscatter_draw_box_btn"):
                self.backscatter_draw_box_btn.blockSignals(True)
                self.backscatter_draw_box_btn.setChecked(False)
                self.backscatter_draw_box_btn.blockSignals(False)
            if hasattr(self, "backscatter_edit_width_btn"):
                self.backscatter_edit_width_btn.setText("Set Width")
                self.backscatter_edit_width_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
            self.canvas_widget.setCursor(Qt.CursorShape.CrossCursor)
        else:
            if hasattr(self, "backscatter_edit_width_btn"):
                self.backscatter_edit_width_btn.setText("Edit Area Width")
                self.backscatter_edit_width_btn.setStyleSheet("")
            if hasattr(self, "_clear_backscatter_draw_tooltip"):
                self._clear_backscatter_draw_tooltip()
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)

    def _on_backscatter_show_stats_clicked(self):
        """Open backscatter statistics dialog for the currently saved box."""
        stats = None
        has_saved_geometry = bool(
            (
                getattr(self, "backscatter_box_vertices", None)
                and len(getattr(self, "backscatter_box_vertices", []) or []) == 4
            )
            or (
                getattr(self, "backscatter_box_centerline", None)
                and len(getattr(self, "backscatter_box_centerline", []) or []) == 2
            )
        )
        if not has_saved_geometry:
            self._show_message("info", "Backscatter Statistics", "Draw a box first to compute statistics.")
            return

        # Always recompute on open so latest NaN/filter settings are reflected.
        if getattr(self, "geotiff_extent", None) is None:
            self._show_message(
                "info",
                "Backscatter Statistics",
                "Load bathymetry first so area statistics can be computed.",
            )
            return
        try:
            self.backscatter_box_stats = self._compute_backscatter_box_stats()
        except Exception:
            self.backscatter_box_stats = None
        stats = getattr(self, "backscatter_box_stats", None)
        if not stats:
            self._show_message(
                "info",
                "Backscatter Statistics",
                "Could not compute statistics for the current area. Try reloading the GeoTIFF(s) and reopening stats.",
            )
            return
        self._show_backscatter_stats_dialog()

    def _zoom_to_backscatter_line_or_area(self):
        """Fit the map view to the current Backscatter centerline plus any
        defined area-box vertices, with a small lat/lon pad. Used by the
        Backscatter import flow and by the post-GMRT-download tab-aware
        re-zoom; safe to call when nothing is selected (no-op)."""
        try:
            lon_vals = []
            lat_vals = []
            centerline = getattr(self, "backscatter_box_centerline", None)
            if centerline and len(centerline) == 2:
                for lat, lon in centerline:
                    if lat is not None and lon is not None:
                        lat_vals.append(float(lat))
                        lon_vals.append(float(lon))
            vertices = getattr(self, "backscatter_box_vertices", None)
            if vertices and len(vertices) == 4:
                for lon, lat in vertices:
                    lat_vals.append(float(lat))
                    lon_vals.append(float(lon))
            if not (lon_vals and lat_vals):
                return
            lon_min, lon_max = min(lon_vals), max(lon_vals)
            lat_min, lat_max = min(lat_vals), max(lat_vals)
            lon_pad = max((lon_max - lon_min) * 0.2, 0.001)
            lat_pad = max((lat_max - lat_min) * 0.2, 0.001)
            xlim = (lon_min - lon_pad, lon_max + lon_pad)
            ylim = (lat_min - lat_pad, lat_max + lat_pad)
            if (getattr(self, "geotiff_dataset_original", None) is not None
                    and hasattr(self, "_apply_map_zoom_limits_and_reload_geotiff")):
                self._apply_map_zoom_limits_and_reload_geotiff(xlim, ylim)
            else:
                self.ax.set_xlim(*xlim)
                self.ax.set_ylim(*ylim)
                self.canvas.draw_idle()
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _on_backscatter_zoom_to_line_clicked(self):
        """Zoom map to selected backscatter area bounds (box, not centerline)."""
        vertices = getattr(self, "backscatter_box_vertices", None)
        if not vertices or len(vertices) != 4:
            self._show_message("info", "Backscatter Area", "Select an area first.")
            return
        verts = np.array(vertices, dtype=float)
        if verts.shape != (4, 2):
            self._show_message("info", "Backscatter Area", "Select an area first.")
            return
        lon_min = float(np.min(verts[:, 0]))
        lon_max = float(np.max(verts[:, 0]))
        lat_min = float(np.min(verts[:, 1]))
        lat_max = float(np.max(verts[:, 1]))
        dlon = max(1e-6, lon_max - lon_min)
        dlat = max(1e-6, lat_max - lat_min)
        xlim = (lon_min - 0.05 * dlon, lon_max + 0.05 * dlon)
        ylim = (lat_min - 0.05 * dlat, lat_max + 0.05 * dlat)
        if getattr(self, "geotiff_dataset_original", None) is not None and hasattr(self, "_apply_map_zoom_limits_and_reload_geotiff"):
            self._apply_map_zoom_limits_and_reload_geotiff(xlim, ylim)
        else:
            self.ax.set_xlim(xlim)
            self.ax.set_ylim(ylim)
            self.canvas.draw_idle()

    def _on_backscatter_remove_line_clicked(self):
        """Remove backscatter normalization centerline and area overlay."""
        self._on_backscatter_clear_box_clicked()

    def _on_backscatter_clear_box_clicked(self):
        """Remove backscatter stats box overlay and clear cached statistics."""
        if getattr(self, "backscatter_box_move_waypoints_mode", False):
            self._stop_backscatter_move_waypoints_mode(redraw=False)
        self.backscatter_box_draw_mode = False
        self.backscatter_box_edit_width_mode = False
        self.backscatter_box_stage = 0
        self.backscatter_box_centerline = None
        self.backscatter_box_width_point = None
        if hasattr(self, "_clear_backscatter_draw_tooltip"):
            self._clear_backscatter_draw_tooltip()
        self.backscatter_box_vertices = None
        self.backscatter_box_half_width_m = None
        self.backscatter_box_stats = None
        if hasattr(self, "backscatter_draw_box_btn"):
            self.backscatter_draw_box_btn.blockSignals(True)
            self.backscatter_draw_box_btn.setChecked(False)
            self.backscatter_draw_box_btn.setText("Select Area/Line")
            self.backscatter_draw_box_btn.setStyleSheet("")
            self.backscatter_draw_box_btn.blockSignals(False)
        if hasattr(self, "backscatter_edit_width_btn"):
            self.backscatter_edit_width_btn.blockSignals(True)
            self.backscatter_edit_width_btn.setChecked(False)
            self.backscatter_edit_width_btn.setText("Edit Area Width")
            self.backscatter_edit_width_btn.setStyleSheet("")
            self.backscatter_edit_width_btn.blockSignals(False)
        if hasattr(self, "backscatter_box_patch") and self.backscatter_box_patch is not None:
            try:
                self.backscatter_box_patch.remove()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            self.backscatter_box_patch = None
        if hasattr(self, "backscatter_box_centerline_line") and self.backscatter_box_centerline_line is not None:
            try:
                self.backscatter_box_centerline_line.remove()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            self.backscatter_box_centerline_line = None
        if hasattr(self, "backscatter_stats_dialog") and self.backscatter_stats_dialog is not None:
            try:
                self.backscatter_stats_dialog.close()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
            self.backscatter_stats_dialog = None
            self.backscatter_stats_canvas = None
            self.backscatter_stats_img_ax = None
            self.backscatter_stats_ax = None
            self.backscatter_stats_text_label = None
        self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
        try:
            self._plot_survey_plan(preserve_view_limits=True)
        except Exception:
            self.canvas.draw_idle()
        if hasattr(self, "_draw_current_profile"):
            self._draw_current_profile()
        if hasattr(self, "backscatter_box_width_entry"):
            self.backscatter_box_width_entry.clear()
        self._update_backscatter_area_button_states()

    def _update_backscatter_box_patch(self, vertices):
        """Create/update temporary cyan oriented rectangle while drawing."""
        if not vertices or len(vertices) != 4:
            return
        if hasattr(self, "backscatter_box_patch") and self.backscatter_box_patch is not None:
            try:
                self.backscatter_box_patch.set_xy(vertices)
            except Exception:
                self.backscatter_box_patch = None
        if self.backscatter_box_patch is None:
            try:
                from matplotlib.patches import Polygon
                self.backscatter_box_patch = Polygon(
                    vertices,
                    closed=True,
                    fill=False,
                    edgecolor="cyan",
                    linewidth=2.0,
                    linestyle="-",
                    zorder=40,
                )
                self.ax.add_patch(self.backscatter_box_patch)
            except Exception:
                self.backscatter_box_patch = None

    def _backscatter_oriented_box_vertices(self, a_lat, a_lon, b_lat, b_lon, half_width_m):
        """Return 4 oriented rectangle vertices around centerline AB with symmetric half-width."""
        center_lat = (a_lat + b_lat) / 2.0
        m_per_deg_lat = 111320.0
        m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat))
        if m_per_deg_lon == 0:
            return None
        ax, ay = a_lon * m_per_deg_lon, a_lat * m_per_deg_lat
        bx, by = b_lon * m_per_deg_lon, b_lat * m_per_deg_lat
        vx, vy = bx - ax, by - ay
        norm = np.hypot(vx, vy)
        if norm <= 0:
            return None
        px, py = -vy / norm, vx / norm
        ox, oy = px * half_width_m, py * half_width_m
        p1l = ((ax + ox) / m_per_deg_lon, (ay + oy) / m_per_deg_lat)
        p2l = ((bx + ox) / m_per_deg_lon, (by + oy) / m_per_deg_lat)
        p2r = ((bx - ox) / m_per_deg_lon, (by - oy) / m_per_deg_lat)
        p1r = ((ax - ox) / m_per_deg_lon, (ay - oy) / m_per_deg_lat)
        return [p1l, p2l, p2r, p1r]

    def _backscatter_half_width_from_point(self, a_lat, a_lon, b_lat, b_lon, p_lat, p_lon):
        """Perpendicular distance (meters) from point P to centerline AB."""
        center_lat = (a_lat + b_lat + p_lat) / 3.0
        m_per_deg_lat = 111320.0
        m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat))
        if m_per_deg_lon == 0:
            return 0.0
        ax, ay = a_lon * m_per_deg_lon, a_lat * m_per_deg_lat
        bx, by = b_lon * m_per_deg_lon, b_lat * m_per_deg_lat
        px, py = p_lon * m_per_deg_lon, p_lat * m_per_deg_lat
        vx, vy = bx - ax, by - ay
        wx, wy = px - ax, py - ay
        norm = np.hypot(vx, vy)
        if norm <= 0:
            return 0.0
        return abs(vx * wy - vy * wx) / norm

    def _get_backscatter_centerline_with_lead_in(self):
        """Return saved centerline endpoints extended by Lead-in at both ends."""
        centerline = getattr(self, "backscatter_box_centerline", None)
        if not centerline or len(centerline) != 2 or centerline[0] is None or centerline[1] is None:
            return None
        (a_lat, a_lon), (b_lat, b_lon) = centerline
        lead_in_m = float(max(0.0, getattr(self, "backscatter_lead_in_m", 0.0) or 0.0))
        if lead_in_m <= 0.0:
            return (a_lat, a_lon), (b_lat, b_lon)
        geod = pyproj.Geod(ellps="WGS84")
        az_ab, az_ba, _ = geod.inv(a_lon, a_lat, b_lon, b_lat)
        a_lon_ext, a_lat_ext, _ = geod.fwd(a_lon, a_lat, az_ba, lead_in_m)
        b_lon_ext, b_lat_ext, _ = geod.fwd(b_lon, b_lat, az_ab, lead_in_m)
        return (a_lat_ext, a_lon_ext), (b_lat_ext, b_lon_ext)

    def _finalize_backscatter_box(self, vertices, centerline, half_width_m):
        """Finalize oriented box polygon, compute stats, redraw, and open stats dialog."""
        if not vertices or len(vertices) != 4:
            self._show_message("warning", "Backscatter Box", "Could not create oriented box.")
            return
        self.backscatter_box_vertices = vertices
        self.backscatter_box_centerline = centerline
        self.backscatter_box_half_width_m = float(max(0.0, half_width_m))
        self.backscatter_box_stats = self._compute_backscatter_box_stats()
        self._plot_survey_plan(preserve_view_limits=True)
        if hasattr(self, "_draw_current_profile"):
            self._draw_current_profile()
        if hasattr(self, "_update_backscatter_export_name_default"):
            self._update_backscatter_export_name_default()
        self._sync_backscatter_box_width_entry()
        self._update_backscatter_area_button_states()
        self._show_backscatter_stats_dialog()

    def _compute_backscatter_box_stats(self):
        """Compute histogram input and dimensions for current backscatter box."""
        if self.backscatter_box_vertices is None:
            return None
        extent = getattr(self, "geotiff_extent", None)
        if extent is None:
            return None
        vertices = np.array(self.backscatter_box_vertices, dtype=float)
        if vertices.shape != (4, 2):
            return None
        lon_min = float(np.min(vertices[:, 0]))
        lon_max = float(np.max(vertices[:, 0]))
        lat_min = float(np.min(vertices[:, 1]))
        lat_max = float(np.max(vertices[:, 1]))
        left, right, bottom, top = extent
        if right == left or top == bottom:
            return None
        geod = pyproj.Geod(ellps="WGS84")
        centerline = getattr(self, "backscatter_box_centerline", None)
        if centerline and len(centerline) == 2:
            (a_lat, a_lon), (b_lat, b_lon) = centerline
            _, _, height_m = geod.inv(a_lon, a_lat, b_lon, b_lat)
        else:
            height_m = 0.0
        width_m = 2.0 * float(getattr(self, "backscatter_box_half_width_m", 0.0) or 0.0)
        rectified = self._compute_backscatter_box_rectified_image()
        rectified_img = rectified.get("image")
        if rectified_img is not None and np.size(rectified_img) > 0:
            valid = np.array(rectified_img[np.isfinite(rectified_img)], dtype=float)
        else:
            valid = np.array([], dtype=float)
        bathy_rect = self._compute_rectified_slope_aspect_from_bathy()
        bathy_rectified = self._compute_rectified_box_image_from_source("bathy").get("image")
        return {
            "values": valid,
            "width_m": float(abs(width_m)),
            "height_m": float(abs(height_m)),
            "rectified_image": rectified_img,
            "rectified_long_m": float(rectified.get("long_m", 0.0)),
            "rectified_short_m": float(rectified.get("short_m", 0.0)),
            "bathy_rectified": bathy_rectified,
            "slope_rectified": bathy_rect.get("slope"),
        }

    def _get_backscatter_display_vmin_vmax(self, values):
        """Compute display scaling for backscatter using the same percent-clip rules as main map."""
        valid = np.isfinite(values)
        if not np.any(valid):
            return 0.0, 1.0
        arr = values[valid]
        if getattr(self, "backscatter_percent_clip_enabled", True):
            min_pct = float(getattr(self, "backscatter_percent_clip_min", 0.5))
            max_pct = float(getattr(self, "backscatter_percent_clip_max", 0.5))
            min_pct = max(0.0, min(49.9, min_pct))
            max_pct = max(0.0, min(49.9, max_pct))
            low_q = min_pct
            high_q = 100.0 - max_pct
            if high_q <= low_q:
                low_q = 0.5
                high_q = 99.5
            vmin = float(np.nanpercentile(arr, low_q))
            vmax = float(np.nanpercentile(arr, high_q))
        else:
            vmin = float(np.nanmin(arr))
            vmax = float(np.nanmax(arr))
        if vmin >= vmax:
            vmin = float(np.nanmin(arr))
            vmax = float(np.nanmax(arr))
        if vmin >= vmax:
            vmax = vmin + 1e-6
        return vmin, vmax

    def _sample_dataset_band_on_wgs84_grid(self, src_ds, band_index, sample_lon, sample_lat, apply_bathy_nan=False, nan_cutoff=None):
        """Sample a rasterio dataset band at WGS84 lon/lat points and return image-shaped array."""
        out = np.full(sample_lon.shape, np.nan, dtype=float)
        lon_flat = np.asarray(sample_lon, dtype=float).ravel()
        lat_flat = np.asarray(sample_lat, dtype=float).ravel()
        if lon_flat.size == 0:
            return out

        if src_ds.crs is not None and str(src_ds.crs) != "EPSG:4326":
            transformer = pyproj.Transformer.from_crs("EPSG:4326", src_ds.crs, always_xy=True)
            xs, ys = transformer.transform(lon_flat, lat_flat)
        else:
            xs, ys = lon_flat, lat_flat

        rows, cols = rowcol(src_ds.transform, xs, ys)
        rows = np.asarray(rows, dtype=int)
        cols = np.asarray(cols, dtype=int)
        valid = (
            np.isfinite(xs)
            & np.isfinite(ys)
            & (rows >= 0)
            & (rows < int(src_ds.height))
            & (cols >= 0)
            & (cols < int(src_ds.width))
        )
        if not np.any(valid):
            return out

        valid_rows = rows[valid]
        valid_cols = cols[valid]
        rmin = int(np.min(valid_rows))
        rmax = int(np.max(valid_rows))
        cmin = int(np.min(valid_cols))
        cmax = int(np.max(valid_cols))
        window = Window.from_slices((rmin, rmax + 1), (cmin, cmax + 1))
        data = src_ds.read(int(band_index), window=window).astype(float)

        local_rows = valid_rows - rmin
        local_cols = valid_cols - cmin
        sampled = data[local_rows, local_cols]
        out_flat = out.ravel()
        out_flat[np.where(valid)[0]] = sampled

        if src_ds.nodata is not None:
            out[np.isclose(out, float(src_ds.nodata), rtol=0.0, atol=1e-9)] = np.nan
        if nan_cutoff is not None:
            cutoff = float(nan_cutoff)
            atol = max(1e-6, abs(cutoff) * 1e-9)
            out[np.isclose(out, cutoff, rtol=0.0, atol=atol)] = np.nan
        if apply_bathy_nan:
            self._apply_geotiff_nan_filter(out)
        return out

    def _get_source_pixel_size_m(self, source_key, center_lat):
        """Estimate source pixel size in meters for full-resolution stats sampling."""
        if source_key == "bathy":
            ds = getattr(self, "geotiff_dataset_original", None)
            if ds is None:
                return 5.0
            tr = ds.transform
            res_x = abs(float(tr.a))
            res_y = abs(float(tr.e))
            if ds.crs is not None and str(ds.crs) != "EPSG:4326":
                return max(0.25, min(res_x, res_y))
            meters_per_deg_lon = max(1.0, 111320.0 * np.cos(np.radians(center_lat)))
            meters_per_deg_lat = 111320.0
            return max(0.25, min(res_x * meters_per_deg_lon, res_y * meters_per_deg_lat))

        path = getattr(self, "backscatter_geotiff_path", None)
        if not path or not os.path.isfile(path):
            return 5.0
        try:
            with rasterio.open(path) as ds:
                tr = ds.transform
                res_x = abs(float(tr.a))
                res_y = abs(float(tr.e))
                if ds.crs is not None and str(ds.crs) != "EPSG:4326":
                    return max(0.25, min(res_x, res_y))
                meters_per_deg_lon = max(1.0, 111320.0 * np.cos(np.radians(center_lat)))
                meters_per_deg_lat = 111320.0
                return max(0.25, min(res_x * meters_per_deg_lon, res_y * meters_per_deg_lat))
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return 5.0

    def _compute_rectified_box_image_from_source(self, source_key):
        """Return de-rotated image using full-resolution source raster(s), independent of display grid."""
        centerline = getattr(self, "backscatter_box_centerline", None)
        half_width = float(getattr(self, "backscatter_box_half_width_m", 0.0) or 0.0)
        if (
            centerline is None
            or len(centerline) != 2
            or centerline[0] is None
            or centerline[1] is None
            or half_width <= 0.0
        ):
            return {"image": None, "long_m": 0.0, "short_m": 0.0}

        (a_lat, a_lon), (b_lat, b_lon) = centerline
        geod = pyproj.Geod(ellps="WGS84")
        _, _, centerline_len_m = geod.inv(a_lon, a_lat, b_lon, b_lat)
        width_m = 2.0 * half_width
        along_m = float(centerline_len_m)
        cross_m = float(width_m)
        if along_m <= 0.0 or cross_m <= 0.0:
            return {"image": None, "long_m": 0.0, "short_m": 0.0}

        center_lat = 0.5 * (a_lat + b_lat)
        center_lon = 0.5 * (a_lon + b_lon)
        m_per_deg_lat = 111320.0
        m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat))
        if abs(m_per_deg_lon) < 1e-9:
            return {"image": None, "long_m": long_m, "short_m": short_m}

        ax_m = np.array([a_lon * m_per_deg_lon, a_lat * m_per_deg_lat], dtype=float)
        bx_m = np.array([b_lon * m_per_deg_lon, b_lat * m_per_deg_lat], dtype=float)
        c_m = 0.5 * (ax_m + bx_m)
        ab_vec = bx_m - ax_m
        ab_norm = float(np.hypot(ab_vec[0], ab_vec[1]))
        if ab_norm <= 0.0:
            return {"image": None, "long_m": long_m, "short_m": short_m}
        # Along-track is fixed from Area Start -> Area End.
        u_along = ab_vec / ab_norm
        # X axis increases to starboard so port is always on the left side of plots.
        v_cross = np.array([u_along[1], -u_along[0]], dtype=float)

        base_res_m = self._get_source_pixel_size_m(source_key, center_lat)
        nx = int(np.clip(np.ceil(cross_m / base_res_m) + 1, 32, 2400))
        ny = int(np.clip(np.ceil(along_m / base_res_m) + 1, 16, 1200))

        x_vals = np.linspace(-0.5 * cross_m, 0.5 * cross_m, nx)
        y_vals = np.linspace(-0.5 * along_m, 0.5 * along_m, ny)
        xx, yy = np.meshgrid(x_vals, y_vals)
        xy_m = c_m.reshape(1, 1, 2) + xx[..., None] * v_cross.reshape(1, 1, 2) + yy[..., None] * u_along.reshape(1, 1, 2)
        sample_lon = xy_m[..., 0] / m_per_deg_lon
        sample_lat = xy_m[..., 1] / m_per_deg_lat

        if source_key == "bathy":
            ds = getattr(self, "geotiff_dataset_original", None)
            if ds is None:
                return {"image": None, "long_m": cross_m, "short_m": along_m}
            image = self._sample_dataset_band_on_wgs84_grid(
                ds,
                1,
                sample_lon,
                sample_lat,
                apply_bathy_nan=True,
            )
            return {"image": image, "long_m": cross_m, "short_m": along_m}

        path = getattr(self, "backscatter_geotiff_path", None)
        if not path or not os.path.isfile(path):
            return {"image": None, "long_m": cross_m, "short_m": along_m}
        band_index = int(getattr(self, "backscatter_selected_band", 1) or 1)
        try:
            with rasterio.open(path) as src:
                band_index = max(1, min(int(getattr(src, "count", 1)), band_index))
                image = self._sample_dataset_band_on_wgs84_grid(
                    src,
                    band_index,
                    sample_lon,
                    sample_lat,
                    apply_bathy_nan=False,
                    nan_cutoff=self._get_backscatter_nan_cutoff(),
                )
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return {"image": None, "long_m": cross_m, "short_m": along_m}
        return {"image": image, "long_m": cross_m, "short_m": along_m}

    def _compute_backscatter_box_rectified_image(self):
        """Return a de-rotated backscatter image from full-resolution source raster."""
        return self._compute_rectified_box_image_from_source("backscatter")

    def _compute_rectified_slope_aspect_from_bathy(self):
        """Compute slope and aspect from bathymetry in the selected rectified box frame."""
        rect = self._compute_rectified_box_image_from_source("bathy")
        bathy = rect.get("image")
        long_m = float(rect.get("long_m", 0.0))
        short_m = float(rect.get("short_m", 0.0))
        if bathy is None or np.size(bathy) == 0:
            return {"slope": None, "aspect": None}
        ny, nx = bathy.shape
        if nx < 2 or ny < 2 or long_m <= 0.0 or short_m <= 0.0:
            return {"slope": None, "aspect": None}

        dx_m = long_m / max(1, nx - 1)
        dy_m = short_m / max(1, ny - 1)
        z = np.array(bathy, dtype=float)
        valid = np.isfinite(z)

        # NaN-aware finite differences: only compute where neighbors are valid.
        dz_dx = np.full_like(z, np.nan, dtype=float)
        dz_dy = np.full_like(z, np.nan, dtype=float)
        if nx >= 3:
            inner_x = (
                valid[:, 2:]
                & valid[:, 1:-1]
                & valid[:, :-2]
            )
            tmp_dx = (z[:, 2:] - z[:, :-2]) / (2.0 * dx_m)
            dz_dx[:, 1:-1][inner_x] = tmp_dx[inner_x]
        if ny >= 3:
            inner_y = (
                valid[2:, :]
                & valid[1:-1, :]
                & valid[:-2, :]
            )
            tmp_dy = (z[2:, :] - z[:-2, :]) / (2.0 * dy_m)
            dz_dy[1:-1, :][inner_y] = tmp_dy[inner_y]

        slope_deg = np.degrees(np.arctan(np.sqrt(dz_dx ** 2 + dz_dy ** 2)))
        aspect_deg = (np.degrees(np.arctan2(dz_dy, -dz_dx)) + 360.0) % 360.0
        invalid = ~valid | ~np.isfinite(dz_dx) | ~np.isfinite(dz_dy)
        slope_deg[invalid] = np.nan
        aspect_deg[invalid] = np.nan
        return {"slope": slope_deg, "aspect": aspect_deg}

    def _show_backscatter_stats_dialog(self):
        """Create/show Backscatter Statistics dialog with histogram and box dimensions."""
        stats = getattr(self, "backscatter_box_stats", None)
        if not stats:
            return
        if self.backscatter_stats_dialog is None:
            self.backscatter_stats_dialog = QDialog(self)
            self.backscatter_stats_dialog.setWindowTitle("Backscatter Statistics")
            self.backscatter_stats_dialog.resize(1100, 760)
            layout = QVBoxLayout(self.backscatter_stats_dialog)
            top_row = QWidget()
            top_layout = QVBoxLayout(top_row)
            top_layout.setContentsMargins(0, 0, 0, 0)
            fig = Figure(figsize=(6.8, 6.4))
            self.backscatter_stats_img_ax = fig.add_subplot(221)
            self.backscatter_stats_ax = fig.add_subplot(222)
            self.backscatter_stats_aspect_ax = fig.add_subplot(223)
            self.backscatter_stats_slope_ax = fig.add_subplot(224)
            fig.subplots_adjust(wspace=0.26, hspace=0.32, bottom=0.09, top=0.94, left=0.07, right=0.98)
            self.backscatter_stats_canvas = FigureCanvas(fig)
            self.backscatter_stats_motion_cid = self.backscatter_stats_canvas.mpl_connect(
                "motion_notify_event", self._on_backscatter_stats_motion
            )
            top_layout.addWidget(self.backscatter_stats_canvas)
            layout.addWidget(top_row)

        vals = stats.get("values", np.array([]))
        rectified_img = stats.get("rectified_image", None)
        long_m = float(stats.get("rectified_long_m", 0.0))
        short_m = float(stats.get("rectified_short_m", 0.0))
        slope_rectified = stats.get("slope_rectified", None)
        bathy_rectified = stats.get("bathy_rectified", None)
        self._backscatter_stats_rectified_img = rectified_img
        self._backscatter_stats_slope_rectified = slope_rectified
        self._backscatter_stats_bathy_rectified = bathy_rectified
        self._backscatter_stats_long_m = long_m
        self._backscatter_stats_short_m = short_m
        x_min = -0.5 * long_m
        x_max = 0.5 * long_m
        self.backscatter_stats_img_ax.clear()
        if rectified_img is not None and np.size(rectified_img) > 0 and np.any(np.isfinite(rectified_img)):
            vmin, vmax = self._get_backscatter_display_vmin_vmax(rectified_img)
            self.backscatter_stats_img_ax.imshow(
                rectified_img,
                cmap="gray",
                origin="lower",
                aspect="auto",
                extent=(x_min, x_max, 0.0, short_m),
                vmin=vmin,
                vmax=vmax,
                interpolation="nearest",
            )
            self.backscatter_stats_img_ax.set_title("Backscatter Area (Cross-Track × Along-Track)")
            self.backscatter_stats_img_ax.set_xlabel("Cross-Track (m)  [Port - / + Starboard]")
            self.backscatter_stats_img_ax.set_ylabel("Along-Track (m)")
            self.backscatter_stats_img_hover_text = self.backscatter_stats_img_ax.text(
                0.02, 0.98, "Value: -",
                transform=self.backscatter_stats_img_ax.transAxes,
                ha="left", va="top", fontsize=8,
                bbox=dict(boxstyle="round", facecolor="white", alpha=0.8),
                zorder=20,
            )
        else:
            self.backscatter_stats_img_ax.text(
                0.5,
                0.5,
                "No valid backscatter image for selected area.",
                transform=self.backscatter_stats_img_ax.transAxes,
                ha="center",
                va="center",
            )
            self.backscatter_stats_img_ax.set_title("Backscatter Area (Cross-Track × Along-Track)")
            self.backscatter_stats_img_ax.set_xlabel("Cross-Track (m)  [Port - / + Starboard]")
            self.backscatter_stats_img_ax.set_ylabel("Along-Track (m)")
            self.backscatter_stats_img_hover_text = None

        self.backscatter_stats_slope_ax.clear()
        if slope_rectified is not None and np.size(slope_rectified) > 0 and np.any(np.isfinite(slope_rectified)):
            smin = float(np.nanmin(slope_rectified))
            smax = float(np.nanmax(slope_rectified))
            if smin >= smax:
                smax = smin + 1e-6
            self.backscatter_stats_slope_ax.imshow(
                slope_rectified,
                cmap="inferno",
                origin="lower",
                aspect="auto",
                extent=(x_min, x_max, 0.0, short_m),
                vmin=smin,
                vmax=smax,
                interpolation="nearest",
            )
            self.backscatter_stats_slope_ax.set_title("Bathymetry Slope (deg)")
            self.backscatter_stats_slope_ax.set_xlabel("Cross-Track (m)  [Port - / + Starboard]")
            self.backscatter_stats_slope_ax.set_ylabel("Along-Track (m)")
            self.backscatter_stats_slope_hover_text = self.backscatter_stats_slope_ax.text(
                0.02, 0.98, "Value: -",
                transform=self.backscatter_stats_slope_ax.transAxes,
                ha="left", va="top", fontsize=8,
                bbox=dict(boxstyle="round", facecolor="white", alpha=0.8),
                zorder=20,
            )
        else:
            self.backscatter_stats_slope_ax.text(
                0.5, 0.5, "No valid slope map.",
                transform=self.backscatter_stats_slope_ax.transAxes,
                ha="center", va="center",
            )
            self.backscatter_stats_slope_ax.set_title("Bathymetry Slope (deg)")
            self.backscatter_stats_slope_ax.set_xlabel("Cross-Track (m)  [Port - / + Starboard]")
            self.backscatter_stats_slope_ax.set_ylabel("Along-Track (m)")
            self.backscatter_stats_slope_hover_text = None

        self.backscatter_stats_aspect_ax.clear()
        if bathy_rectified is not None and np.size(bathy_rectified) > 0 and np.any(np.isfinite(bathy_rectified)):
            bmin = float(np.nanmin(bathy_rectified))
            bmax = float(np.nanmax(bathy_rectified))
            if bmin >= bmax:
                bmax = bmin + 1e-6
            self.backscatter_stats_aspect_ax.imshow(
                bathy_rectified,
                cmap="rainbow",
                origin="lower",
                aspect="auto",
                extent=(x_min, x_max, 0.0, short_m),
                vmin=bmin,
                vmax=bmax,
                interpolation="nearest",
            )
            self.backscatter_stats_aspect_ax.set_title("Bathymetry (m)")
            self.backscatter_stats_aspect_ax.set_xlabel("Cross-Track (m)  [Port - / + Starboard]")
            self.backscatter_stats_aspect_ax.set_ylabel("Along-Track (m)")
            self.backscatter_stats_bathy_hover_text = self.backscatter_stats_aspect_ax.text(
                0.02, 0.98, "Value: -",
                transform=self.backscatter_stats_aspect_ax.transAxes,
                ha="left", va="top", fontsize=8,
                bbox=dict(boxstyle="round", facecolor="white", alpha=0.8),
                zorder=20,
            )
        else:
            self.backscatter_stats_aspect_ax.text(
                0.5, 0.5, "No valid bathymetry map.",
                transform=self.backscatter_stats_aspect_ax.transAxes,
                ha="center", va="center",
            )
            self.backscatter_stats_aspect_ax.set_title("Bathymetry (m)")
            self.backscatter_stats_aspect_ax.set_xlabel("Cross-Track (m)  [Port - / + Starboard]")
            self.backscatter_stats_aspect_ax.set_ylabel("Along-Track (m)")
            self.backscatter_stats_bathy_hover_text = None

        self.backscatter_stats_ax.clear()
        if vals.size > 0:
            counts, bin_edges, _ = self.backscatter_stats_ax.hist(
                vals, bins=40, color="steelblue", edgecolor="black", alpha=0.85
            )
            self._backscatter_hist_counts = np.array(counts, dtype=float)
            self._backscatter_hist_edges = np.array(bin_edges, dtype=float)
            self.backscatter_stats_ax.set_title("Backscatter Value Distribution")
            self.backscatter_stats_ax.set_xlabel("Backscatter Value")
            self.backscatter_stats_ax.set_ylabel("Count")
            self.backscatter_stats_hist_hover_text = self.backscatter_stats_ax.text(
                0.02, 0.98, "Bin: -\nCount: -",
                transform=self.backscatter_stats_ax.transAxes,
                ha="left", va="top", fontsize=8,
                bbox=dict(boxstyle="round", facecolor="white", alpha=0.8),
                zorder=20,
            )
        else:
            self._backscatter_hist_counts = None
            self._backscatter_hist_edges = None
            self.backscatter_stats_ax.text(
                0.5,
                0.5,
                "No valid backscatter values in selected box.",
                transform=self.backscatter_stats_ax.transAxes,
                ha="center",
                va="center",
            )
            self.backscatter_stats_ax.set_title("Backscatter Value Distribution")
            self.backscatter_stats_hist_hover_text = None
        self.backscatter_stats_ax.figure.subplots_adjust(wspace=0.26, hspace=0.32, bottom=0.09, top=0.94, left=0.07, right=0.98)
        self.backscatter_stats_canvas.draw_idle()

        self.backscatter_stats_dialog.show()
        self.backscatter_stats_dialog.raise_()
        self.backscatter_stats_dialog.activateWindow()

    def _save_backscatter_stats_png_without_hover(self, path, dpi=300, *, save_high=True, save_low=True):
        """Write stats figure to PNG without hover readout boxes (matplotlib text artists)."""
        if not save_high and not save_low:
            return
        canvas = getattr(self, "backscatter_stats_canvas", None)
        if canvas is None:
            return
        if save_high:
            export_utils.remove_export_file(path)
        if save_low:
            export_utils.remove_export_file(export_utils.low_resolution_png_path(path))
        hover_artists = [
            getattr(self, "backscatter_stats_img_hover_text", None),
            getattr(self, "backscatter_stats_slope_hover_text", None),
            getattr(self, "backscatter_stats_bathy_hover_text", None),
            getattr(self, "backscatter_stats_hist_hover_text", None),
        ]
        prev_vis = []
        for t in hover_artists:
            if t is not None:
                prev_vis.append((t, t.get_visible()))
                t.set_visible(False)
            else:
                prev_vis.append(None)
        try:
            fig = canvas.figure
            canvas.draw()
            if save_high:
                fig.savefig(path, dpi=dpi)
            if save_low:
                if save_high and os.path.isfile(path):
                    export_utils.save_existing_png_with_low_res(path)
                else:
                    low_path = export_utils.low_resolution_png_path(path)
                    fig.savefig(low_path, dpi=96)
        finally:
            for entry in prev_vis:
                if entry is not None:
                    t, vis = entry
                    t.set_visible(vis)
            canvas.draw_idle()

    def _on_backscatter_stats_motion(self, event):
        """Show upper-left value readout for backscatter/slope/bathymetry stats maps."""
        long_m = float(getattr(self, "_backscatter_stats_long_m", 0.0) or 0.0)
        short_m = float(getattr(self, "_backscatter_stats_short_m", 0.0) or 0.0)
        if long_m <= 0.0 or short_m <= 0.0:
            return
        x_min = -0.5 * long_m
        x_max = 0.5 * long_m

        def _update_for_axis(target_ax, arr, text_artist, fmt):
            if target_ax is None or text_artist is None or arr is None:
                return False
            if event.inaxes != target_ax or event.xdata is None or event.ydata is None:
                return False
            if np.size(arr) == 0:
                text_artist.set_text("Value: -")
                return True
            ny, nx = arr.shape
            x = float(np.clip(event.xdata, x_min, x_max))
            y = float(np.clip(event.ydata, 0.0, short_m))
            ix = int(np.clip(round(((x - x_min) / max(x_max - x_min, 1e-12)) * (nx - 1)), 0, nx - 1))
            iy = int(np.clip(round((y / max(short_m, 1e-12)) * (ny - 1)), 0, ny - 1))
            val = arr[iy, ix]
            text_artist.set_text("Value: -" if not np.isfinite(val) else fmt.format(float(val)))
            return True

        handled = False
        handled |= _update_for_axis(
            getattr(self, "backscatter_stats_img_ax", None),
            getattr(self, "_backscatter_stats_rectified_img", None),
            getattr(self, "backscatter_stats_img_hover_text", None),
            "Value: {:.3f}",
        )
        handled |= _update_for_axis(
            getattr(self, "backscatter_stats_slope_ax", None),
            getattr(self, "_backscatter_stats_slope_rectified", None),
            getattr(self, "backscatter_stats_slope_hover_text", None),
            "Value: {:.2f} deg",
        )
        handled |= _update_for_axis(
            getattr(self, "backscatter_stats_aspect_ax", None),
            getattr(self, "_backscatter_stats_bathy_rectified", None),
            getattr(self, "backscatter_stats_bathy_hover_text", None),
            "Value: {:.2f} m",
        )
        if (
            event.inaxes == getattr(self, "backscatter_stats_ax", None)
            and hasattr(self, "backscatter_stats_hist_hover_text")
            and self.backscatter_stats_hist_hover_text is not None
            and getattr(self, "_backscatter_hist_counts", None) is not None
            and getattr(self, "_backscatter_hist_edges", None) is not None
            and event.xdata is not None
            and event.ydata is not None
        ):
            counts = self._backscatter_hist_counts
            edges = self._backscatter_hist_edges
            idx = int(np.searchsorted(edges, event.xdata, side="right") - 1)
            if 0 <= idx < len(counts):
                lo = float(edges[idx])
                hi = float(edges[idx + 1])
                count = int(round(float(counts[idx])))
                if 0.0 <= event.ydata <= float(max(counts[idx], 0.0)):
                    self.backscatter_stats_hist_hover_text.set_text(
                        f"Bin: {lo:.3f} to {hi:.3f}\nCount: {count}"
                    )
                else:
                    self.backscatter_stats_hist_hover_text.set_text("Bin: -\nCount: -")
            else:
                self.backscatter_stats_hist_hover_text.set_text("Bin: -\nCount: -")
            handled = True
        if handled and hasattr(self, "backscatter_stats_canvas") and self.backscatter_stats_canvas is not None:
            self.backscatter_stats_canvas.draw_idle()

    def _zoom_to_geotiff(self):
        """Zooms the plot to the initial GeoTIFF bounds (same as when first loaded)."""
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot zoom to GeoTIFF.")
            return

        if self.geotiff_extent is None and getattr(self, "geotiff_original_extent", None) is None:
            self._show_message("warning", "No GeoTIFF", "No GeoTIFF underlay is loaded to zoom to.")
            return

        extent = getattr(self, "geotiff_original_extent", None) or self.geotiff_extent
        west, east = sorted((float(extent[0]), float(extent[1])))
        south, north = sorted((float(extent[2]), float(extent[3])))
        pad_lon = max((east - west) * 0.04, 0.001)
        pad_lat = max((north - south) * 0.04, 0.001)
        self.current_xlim = (west - pad_lon, east + pad_lon)
        self.current_ylim = (south - pad_lat, north + pad_lat)
        self.initial_geotiff_xlim = self.current_xlim
        self.initial_geotiff_ylim = self.current_ylim

        # Store these as the user's intended view limits BEFORE setting axes
        self._commit_map_limits(self.current_xlim, self.current_ylim)

        # Calculate zoom level based on the view extent vs original full GeoTIFF extent
        if self.dynamic_resolution_enabled:
            # Use original extent for comparison, not current extent (which may be a subset)
            if hasattr(self, 'geotiff_original_extent') and self.geotiff_original_extent is not None:
                full_extent = self.geotiff_original_extent
            elif hasattr(self, 'geotiff_extent') and self.geotiff_extent is not None:
                full_extent = self.geotiff_extent
            else:
                full_extent = None

            if full_extent is not None:
                full_width = full_extent[1] - full_extent[0]
                full_height = full_extent[3] - full_extent[2]
                current_width = self.current_xlim[1] - self.current_xlim[0]
                current_height = self.current_ylim[1] - self.current_ylim[0]

                width_ratio = current_width / full_width if full_width > 0 else 1.0
                height_ratio = current_height / full_height if full_height > 0 else 1.0
                # Use the larger ratio (more zoomed in) to determine resolution
                new_zoom_level = max(width_ratio, height_ratio)
                new_zoom_level = max(0.01, min(10.0, new_zoom_level))
                self.geotiff_zoom_level = new_zoom_level
            else:
                # If no extent available, use full resolution
                self.geotiff_zoom_level = 1.0
        else:
            # If dynamic resolution is disabled, use full resolution
            self.geotiff_zoom_level = 1.0

        # Reload GeoTIFF data at appropriate resolution for the view
        # This now uses the axis limits we just set
        if self.geotiff_dataset_original is not None:
            success = self._load_geotiff_at_resolution()
            if not success:
                self._show_message("warning", "GeoTIFF Reload", "Could not reload GeoTIFF data for the new view.")

        # Replot everything with preserve_view_limits=True to keep our limits.
        # Fit the file window computed above. The plot replaces current limits
        # with its own calculation, so those must not be read back here.
        fit_xlim = self.current_xlim
        fit_ylim = self.current_ylim
        self._plot_survey_plan(preserve_view_limits=True)
        if hasattr(self, "_fit_maplibre_to_limits"):
            self._fit_maplibre_to_limits(fit_xlim, fit_ylim)
        if hasattr(self, "_on_geotiff_loaded_line_info_depth"):
            self._on_geotiff_loaded_line_info_depth()
        if hasattr(self, "_update_roll_line_info_labels"):
            self._update_roll_line_info_labels()

    def _calculate_slope_at_point(self, lat, lon):
        """Calculate slope at a given lat/lon point."""
        if (self.geotiff_data_array is None or self.geotiff_extent is None):
            return None, None

        try:
            left, right, bottom, top = tuple(self.geotiff_extent)
            nrows, ncols = self.geotiff_data_array.shape

            col = int((lon - left) / (right - left) * (ncols - 1))
            row = int((top - lat) / (top - bottom) * (nrows - 1))

            if 0 <= row < nrows and 0 <= col < ncols:
                elevation = self.geotiff_data_array[row, col]

                center_lat_geotiff = (self.geotiff_extent[2] + self.geotiff_extent[3]) / 2
                m_per_deg_lat = 111320.0
                m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat_geotiff))

                res_lat_deg = (self.geotiff_extent[3] - self.geotiff_extent[2]) / self.geotiff_data_array.shape[0]
                res_lon_deg = (self.geotiff_extent[1] - self.geotiff_extent[0]) / self.geotiff_data_array.shape[1]

                dx_m = res_lon_deg * m_per_deg_lon
                dy_m = res_lat_deg * m_per_deg_lat

                window_size = 3
                r_start = max(0, row - window_size // 2)
                r_end = min(nrows, row + window_size // 2 + 1)
                c_start = max(0, col - window_size // 2)
                c_end = min(ncols, col + window_size // 2 + 1)

                window_data = self.geotiff_data_array[r_start:r_end, c_start:c_end]

                if window_data.size > 1 and not np.all(np.isnan(window_data)):
                    dz_dy, dz_dx = np.gradient(window_data, dy_m, dx_m)
                    slope_rad = np.arctan(np.sqrt(dz_dx**2 + dz_dy**2))
                    slope_degrees = np.degrees(slope_rad)
                    center_idx = window_size // 2
                    if center_idx < slope_degrees.shape[0] and center_idx < slope_degrees.shape[1]:
                        return elevation, slope_degrees[center_idx, center_idx]
                    return elevation, slope_degrees[0, 0]
                return elevation, None
            return None, None
        except Exception as e:
            print(f"Error calculating slope: {e}")
            return None, None

    def _get_depth_at_point(self, lat, lon):
        """Get depth/elevation at a given lat/lon point."""
        if (self.geotiff_data_array is None or self.geotiff_extent is None):
            return 0.0

        try:
            left, right, bottom, top = tuple(self.geotiff_extent)
            nrows, ncols = self.geotiff_data_array.shape

            col = int((lon - left) / (right - left) * (ncols - 1))
            row = int((top - lat) / (top - bottom) * (nrows - 1))

            if 0 <= row < nrows and 0 <= col < ncols:
                elevation = self.geotiff_data_array[row, col]
                return elevation if not np.isnan(elevation) else 0.0
            return 0.0
        except Exception as e:
            print(f"Error getting depth: {e}")
            return 0.0

    def _update_topography_visible_clim(self):
        """Stretch the land gray overlay across elevations in the current map window."""
        image = getattr(self, "topography_image_plot", None)
        data = getattr(self, "topography_data_array", None)
        extent = getattr(self, "topography_extent", None)
        if image is None or data is None or extent is None:
            return
        if not hasattr(self, "_visible_elevation_limits"):
            return
        vmin, vmax = self._visible_elevation_limits(data, extent)
        if vmin is not None and vmax is not None and vmin != vmax:
            image.set_clim(vmin=vmin, vmax=vmax)

    def _apply_visible_depth_range(self, xlim=None, ylim=None):
        """Stretch elevation colors across the depths in one map window.

        Returns True when the on-screen picture changed.
        """
        self._update_topography_visible_clim()
        image = getattr(self, "geotiff_image_plot", None)
        data = getattr(self, "geotiff_data_array", None)
        extent = getattr(self, "geotiff_extent", None)
        if image is None or data is None or extent is None:
            return False
        depth_modes_on = bool(self._active_kongsberg_depth_modes()) if hasattr(self, "_active_kongsberg_depth_modes") else False
        if not depth_modes_on and getattr(self, "geotiff_display_mode", None) not in ("elevation", "elevation_dyn"):
            return False
        if not hasattr(self, "_visible_elevation_limits"):
            return False
        vmin, vmax = self._visible_elevation_limits(data, extent, xlim=xlim, ylim=ylim)
        if vmin is None or vmax is None or vmin == vmax:
            return False
        changed = False
        norm = getattr(image, "norm", None)
        try:
            same_limits = (
                norm is not None
                and norm.vmin is not None
                and norm.vmax is not None
                and abs(float(norm.vmin) - float(vmin)) <= max(1e-3, abs(float(vmin)) * 1e-4)
                and abs(float(norm.vmax) - float(vmax)) <= max(1e-3, abs(float(vmax)) * 1e-4)
            )
        except (TypeError, ValueError):
            same_limits = False
        if not same_limits:
            image.set_clim(vmin=vmin, vmax=vmax)
            changed = True
        if self._rescale_bathy_hillshade_to_range(abs(float(vmax) - float(vmin))):
            changed = True
        colorbar = getattr(self, "elevation_colorbar", None)
        if changed and not depth_modes_on and colorbar is not None and hasattr(self, "_label_colorbar_to_data_range"):
            self._label_colorbar_to_data_range(colorbar, vmin, vmax)
        return changed

    def _recolor_bathy_for_shown_view(self, west, south, east, north):
        """Color the shaded relief from the depths in the view the map is showing."""
        if getattr(self, "_recoloring_shown_bathy", False):
            return
        if getattr(self, "geotiff_data_array", None) is None:
            return
        try:
            west = float(west)
            south = float(south)
            east = float(east)
            north = float(north)
        except (TypeError, ValueError):
            return
        if abs(east - west) >= 300 or abs(north - south) >= 150:
            return
        xlim = (min(west, east), max(west, east))
        ylim = (min(south, north), max(south, north))
        self._recoloring_shown_bathy = True
        self._setting_limits_programmatically = True
        try:
            ax = getattr(self, "ax", None)
            if ax is not None:
                ax.set_aspect("auto")
                ax.set_xlim(xlim)
                ax.set_ylim(ylim)
            self.current_xlim = xlim
            self.current_ylim = ylim
            self._last_user_xlim = xlim
            self._last_user_ylim = ylim
            changed = self._apply_visible_depth_range(xlim, ylim)
            if changed and hasattr(self, "_sync_maplibre_bathymetry"):
                self._sync_maplibre_bathymetry()
        finally:
            self._setting_limits_programmatically = False
            self._recoloring_shown_bathy = False

    def _rescale_bathy_hillshade_to_range(self, elevation_range):
        """Light the shaded relief from the depth range on screen, not the whole grid."""
        plot = getattr(self, "geotiff_hillshade_plot", None)
        data = getattr(self, "geotiff_data_array", None)
        if plot is None or data is None or not np.isfinite(elevation_range):
            return False
        if hasattr(self, "_use_true_scale_hillshade") and self._use_true_scale_hillshade(
            getattr(self, "geotiff_extent", None)
        ):
            # True-scale shading does not depend on the depth range on screen.
            self._bathy_hillshade_range = None
            return False
        previous = getattr(self, "_bathy_hillshade_range", None)
        if previous is not None and abs(previous - elevation_range) <= max(1e-3, abs(elevation_range) * 1e-4):
            return False
        self._bathy_hillshade_range = float(elevation_range)
        if getattr(self, "hillshade_vs_slope_viz_mode", "hillshade") != "hillshade":
            return False
        depth_modes_on = bool(self._active_kongsberg_depth_modes()) if hasattr(self, "_active_kongsberg_depth_modes") else False
        use_inverted = bool(depth_modes_on) or getattr(self, "geotiff_display_mode", None) in (
            "elevation_dyn", "hillshade_only", "slope",
        )
        if use_inverted and hasattr(self, "_interp_shaded_relief_dyn_vert_exag"):
            vert_exag = self._interp_shaded_relief_dyn_vert_exag(elevation_range)
        elif hasattr(self, "_interp_shaded_relief_vert_exag"):
            vert_exag = self._interp_shaded_relief_vert_exag(elevation_range)
        else:
            return False
        finite = np.isfinite(data)
        if not np.any(finite):
            return False
        filled = np.nan_to_num(data, nan=float(np.nanmin(data[finite])))
        hillshade = self._multidirectional_hillshade(filled, vert_exag, cache_source=data)
        plot.set_data(np.ma.masked_where(~finite, hillshade))
        return True

    def _on_draw_event_update_colormap(self, event=None):
        """Update elevation colormap to visible region when view changes."""
        self._apply_visible_depth_range()

    def _on_temp_line_motion(self, event):
        """Draw temporary line from start point to current mouse; show length, azimuth, time."""
        if not hasattr(self, '_temp_line') or not hasattr(self, '_temp_line_start'):
            return
        if event.inaxes != self.ax:
            return
        x0, y0 = self._temp_line_start[1], self._temp_line_start[0]
        x1, y1 = event.xdata, event.ydata
        if x1 is None or y1 is None:
            return
        self._temp_line.set_data([x0, x1], [y0, y1])
        try:
            geod = pyproj.Geod(ellps="WGS84")
            az12, az21, dist = geod.inv(x0, y0, x1, y1)
        except Exception:
            dist = np.sqrt((x1 - x0)**2 + (y1 - y0)**2) * 111320
            az12 = np.degrees(np.arctan2(x1 - x0, y1 - y0)) % 360
        speed_knots = None
        try:
            if hasattr(self, 'cal_survey_speed_entry') and self.cal_survey_speed_entry.isVisible():
                speed_knots = float(self.cal_survey_speed_entry.text())
            elif hasattr(self, 'survey_speed_entry'):
                speed_knots = float(self.survey_speed_entry.text())
        except Exception:
            speed_knots = None
        msg = f"Length: {dist:.1f} m, Azimuth: {az12:.1f}°"
        if speed_knots and speed_knots > 0:
            speed_m_per_s = speed_knots * 1852 / 3600.0
            time_sec = dist / speed_m_per_s
            if time_sec < 60:
                time_str = f"{time_sec:.1f} s"
            elif time_sec < 3600:
                time_str = f"{time_sec/60:.1f} min"
            else:
                time_str = f"{time_sec/3600:.2f} hr"
            msg += f", Time: {time_str}"
        self.canvas.draw_idle()
