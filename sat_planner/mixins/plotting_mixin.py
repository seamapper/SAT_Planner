"""
Survey plan plotting: generate plan, plot survey lines/GeoTIFF/contours, clear plot, colorbars.
"""
import copy
import logging
import math
import os
import textwrap
import threading
import time
import traceback
import weakref
import numpy as np
import matplotlib.image as mpimg
from PyQt6.QtCore import QObject, pyqtSignal
from matplotlib.cm import ScalarMappable
from matplotlib.colors import LightSource, ListedColormap, Normalize, to_hex, to_rgb
from matplotlib.offsetbox import AnnotationBbox, OffsetImage
from matplotlib.patches import FancyArrowPatch, Polygon
from matplotlib.text import Annotation
from matplotlib.ticker import FuncFormatter

from sat_planner.constants import (
    DEPTH_MODE_NONE_LABEL,
    GEOSPATIAL_LIBS_AVAILABLE,
    KONGSBERG_DEPTH_MODES,
    MAX_GRID_LONG_SIDE_PX,
    PLANNING_PLACEHOLDER_TEXT,
    REALISTIC_ELEVATION_MAX_M,
    REALISTIC_ELEVATION_MIN_M,
    WORKING_GRID_LONG_SIDE_PX,
    CRSError,
    kongsberg_depth_mode_indices,
    pyproj,
)
from sat_planner.shading import (
    ALTITUDE_RANGE,
    DEFAULT_HILLSHADE_METHOD,
    HILLSHADE_METHODS,
    LIGHT_ALTITUDE,
    LIGHT_AZIMUTH,
    TRUE_VERT_EXAG,
    VERT_EXAG_RANGE,
    true_scale_hillshade,
)
from sat_planner.utils_geo import decimal_degrees_to_ddm
from sat_planner.utils_ui import get_about_program_info


logger = logging.getLogger(__name__)


class _PictureRelay(QObject):
    """Carries a finished map picture from the build thread to the main thread."""

    done = pyqtSignal(object)


class PlottingMixin:
    """Mixin providing _generate_and_plot, _plot_survey_plan, _clear_plot, _remove_colorbar."""

    def _has_map_planning_content(self):
        """True when the map has bathymetry or any survey/plan geometry to display."""
        if self.geotiff_data_array is not None and self.geotiff_extent is not None:
            return True
        if (
            getattr(self, "show_topography_var", True)
            and getattr(self, "topography_data_array", None) is not None
            and getattr(self, "topography_extent", None) is not None
        ):
            return True
        if getattr(self, "survey_lines_data", None):
            return True
        if getattr(self, "cross_line_data", None):
            return True
        if getattr(self, "pitch_line_points", None) and len(self.pitch_line_points) == 2:
            return True
        if getattr(self, "roll_line_points", None) and len(self.roll_line_points) == 2:
            return True
        if getattr(self, "line_planning_points", None) and len(self.line_planning_points) >= 2:
            return True
        if getattr(self, "survey_center_points", None) and len(self.survey_center_points) >= 2:
            return True
        if len(getattr(self, "survey_mask_points", None) or []) >= 3:
            return True
        if getattr(self, "survey_mask_draw_mode", False) and len(getattr(self, "survey_mask_draft", None) or []) >= 1:
            return True
        if getattr(self, "backscatter_box_vertices", None) is not None:
            return True
        if getattr(self, "performance_test_lines_data", None) and len(self.performance_test_lines_data) == 4:
            return True
        if getattr(self, "adcp_circle1_center", None) is not None:
            return True
        if getattr(self, "adcp_circle2_center", None) is not None:
            return True
        return False

    def _dismiss_map_startup(self):
        """Hide the logo and about text for the rest of this session."""
        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "dismiss_startup"):
            return
        if getattr(view, "_startup_dismissed", False):
            return
        view.dismiss_startup()

    def _dismiss_map_startup_for_content(self):
        """Hide the startup splash once a grid or a survey plan is loaded."""
        view = getattr(self, "map_view", None)
        if view is not None and getattr(view, "_startup_dismissed", False):
            return
        if getattr(self, "geotiff_data_array", None) is not None:
            self._dismiss_map_startup()
            return
        if getattr(self, "topography_data_array", None) is not None:
            self._dismiss_map_startup()
            return
        if hasattr(self, "_workspace_has_survey_plan") and self._workspace_has_survey_plan():
            self._dismiss_map_startup()
            return
        if len(getattr(self, "survey_center_points", None) or []) >= 2:
            self._dismiss_map_startup()
            return
        if len(getattr(self, "survey_mask_points", None) or []) >= 3:
            self._dismiss_map_startup()
            return
        if getattr(self, "overview_stops", None):
            self._dismiss_map_startup()

    def _show_map_planning_placeholder(self):
        """Show About info + startup guidance on the main map when nothing is loaded yet."""
        if not hasattr(self, "figure"):
            return
        for ax in self.figure.axes[:]:
            self.figure.delaxes(ax)
        self.figure.clear()
        self.ax = self.figure.add_subplot(111)
        self.figure.subplots_adjust(left=0.085, right=0.99, top=0.95, bottom=0.08)
        self.ax.set_axis_off()

        try:
            import sat_planner.app_core as _app_core

            about = get_about_program_info(source_path=_app_core.__file__)
        except Exception:
            about = get_about_program_info()

        from matplotlib.offsetbox import TextArea, VPacker

        def _text_area(text, *, fontsize=9, fontweight="normal", color="#555555"):
            return TextArea(
                text,
                textprops={
                    "ha": "center",
                    "va": "center",
                    "fontsize": fontsize,
                    "fontweight": fontweight,
                    "color": color,
                    "multialignment": "center",
                },
            )

        children = [
            _text_area(about["title"], fontsize=14, fontweight="bold", color="#333333"),
            _text_area(f"Frozen On: {about['compile_date']}", fontsize=9, color="#888888"),
        ]

        logo_path = about["logo_path"]
        if os.path.exists(logo_path):
            try:
                img = mpimg.imread(logo_path)
                if img.ndim >= 2 and img.shape[1] > 0:
                    # Keep logo modest so surrounding About text never overlaps it.
                    fig_w_px = self.figure.get_figwidth() * self.figure.dpi
                    zoom = min(0.55, (fig_w_px * 0.20) / img.shape[1])
                    children.append(OffsetImage(img, zoom=zoom))
            except Exception:
                logger.debug("Error ignored", exc_info=True)

        children.extend(
            [
                _text_area(about["author"], fontsize=11, fontweight="bold", color="#333333"),
                _text_area(about["email"], fontsize=9, color="#555555"),
                _text_area(
                    "\n".join(textwrap.wrap(about["institution"], width=62)),
                    fontsize=9,
                    color="#555555",
                ),
                _text_area(
                    "\n".join(textwrap.wrap(about["grant"], width=72)),
                    fontsize=8,
                    color="#666666",
                ),
                _text_area(
                    "\n".join(textwrap.wrap(about["license"], width=62)),
                    fontsize=8,
                    color="#666666",
                ),
                _text_area(PLANNING_PLACEHOLDER_TEXT, fontsize=12, fontweight="bold", color="#666666"),
            ]
        )

        packer = VPacker(children=children, align="center", pad=0, sep=10)
        ab = AnnotationBbox(
            packer,
            (0.5, 0.5),
            frameon=False,
            xycoords="axes fraction",
            box_alignment=(0.5, 0.5),
        )
        self.ax.add_artist(ab)

        self.slope_colorbar = None
        self.elevation_colorbar = None
        self.geotiff_image_plot = None
        self.geotiff_hillshade_plot = None
        self.contour_plot = None
        self.basemap_image_plot = None
        self.slope_overlay_image_plot = None
        self.depth_overlay_image_plot = None
        self.backscatter_slope_areas_overlay_plot = None
        self.backscatter_raster_plot = None
        if hasattr(self, "canvas"):
            self.canvas.draw_idle()
        self._sync_maplibre_plan()

    @staticmethod
    def _css_color(color):
        # A per-point color array uses its first color. Names like "red" pass through.
        if not isinstance(color, str):
            try:
                arr = np.asarray(color, dtype=float)
                if arr.ndim >= 2:
                    color = arr.reshape(-1, arr.shape[-1])[0]
            except (TypeError, ValueError):
                pass
        try:
            return to_hex(color)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return "#1f4e79"

    @staticmethod
    def _line_style_drawn(style):
        return style not in (None, "None", "none", " ", "")

    @staticmethod
    def _line_style_dashed(style):
        if isinstance(style, tuple):
            return True
        return style in ("--", "dashed", ":", "dotted", "-.", "dashdot")

    def _plan_features_from_axes(self):
        """Line, marker, polygon, and label features currently drawn on the map axes."""
        ax = getattr(self, "ax", None)
        if ax is None:
            return []
        features = []
        for line in ax.get_lines():
            if not line.get_visible():
                continue
            xs = np.asarray(line.get_xdata(), dtype=float).ravel()
            ys = np.asarray(line.get_ydata(), dtype=float).ravel()
            count = min(xs.size, ys.size)
            coords = []
            for lon, lat in zip(xs[:count], ys[:count]):
                if np.isfinite(lon) and np.isfinite(lat):
                    coords.append([float(lon), float(lat)])
            if not coords:
                continue
            color = self._css_color(line.get_color())
            width = float(line.get_linewidth() or 2)
            style = line.get_linestyle()
            if len(coords) >= 2 and self._line_style_drawn(style):
                features.append({
                    "type": "Feature",
                    "properties": {
                        "color": color,
                        "width": max(1.0, width),
                        "dash": self._line_style_dashed(style),
                    },
                    "geometry": {"type": "LineString", "coordinates": coords},
                })
            marker = line.get_marker()
            if marker not in (None, "None", "none", "", " "):
                for coord in coords:
                    features.append({
                        "type": "Feature",
                        "properties": {"color": color, "marker": True},
                        "geometry": {"type": "Point", "coordinates": coord},
                    })
        for patch in ax.patches:
            if not isinstance(patch, Polygon) or not patch.get_visible():
                continue
            xy = np.asarray(patch.get_xy(), dtype=float)
            if xy.ndim != 2 or xy.shape[0] < 2 or xy.shape[1] < 2:
                continue
            coords = []
            for lon, lat in xy[:, :2]:
                if np.isfinite(lon) and np.isfinite(lat):
                    coords.append([float(lon), float(lat)])
            if len(coords) < 2:
                continue
            if coords[0] != coords[-1]:
                coords.append(coords[0])
            features.append({
                "type": "Feature",
                "properties": {
                    "color": self._css_color(patch.get_edgecolor()),
                    "width": max(1.0, float(patch.get_linewidth() or 2)),
                    "dash": self._line_style_dashed(patch.get_linestyle()),
                },
                "geometry": {"type": "LineString", "coordinates": coords},
            })
        for text in ax.texts:
            if not text.get_visible():
                continue
            label = (text.get_text() or "").strip()
            if not label:
                continue
            if isinstance(text, Annotation):
                lon, lat = text.xy
            elif text.get_transform() is ax.transData:
                lon, lat = text.get_position()
            else:
                continue
            try:
                lon = float(lon)
                lat = float(lat)
            except (TypeError, ValueError):
                continue
            if not (np.isfinite(lon) and np.isfinite(lat)):
                continue
            is_line_label = bool(getattr(text, "_sat_line_label_artist", False))
            if is_line_label:
                if not getattr(self, "show_line_labels_var", False):
                    continue
            elif not getattr(self, "show_point_labels_var", True):
                continue
            properties = {"label": label, "marker": False}
            rotation = getattr(text, "_label_rotation", None)
            if rotation is not None:
                properties["labelRotation"] = float(rotation)
            features.append({
                "type": "Feature",
                "properties": properties,
                "geometry": {"type": "Point", "coordinates": [lon, lat]},
            })
        features.extend(self._travel_arrow_features())
        for coll in getattr(ax, "collections", []):
            if not coll.get_visible() or not coll.get_picker():
                continue
            try:
                offsets = np.asarray(coll.get_offsets(), dtype=float)
            except (TypeError, ValueError):
                continue
            if offsets.ndim != 2 or offsets.shape[1] < 2:
                continue
            try:
                facecolors = coll.get_facecolor()
                color = self._css_color(facecolors[0]) if len(facecolors) else "#1f4e79"
            except Exception:
                color = "#1f4e79"
            for lon, lat in offsets[:, :2]:
                if not (np.isfinite(lon) and np.isfinite(lat)):
                    continue
                features.append({
                    "type": "Feature",
                    "properties": {"color": color, "marker": True, "pick": True},
                    "geometry": {"type": "Point", "coordinates": [float(lon), float(lat)]},
                })
        return features

    def _plan_view_bounds(self, features):
        """Bounds for the map. Prefer the axes window when it is a local view."""
        coords = []
        for feature in features:
            geometry = feature.get("geometry") or {}
            geom_coords = geometry.get("coordinates") or []
            if geometry.get("type") == "Point":
                coords.append(geom_coords)
            elif geometry.get("type") == "LineString":
                coords.extend(geom_coords)
        if not coords:
            return None
        lons = [c[0] for c in coords if len(c) >= 2 and np.isfinite(c[0]) and np.isfinite(c[1])]
        lats = [c[1] for c in coords if len(c) >= 2 and np.isfinite(c[0]) and np.isfinite(c[1])]
        if not lons:
            return None
        west, east = min(lons), max(lons)
        south, north = min(lats), max(lats)
        ax = self.ax
        if ax is not None:
            xlim = ax.get_xlim()
            ylim = ax.get_ylim()
            view_west, view_east = sorted((float(xlim[0]), float(xlim[1])))
            view_south, view_north = sorted((float(ylim[0]), float(ylim[1])))
            local_view = (view_east - view_west) < 300 and (view_north - view_south) < 150
            contains_plan = view_west <= west and view_east >= east and view_south <= south and view_north >= north
            if local_view and contains_plan and np.isfinite([view_west, view_east, view_south, view_north]).all():
                west, east, south, north = view_west, view_east, view_south, view_north
        pad_lon = max((east - west) * 0.08, 0.002)
        pad_lat = max((north - south) * 0.08, 0.002)
        return [west - pad_lon, south - pad_lat, east + pad_lon, north + pad_lat]

    def _fit_maplibre_to_axes(self):
        """Frame the visible map on the current axes window."""
        view = getattr(self, "map_view", None)
        ax = getattr(self, "ax", None)
        if view is None or ax is None or not hasattr(view, "fit_bounds"):
            return
        try:
            xlim = ax.get_xlim()
            ylim = ax.get_ylim()
            west, east = sorted((float(xlim[0]), float(xlim[1])))
            south, north = sorted((float(ylim[0]), float(ylim[1])))
        except (TypeError, ValueError):
            return
        if not np.isfinite([west, south, east, north]).all():
            return
        if east - west < 1e-8 or north - south < 1e-8:
            return
        self._programmatic_zoom = True
        view.fit_bounds(west, south, east, north)
        self._hold_programmatic_zoom()

    def _hold_programmatic_zoom(self):
        """Ignore map echoes briefly so a zoom button is not pulled back."""
        from PyQt6.QtCore import QTimer

        self._programmatic_zoom = True
        timer = getattr(self, "_programmatic_zoom_timer", None)
        if timer is None:
            timer = QTimer()
            timer.setSingleShot(True)
            timer.timeout.connect(lambda: setattr(self, "_programmatic_zoom", False))
            self._programmatic_zoom_timer = timer
        timer.start(800)

    def _fit_maplibre_to_limits(self, xlim, ylim):
        """Frame the visible map on a longitude window and a latitude window."""
        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "fit_bounds"):
            return
        try:
            west, east = sorted((float(xlim[0]), float(xlim[1])))
            south, north = sorted((float(ylim[0]), float(ylim[1])))
        except (TypeError, ValueError, IndexError):
            return
        if not self._is_geographic_box(west, south, east, north):
            return
        south = min(max(south, -90.0), 90.0)
        north = min(max(north, -90.0), 90.0)
        if north - south < 1e-8:
            return
        self._programmatic_zoom = True
        view.fit_bounds(west, south, east, north)
        self._hold_programmatic_zoom()

    def _sync_maplibre_plan(self, fit=True, terrain=None):
        """Copy the current matplotlib plan onto the visible MapLibre map.

        fit recenters the map on the plan. terrain replaces the depth image.
        A redraw that is keeping the user's zoom passes fit=False and terrain=True.
        """
        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "show_plan"):
            return
        if hasattr(self, "_dismiss_map_startup_for_content"):
            self._dismiss_map_startup_for_content()
        if getattr(self, "_overview_map_active", False):
            if hasattr(self, "_show_overview_on_map"):
                self._show_overview_on_map(fit=False)
            return
        try:
            if getattr(self, "_maplibre_hold_view", False):
                fit = False
            if terrain is None:
                terrain = bool(fit)
            # A settled pan replaces the depth image and leaves the survey lines alone.
            if not getattr(self, "_maplibre_terrain_only", False):
                features = self._plan_features_from_axes()
                bounds = self._plan_view_bounds(features) if features and fit else None
                view.show_plan({"type": "FeatureCollection", "features": features}, bounds)
            self._sync_maplibre_web_layers()
            if terrain:
                self._sync_maplibre_bathymetry()
            self._sync_map_legend_overlay()
        except Exception:
            traceback.print_exc()

    def _publish_drag_handles(self):
        """Show draggable waypoint handles on the map without redrawing the grid."""
        if hasattr(self, "_sync_maplibre_plan"):
            self._sync_maplibre_plan(fit=False, terrain=False)

    def _sync_maplibre_web_layers(self):
        """Push imagery and NOAA chart visibility onto the map tile layers."""
        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "set_web_layers"):
            return
        opacity = float(getattr(self, "noaa_charts_opacity", 50) or 0) / 100.0
        view.set_web_layers(
            bool(getattr(self, "show_imagery_basemap_var", True)),
            bool(getattr(self, "show_noaa_charts_var", False)),
            opacity,
        )

    def _sync_maplibre_bathymetry(self):
        """Send hillshade, depth modes, contours, and slope bands as one image.

        The grid picture is built on a background thread when the app is
        running, so the window keeps responding; a picture that is out of
        date by the time it is ready is dropped.
        """
        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "show_bathymetry"):
            return
        generation = getattr(self, "_picture_generation", 0) + 1
        self._picture_generation = generation
        self._picture_pending = None
        started = time.perf_counter()
        png, bounds = b"", None
        # Contours are drawn on the axes, so a close view keeps that screenshot.
        # The grid itself is colored from the elevation array so it stays sharp
        # even when the axes are still showing the whole world.
        if self._axes_frame_grid() and getattr(self, "contour_plot", None) is not None:
            png, bounds = self._terrain_png()
        if not png and self._picture_builds_in_background():
            snapshot = self._grid_picture_snapshot()
            if snapshot is not None:
                self._start_background_picture(generation, snapshot, started)
                return
        elif not png:
            png, bounds = self._grid_raster_png()
        if not png and self._axes_frame_grid():
            png, bounds = self._terrain_png()
        self._deliver_map_picture(generation, png, bounds, started)

    def _deliver_map_picture(self, generation, png, bounds, started):
        """Show a finished picture on the map, unless a newer one was asked for."""
        if generation != getattr(self, "_picture_generation", generation):
            return
        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "show_bathymetry"):
            return
        if not png or not bounds:
            view.show_bathymetry("", None, None, None, None)
            self._sync_map_colorbar_overlay()
            return
        west, south, east, north = bounds
        logger.debug(
            "Map picture built: %.2f MB in %.2f s (limit %s px)",
            len(png) / 1e6, time.perf_counter() - started, self._map_picture_limit(),
        )
        if hasattr(view, "show_bathymetry_png"):
            # Served from the map's local web server: no text encoding, and the
            # map downloads and decodes it like a tile.
            view.show_bathymetry_png(png, west, south, east, north)
        else:
            view.show_bathymetry(self._png_data_url(png), west, south, east, north)
        self._sync_map_colorbar_overlay()

    def _picture_builds_in_background(self):
        """True while the Qt app runs, unless _background_picture_builds says otherwise."""
        flag = getattr(self, "_background_picture_builds", None)
        if flag is not None:
            return bool(flag)
        from PyQt6.QtWidgets import QApplication

        return QApplication.instance() is not None

    def _start_background_picture(self, generation, snapshot, started):
        """Build this picture next. Only the newest waiting picture is kept."""
        self._picture_pending = (generation, snapshot, started)
        if not getattr(self, "_picture_busy", False):
            self._run_next_picture()

    def _run_next_picture(self):
        job = getattr(self, "_picture_pending", None)
        self._picture_pending = None
        if job is None:
            self._picture_busy = False
            return
        self._picture_busy = True
        relay = getattr(self, "_picture_relay", None)
        if relay is None:
            relay = _PictureRelay()
            relay.done.connect(self._on_background_picture)
            self._picture_relay = relay
        generation, snapshot, started = job

        def build():
            try:
                result = self._build_grid_picture(snapshot)
            except Exception:
                logger.exception("Map picture could not be built")
                result = (b"", None)
            relay.done.emit((generation, result, started))

        threading.Thread(target=build, name="sat-map-picture", daemon=True).start()

    def _on_background_picture(self, payload):
        """Main thread: show the finished picture if it is still the newest, then build the next."""
        generation, (png, bounds), started = payload
        self._picture_busy = False
        if generation == getattr(self, "_picture_generation", generation):
            try:
                if not png and self._axes_frame_grid():
                    png, bounds = self._terrain_png()
                self._deliver_map_picture(generation, png, bounds, started)
            except Exception:
                traceback.print_exc()
        self._run_next_picture()

    @staticmethod
    def _png_data_url(png):
        """PNG bytes as a data: URL."""
        import base64

        return "data:image/png;base64," + base64.b64encode(png).decode("ascii")

    def _on_map_colorbar_checkbox_changed(self, _state=None):
        """Show or hide the on-screen colorbar. Exports are unchanged."""
        checkbox = getattr(self, "show_map_colorbar_checkbox", None)
        self.show_map_colorbar_var = bool(checkbox.isChecked()) if checkbox is not None else False
        if hasattr(self, "_save_show_map_colorbar"):
            self._save_show_map_colorbar()
        self._sync_map_colorbar_overlay()

    def _on_show_bathymetry_checkbox_changed(self, _state=None):
        """Show or hide the planning bathymetry. The colorbar follows this layer."""
        checkbox = getattr(self, "show_bathymetry_checkbox", None)
        self.show_bathymetry_var = bool(checkbox.isChecked()) if checkbox is not None else True
        if hasattr(self, "_remember_active_layer_visibility"):
            self._remember_active_layer_visibility()
        self._plot_survey_plan(preserve_view_limits=True)

    def _on_show_topography_checkbox_changed(self, _state=None):
        """Show or hide a loaded topography grid."""
        checkbox = getattr(self, "show_topography_checkbox", None)
        self.show_topography_var = bool(checkbox.isChecked()) if checkbox is not None else True
        if hasattr(self, "_remember_active_layer_visibility"):
            self._remember_active_layer_visibility()
        if getattr(self, "topography_data_array", None) is None:
            return
        self._plot_survey_plan(preserve_view_limits=True)

    def _hillshade_method(self):
        """The hillshade method chosen in Map Options, or the default."""
        method = getattr(self, "hillshade_method", DEFAULT_HILLSHADE_METHOD)
        if method not in {key for key, _label in HILLSHADE_METHODS}:
            return DEFAULT_HILLSHADE_METHOD
        return method

    def _on_hillshade_method_changed(self, _index=None):
        """Switch hillshade method and redraw."""
        combo = getattr(self, "hillshade_method_combo", None)
        if combo is not None and combo.currentData():
            self.hillshade_method = combo.currentData()
        if hasattr(self, "_save_hillshade_method"):
            self._save_hillshade_method()
        self._bathy_hillshade_range = None
        self._sync_hillshade_light_controls()
        self._redraw_hillshade()

    def _redraw_hillshade(self):
        """Redraw the map with the current hillshade settings, keeping the view."""
        if (
            getattr(self, "geotiff_data_array", None) is None
            and getattr(self, "topography_data_array", None) is None
        ):
            return
        self._plot_survey_plan(preserve_view_limits=True)

    def _sync_hillshade_light_controls(self):
        """The V.E., azimuth and elevation boxes do not apply to Classic."""
        enabled = self._hillshade_method() != "classic"
        for name in ("hillshade_vert_exag_spin", "hillshade_azimuth_spin", "hillshade_altitude_spin"):
            widget = getattr(self, name, None)
            if widget is not None:
                widget.setEnabled(enabled)

    def _on_hillshade_light_changed(self, _value=None):
        """Read the V.E., azimuth and elevation boxes, save them and redraw shortly."""
        for attr, spin in (
            ("hillshade_vert_exag", "hillshade_vert_exag_spin"),
            ("hillshade_azimuth", "hillshade_azimuth_spin"),
            ("hillshade_altitude", "hillshade_altitude_spin"),
        ):
            widget = getattr(self, spin, None)
            if widget is not None:
                setattr(self, attr, float(widget.value()))
        if hasattr(self, "_save_hillshade_light"):
            self._save_hillshade_light()
        timer = getattr(self, "_hillshade_light_timer", None)
        if timer is None:
            from PyQt6.QtCore import QTimer

            timer = QTimer()
            timer.setSingleShot(True)
            timer.timeout.connect(self._redraw_hillshade)
            self._hillshade_light_timer = timer
        timer.start(300)

    def _on_map_legend_checkbox_changed(self, _state=None):
        """Show or hide the on-screen legend. Exports always keep one."""
        checkbox = getattr(self, "show_map_legend_checkbox", None)
        self.show_map_legend_var = bool(checkbox.isChecked()) if checkbox is not None else False
        if hasattr(self, "_save_show_map_legend"):
            self._save_show_map_legend()
        if getattr(self, "_overview_map_active", False) and hasattr(self, "_sync_overview_legend"):
            self._sync_overview_legend()
            return
        self._sync_map_legend_overlay()

    def _on_point_labels_checkbox_changed(self, _state=None):
        """Show or hide waypoint and endpoint names on the map."""
        checkbox = getattr(self, "show_point_labels_checkbox", None)
        self.show_point_labels_var = bool(checkbox.isChecked()) if checkbox is not None else True
        if hasattr(self, "_save_show_point_labels"):
            self._save_show_point_labels()
        self._apply_point_label_visibility()
        self._sync_maplibre_plan(fit=False, terrain=False)
        canvas = getattr(self, "canvas", None)
        if canvas is not None:
            canvas.draw_idle()

    def _on_line_labels_checkbox_changed(self, _state=None):
        """Show or hide names drawn along each survey line."""
        checkbox = getattr(self, "show_line_labels_checkbox", None)
        self.show_line_labels_var = bool(checkbox.isChecked()) if checkbox is not None else False
        if hasattr(self, "_save_show_line_labels"):
            self._save_show_line_labels()
        self._refresh_line_label_artists()
        self._sync_maplibre_plan(fit=False, terrain=False)
        canvas = getattr(self, "canvas", None)
        if canvas is not None:
            canvas.draw_idle()

    def _tag_line_label(self, plotted, label):
        """Remember the name to draw along a survey line."""
        artist = plotted[0] if isinstance(plotted, (list, tuple)) else plotted
        if artist is not None and label:
            artist._sat_line_label = label
        return artist

    def _line_label_placement(self, coords):
        """Midpoint of a line and the screen angle of the segment that contains it."""
        from sat_planner.maplibre.assignment_preview import _label_rotation_deg, _mercator_y

        if len(coords) < 2:
            return None
        lengths = []
        total = 0.0
        for (lon1, lat1), (lon2, lat2) in zip(coords, coords[1:]):
            dx = float(lon2) - float(lon1)
            dy = _mercator_y(lat2) - _mercator_y(lat1)
            length = math.hypot(dx, dy)
            lengths.append(length)
            total += length
        if total < 1e-12:
            return None
        target = total / 2.0
        walked = 0.0
        for index, length in enumerate(lengths):
            lon1, lat1 = coords[index]
            lon2, lat2 = coords[index + 1]
            if walked + length < target and index < len(lengths) - 1:
                walked += length
                continue
            span = length if length > 1e-12 else 1.0
            fraction = min(max((target - walked) / span, 0.0), 1.0)
            lon = float(lon1) + (float(lon2) - float(lon1)) * fraction
            lat = float(lat1) + (float(lat2) - float(lat1)) * fraction
            return lon, lat, _label_rotation_deg(lon1, lat1, lon2, lat2)
        return None

    def _apply_point_label_visibility(self):
        """Match waypoint text on the hidden map to the Point Label checkbox."""
        ax = getattr(self, "ax", None)
        if ax is None:
            return
        visible = bool(getattr(self, "show_point_labels_var", True))
        for text in ax.texts:
            if getattr(text, "_sat_line_label_artist", False):
                continue
            text.set_visible(visible)

    def _refresh_line_label_artists(self):
        """Draw or remove the names that follow each survey line."""
        ax = getattr(self, "ax", None)
        if ax is None:
            return
        for text in list(ax.texts):
            if not getattr(text, "_sat_line_label_artist", False):
                continue
            try:
                text.remove()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
        if not getattr(self, "show_line_labels_var", False):
            return
        for line in ax.get_lines():
            label = getattr(line, "_sat_line_label", None)
            if not label or not line.get_visible():
                continue
            xs = np.asarray(line.get_xdata(), dtype=float).ravel()
            ys = np.asarray(line.get_ydata(), dtype=float).ravel()
            count = min(xs.size, ys.size)
            coords = []
            for lon, lat in zip(xs[:count], ys[:count]):
                if np.isfinite(lon) and np.isfinite(lat):
                    coords.append([float(lon), float(lat)])
            placement = self._line_label_placement(coords)
            if placement is None:
                continue
            lon, lat, angle = placement
            text = ax.text(
                lon,
                lat,
                label,
                fontsize=8,
                ha="center",
                va="center",
                rotation=-angle,
                color=self._css_color(line.get_color()),
                weight="bold",
                bbox=dict(boxstyle="round,pad=0.15", facecolor="white", alpha=0.8, edgecolor="none"),
                zorder=60,
                clip_on=True,
            )
            text._sat_line_label_artist = True
            text._label_rotation = angle

    def _legend_entries(self):
        ax = getattr(self, "ax", None)
        if ax is None:
            return [], []
        handles, labels = ax.get_legend_handles_labels()
        kept_handles = []
        kept_labels = []
        for handle, label in zip(handles, labels):
            text = (label or "").strip()
            if not text or text.startswith("_"):
                continue
            kept_handles.append(handle)
            kept_labels.append(text)
        return kept_handles, kept_labels

    def _render_legend_png(self, handles=None, labels=None):
        """Draw a line legend to PNG bytes. Defaults to the survey-line labels."""
        import io

        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure

        if handles is None or labels is None:
            handles, labels = self._legend_entries()
        if not handles:
            return None
        try:
            figure = Figure(figsize=(2.4, 0.28 * len(labels) + 0.2), dpi=130)
            FigureCanvasAgg(figure)
            axes = figure.add_axes([0, 0, 1, 1])
            axes.axis("off")
            legend = axes.legend(
                handles,
                labels,
                loc="upper left",
                frameon=True,
                fontsize=9,
                borderpad=0.2,
                labelspacing=0.15,
                handlelength=1.5,
                handletextpad=0.35,
                borderaxespad=0,
            )
            figure.canvas.draw()
            bbox = legend.get_window_extent().transformed(figure.dpi_scale_trans.inverted())
            buffer = io.BytesIO()
            figure.savefig(
                buffer,
                format="png",
                dpi=130,
                bbox_inches=bbox.expanded(1.01, 1.04),
                transparent=True,
                pad_inches=0,
            )
            return buffer.getvalue()
        except Exception:
            traceback.print_exc()
            return None

    def _sync_map_legend_overlay(self):
        """Put the legend on the visible map when the Map Options toggle is on."""
        import base64

        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "set_legend"):
            return
        png = self._render_legend_png()
        self._map_legend_png_bytes = png
        if not png:
            view.set_legend("", False)
            return
        url = "data:image/png;base64," + base64.b64encode(png).decode("ascii")
        view.set_legend(url, bool(getattr(self, "show_map_legend_var", False)))

    def _active_map_colorbar(self):
        for name in ("elevation_colorbar", "slope_colorbar"):
            colorbar = getattr(self, name, None)
            if colorbar is not None and getattr(colorbar, "ax", None) is not None:
                return colorbar
        return None

    def _colorbar_export_style(self, colorbar):
        """Label, ticks, and direction copied from the scale on the map."""
        try:
            label = colorbar.ax.get_ylabel() or colorbar.ax.get_xlabel() or ""
        except Exception:
            label = ""
        try:
            ticks = [float(tick) for tick in colorbar.get_ticks()]
        except Exception:
            ticks = []
        ticklabels = []
        try:
            ticklabels = [tick.get_text() for tick in colorbar.ax.get_yticklabels()]
            if not any(str(text).strip() for text in ticklabels):
                ticklabels = [tick.get_text() for tick in colorbar.ax.get_xticklabels()]
        except Exception:
            ticklabels = []
        try:
            inverted = bool(colorbar.ax.yaxis_inverted())
        except Exception:
            inverted = False
        return label, ticks, ticklabels, inverted

    def _render_colorbar_png(self, orientation="vertical", *, half_thickness=False):
        """Draw the current depth or slope scale to PNG bytes."""
        import io

        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure

        colorbar = self._active_map_colorbar()
        if colorbar is None:
            return None
        label, ticks, ticklabels, inverted = self._colorbar_export_style(colorbar)
        horizontal = orientation == "horizontal"
        try:
            source = colorbar.mappable
            norm = source.norm
            if type(norm) is Normalize:
                norm = Normalize(vmin=norm.vmin, vmax=norm.vmax)
            mappable = ScalarMappable(norm=norm, cmap=source.cmap)
            mappable.set_array([])
            if horizontal:
                figure = Figure(figsize=(6.6, 1.45), dpi=130)
                FigureCanvasAgg(figure)
                bar_height = 0.11 if half_thickness else 0.22
                axes = figure.add_axes([0.05, 0.42, 0.90, bar_height])
                drawn = figure.colorbar(mappable, cax=axes, orientation="horizontal")
            else:
                figure = Figure(figsize=(1.45, 4.6), dpi=130)
                FigureCanvasAgg(figure)
                bar_width = 0.14 if half_thickness else 0.28
                axes = figure.add_axes([0.08, 0.03, bar_width, 0.94])
                drawn = figure.colorbar(mappable, cax=axes)
            if label:
                drawn.set_label(label, fontsize=9)
            if (
                ticks
                and ticklabels
                and len(ticks) == len(ticklabels)
                and any(str(text).strip() for text in ticklabels)
            ):
                low = float(min(norm.vmin, norm.vmax))
                high = float(max(norm.vmin, norm.vmax))
                kept = [
                    (tick, text)
                    for tick, text in zip(ticks, ticklabels)
                    if low - 1e-6 <= float(tick) <= high + 1e-6
                ]
                if kept:
                    drawn.set_ticks([tick for tick, _text in kept])
                    drawn.set_ticklabels([text for _tick, text in kept])
            self._lock_colorbar_to_range(drawn, norm.vmin, norm.vmax)
            if inverted and not horizontal:
                drawn.ax.invert_yaxis()
            drawn.ax.tick_params(labelsize=8)
            buffer = io.BytesIO()
            figure.savefig(buffer, format="png", facecolor="white", bbox_inches="tight", pad_inches=0.02)
            return buffer.getvalue()
        except Exception:
            traceback.print_exc()
            return None

    def _preferred_export_colorbar_orientation(self):
        """Right or underneath, whichever leaves the larger map on the page."""
        ax = getattr(self, "ax", None)
        if ax is None or self._active_map_colorbar() is None:
            return "vertical"
        try:
            x0, x1 = ax.get_xlim()
            y0, y1 = ax.get_ylim()
            lon_span = abs(float(x1) - float(x0))
            lat_span = abs(float(y1) - float(y0))
        except (TypeError, ValueError):
            return "vertical"
        if lon_span < 1e-9 or lat_span < 1e-9:
            return "vertical"
        ratio = lon_span / (lat_span * self._geographic_export_aspect())
        fig_w, fig_h = self.figure.get_size_inches()
        params = self.figure.subplotpars
        inner_w = max(1.0, (params.right - params.left) * float(fig_w))
        inner_h = max(1.0, (params.top - params.bottom) * float(fig_h))
        # fraction plus the pad that keeps the scale off the longitude labels.
        vertical_strip = min(0.18 * inner_w, inner_w * 0.38)
        horizontal_strip = min(0.20 * inner_h, inner_h * 0.32)
        area_right = self._fitted_export_map_area(inner_w - vertical_strip, inner_h, ratio)
        area_bottom = self._fitted_export_map_area(inner_w, inner_h - horizontal_strip, ratio)
        if area_bottom > area_right:
            return "horizontal"
        return "vertical"

    @staticmethod
    def _fitted_export_map_area(avail_w, avail_h, ratio):
        """Area of a map with width/height ``ratio`` fitted into a rectangle."""
        if avail_w <= 0.4 or avail_h <= 0.4 or ratio <= 0:
            return 0.0
        if avail_w / avail_h > ratio:
            height = avail_h
            width = height * ratio
        else:
            width = avail_w
            height = width / ratio
        return width * height

    def _keep_export_colorbar_clear_of_xlabels(self):
        """Move the export scale off the longitude labels without changing its thickness."""
        ax = getattr(self, "ax", None)
        colorbar = self._active_map_colorbar()
        figure = getattr(self, "figure", None)
        if ax is None or colorbar is None or getattr(colorbar, "ax", None) is None or figure is None:
            return
        canvas = getattr(figure, "canvas", None)
        if canvas is None:
            return
        try:
            canvas.draw()
            renderer = canvas.get_renderer()
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return

        def _figure_bbox(artist):
            try:
                if not artist.get_visible():
                    return None
                bbox = artist.get_window_extent(renderer).transformed(figure.transFigure.inverted())
            except Exception:
                logger.debug("Error ignored", exc_info=True)
                return None
            if bbox.width <= 0 or bbox.height <= 0:
                return None
            return bbox

        map_box = ax.get_position()
        color_axes = colorbar.ax
        color_box = color_axes.get_position()
        gap = 0.012
        page_edge = 0.985
        labels = list(ax.get_xticklabels()) + [ax.xaxis.label]
        decorations = (
            list(color_axes.get_xticklabels())
            + list(color_axes.get_yticklabels())
            + [color_axes.xaxis.label, color_axes.yaxis.label]
        )
        overhang = 0.02
        for artist in decorations:
            bbox = _figure_bbox(artist)
            if bbox is not None:
                overhang = max(overhang, bbox.x1 - color_box.x1)
        if getattr(colorbar, "orientation", "vertical") == "horizontal":
            label_bottom = map_box.y0
            for artist in labels:
                bbox = _figure_bbox(artist)
                if bbox is not None:
                    label_bottom = min(label_bottom, bbox.y0)
            top = min(color_box.y1, label_bottom - gap)
            bottom = top - color_box.height
            if bottom < 0.02:
                bottom = 0.02
                top = bottom + color_box.height
            width = color_box.width
            if color_box.x1 + overhang > page_edge:
                width = max(0.05, page_edge - overhang - color_box.x0)
            color_axes.set_box_aspect(None)
            color_axes.set_position([color_box.x0, bottom, width, color_box.height])
            return
        bottom = max(color_box.y0, map_box.y0)
        top = min(color_box.y1, map_box.y1)
        height = top - bottom
        if height < 0.05:
            return
        label_right = map_box.x1
        for artist in labels:
            bbox = _figure_bbox(artist)
            if bbox is not None:
                label_right = max(label_right, bbox.x1)
        left = max(color_box.x0, label_right + gap)
        if left + color_box.width + overhang > page_edge:
            left = page_edge - color_box.width - overhang
        left = max(left, map_box.x1 + 0.004)
        color_axes.set_box_aspect(None)
        color_axes.set_position([left, bottom, color_box.width, height])

    def _relocate_export_colorbar(self, orientation):
        """Move the map scale to the right or the bottom for one export."""
        colorbar = self._active_map_colorbar()
        parent = getattr(self, "ax", None)
        if colorbar is None or parent is None:
            return False
        attr = "elevation_colorbar" if getattr(self, "elevation_colorbar", None) is colorbar else "slope_colorbar"
        label, ticks, ticklabels, inverted = self._colorbar_export_style(colorbar)
        mappable = colorbar.mappable
        try:
            original = parent.get_position(original=True)
        except Exception:
            original = parent.get_position()
        try:
            colorbar.remove()
        except Exception:
            traceback.print_exc()
            return False
        try:
            parent._set_position(original)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
        setattr(self, attr, None)
        horizontal = orientation == "horizontal"
        # Wide enough for the degree-minute labels. The bar thickness stays aspect=40.
        pad = 0.10 if horizontal else 0.08
        try:
            new = self.figure.colorbar(
                mappable,
                ax=parent,
                orientation="horizontal" if horizontal else "vertical",
                location="bottom" if horizontal else "right",
                label=label,
                pad=pad,
                fraction=0.1,
                shrink=1.0,
                aspect=40,
            )
            if (
                ticks
                and ticklabels
                and len(ticks) == len(ticklabels)
                and any(str(text).strip() for text in ticklabels)
            ):
                new.set_ticks(ticks)
                new.set_ticklabels(ticklabels)
            if inverted and not horizontal:
                new.ax.invert_yaxis()
            self._lock_colorbar_to_range(new, mappable.norm.vmin, mappable.norm.vmax)
            new.ax.tick_params(labelsize=8)
            setattr(self, attr, new)
            return True
        except Exception:
            traceback.print_exc()
            try:
                restored = self.figure.colorbar(
                    mappable,
                    ax=parent,
                    orientation="vertical",
                    location="right",
                    label=label,
                    pad=0.02,
                    fraction=0.1,
                    shrink=1.0,
                    aspect=40,
                )
                setattr(self, attr, restored)
            except Exception:
                traceback.print_exc()
            return False

    def _sync_map_colorbar_overlay(self):
        """Put the colorbar on the visible map when the Map Options toggle is on."""
        import base64

        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "set_colorbar"):
            return
        png = self._render_colorbar_png()
        self._map_colorbar_png_bytes = png
        if not png:
            view.set_colorbar("", False)
            return
        url = "data:image/png;base64," + base64.b64encode(png).decode("ascii")
        view.set_colorbar(url, self._map_colorbar_visible())

    def _map_colorbar_visible(self):
        """The depth scale is shown only while bathymetry and the colorbar are both on."""
        return bool(getattr(self, "show_map_colorbar_var", False)) and bool(
            getattr(self, "show_bathymetry_var", True)
        )

    def _axes_frame_grid(self):
        """True when the axes window is a close view of the loaded grid."""
        extent = getattr(self, "geotiff_extent", None)
        ax = getattr(self, "ax", None)
        if extent is None or ax is None:
            return False
        try:
            west, east = sorted((float(extent[0]), float(extent[1])))
            south, north = sorted((float(extent[2]), float(extent[3])))
            xlim = ax.get_xlim()
            ylim = ax.get_ylim()
            view_west, view_east = sorted((float(xlim[0]), float(xlim[1])))
            view_south, view_north = sorted((float(ylim[0]), float(ylim[1])))
        except (TypeError, ValueError):
            return False
        grid_w = east - west
        grid_h = north - south
        if grid_w <= 0 or grid_h <= 0:
            return False
        covers = view_west <= east and view_east >= west and view_south <= north and view_north >= south
        close = (view_east - view_west) <= grid_w * 4 and (view_north - view_south) <= grid_h * 4
        return covers and close

    def _fit_maplibre_to_extent(self, extent):
        """Frame the visible map on a grid extent, in longitude and latitude."""
        view = getattr(self, "map_view", None)
        if view is None or extent is None or not hasattr(view, "fit_bounds"):
            self._fit_maplibre_to_axes()
            return
        try:
            west, east = sorted((float(extent[0]), float(extent[1])))
            south, north = sorted((float(extent[2]), float(extent[3])))
        except (TypeError, ValueError):
            self._fit_maplibre_to_axes()
            return
        if not self._is_geographic_box(west, south, east, north):
            self._fit_maplibre_to_axes()
            return
        pad_lon = max((east - west) * 0.06, 0.002)
        pad_lat = max((north - south) * 0.06, 0.002)
        view.fit_bounds(west - pad_lon, south - pad_lat, east + pad_lon, north + pad_lat)
        self._programmatic_zoom = True
        self._hold_programmatic_zoom()

    @staticmethod
    def _is_geographic_box(west, south, east, north):
        return (
            np.isfinite([west, south, east, north]).all()
            and east > west
            and north > south
            and -360.0 <= west <= 360.0
            and -360.0 <= east <= 360.0
            and -90.5 <= south <= 90.5
            and -90.5 <= north <= 90.5
        )

    _GRID_PICTURE_LAYERS = (
        "topography_hillshade_plot",
        "topography_image_plot",
        "geotiff_hillshade_plot",
        "geotiff_image_plot",
        "depth_mode_image_plot",
        "slope_overlay_image_plot",
        "depth_overlay_image_plot",
        "backscatter_slope_areas_overlay_plot",
        "backscatter_raster_plot",
    )

    def _grid_raster_png(self):
        """Color the loaded elevation grid itself into one PNG at its own extent.

        Returns (png bytes, (west, south, east, north)), or (b"", None).
        """
        snapshot = self._grid_picture_snapshot()
        if snapshot is None:
            return b"", None
        return self._build_grid_picture(snapshot)

    def _grid_picture_snapshot(self):
        """Main thread: what the grid picture needs, read from the map layers.

        The layer grids are only ever replaced, never changed in place, so the
        build thread can use them while the main thread carries on. Color
        scales are copied so a later change does not reach a build under way.
        """
        layers = []
        for name in self._GRID_PICTURE_LAYERS:
            image = getattr(self, name, None)
            if image is None:
                continue
            parts = self._image_parts(image)
            if parts is None:
                continue
            try:
                left, right, bottom, top = (float(v) for v in image.get_extent())
            except (TypeError, ValueError):
                continue
            layers.append((parts, (left, right, bottom, top)))
        if not layers:
            return None
        target = layers[0][1]
        bathy = getattr(self, "geotiff_extent", None)
        if bathy is not None:
            try:
                target = (float(bathy[0]), float(bathy[1]), float(bathy[2]), float(bathy[3]))
            except (TypeError, ValueError):
                target = layers[0][1]
        return {"layers": layers, "target": target, "limit": self._map_picture_limit()}

    @classmethod
    def _build_grid_picture(cls, snapshot):
        """Any thread: color, combine and save the snapshot's layers as one PNG.

        Returns (png bytes, (west, south, east, north)), or (b"", None).
        """
        import io

        from PIL import Image

        layers = []
        for parts, extent in snapshot["layers"]:
            rgba = cls._rgba_from_parts(*parts)
            if rgba is not None:
                layers.append((rgba, extent))
        if not layers:
            return b"", None
        target = snapshot["target"]
        # Land and depths are reduced separately, so their pictures can differ by
        # a pixel. Resample every layer onto one canvas instead of dropping a mismatch.
        src_h = max(rgba.shape[0] for rgba, _extent in layers)
        src_w = max(rgba.shape[1] for rgba, _extent in layers)
        dst_h, dst_w = cls._display_raster_shape(src_h, src_w, snapshot["limit"])
        base = None
        for rgba, extent in layers:
            placed = cls._resample_rgba_onto(rgba, extent, target, (dst_h, dst_w))
            if placed is None or not np.any(placed[..., 3] > 0):
                continue
            base = placed if base is None else cls._composite_rgba(base, placed)
        if base is None or not np.any(base[..., 3] > 0):
            return b"", None
        west, east = sorted((target[0], target[1]))
        south, north = sorted((target[2], target[3]))
        if not cls._is_geographic_box(west, south, east, north):
            return b"", None
        picture = Image.fromarray((np.clip(base, 0.0, 1.0) * 255).astype(np.uint8), mode="RGBA")
        buffer = io.BytesIO()
        # Light compression: the picture stays on this computer, and saving is
        # several times faster than the default level.
        picture.save(buffer, format="PNG", compress_level=1)
        return buffer.getvalue(), (west, south, east, north)

    def _map_picture_limit(self):
        """Longest side of the map picture: the map's size in screen pixels."""
        budget = getattr(self, "_grid_long_side_budget", None)
        if budget is None:
            return WORKING_GRID_LONG_SIDE_PX
        return budget()

    def _contour_picture_px(self):
        """Longest side of the contour picture: the map's screen pixels, or 900 for low res."""
        if not getattr(self, "high_res_screenshot_var", True):
            return 900
        screen = getattr(self, "_map_screen_long_px", None)
        screen_px = screen() if screen is not None else None
        if not screen_px:
            return 2700
        return int(min(MAX_GRID_LONG_SIDE_PX, max(900, round(screen_px))))

    @staticmethod
    def _display_raster_shape(height, width, limit=WORKING_GRID_LONG_SIDE_PX):
        """Fit a grid picture to the map without exceeding ``limit`` pixels on a side."""
        height = max(1, int(height))
        width = max(1, int(width))
        scale = min(1.0, float(limit) / float(max(height, width)))
        return max(1, int(round(height * scale))), max(1, int(round(width * scale)))

    @staticmethod
    def _resample_rgba_onto(rgba, src_extent, dst_extent, dst_shape):
        """Bilinear-place one RGBA grid onto a canvas that uses ``dst_extent``.

        ``src_extent`` and ``dst_extent`` are (left, right, bottom, top). Row 0 is north.
        """
        from PIL import Image

        dst_h, dst_w = dst_shape
        if dst_h < 1 or dst_w < 1 or rgba is None or rgba.ndim != 3 or rgba.shape[-1] != 4:
            return None
        s_left, s_right, s_bottom, s_top = (float(v) for v in src_extent)
        d_left, d_right, d_bottom, d_top = (float(v) for v in dst_extent)
        if min(s_right - s_left, s_top - s_bottom, d_right - d_left, d_top - d_bottom) <= 0:
            return None
        src_h, src_w = rgba.shape[:2]
        if (src_h, src_w) == (dst_h, dst_w) and np.allclose(
            (s_left, s_right, s_bottom, s_top), (d_left, d_right, d_bottom, d_top),
            rtol=0.0, atol=1e-9 * max(abs(d_right - d_left), abs(d_top - d_bottom)),
        ):
            # Already the canvas size and place: nothing to resample.
            return np.clip(rgba, 0.0, 1.0).astype(np.float32, copy=False)
        x0 = (s_left - d_left) / (d_right - d_left) * dst_w
        x1 = (s_right - d_left) / (d_right - d_left) * dst_w
        y0 = (d_top - s_top) / (d_top - d_bottom) * dst_h
        y1 = (d_top - s_bottom) / (d_top - d_bottom) * dst_h
        ox0, ox1 = max(0.0, min(x0, x1)), min(float(dst_w), max(x0, x1))
        oy0, oy1 = max(0.0, min(y0, y1)), min(float(dst_h), max(y0, y1))
        if ox1 - ox0 < 0.5 or oy1 - oy0 < 0.5 or x1 == x0 or y1 == y0:
            return None
        sc0 = (ox0 - x0) / (x1 - x0) * src_w
        sc1 = (ox1 - x0) / (x1 - x0) * src_w
        sr0 = (oy0 - y0) / (y1 - y0) * src_h
        sr1 = (oy1 - y0) / (y1 - y0) * src_h
        ic0 = max(0, int(np.floor(min(sc0, sc1))))
        ic1 = min(src_w, int(np.ceil(max(sc0, sc1))))
        ir0 = max(0, int(np.floor(min(sr0, sr1))))
        ir1 = min(src_h, int(np.ceil(max(sr0, sr1))))
        if ic1 <= ic0 or ir1 <= ir0:
            return None
        crop = np.clip(rgba[ir0:ir1, ic0:ic1], 0.0, 1.0)
        paste_c = min(max(int(round(ox0)), 0), dst_w - 1)
        paste_r = min(max(int(round(oy0)), 0), dst_h - 1)
        out_w = min(max(1, int(round(ox1 - ox0))), dst_w - paste_c)
        out_h = min(max(1, int(round(oy1 - oy0))), dst_h - paste_r)
        picture = Image.fromarray((crop * 255.0).astype(np.uint8), mode="RGBA")
        picture = picture.resize((out_w, out_h), Image.Resampling.BILINEAR)
        resized = np.asarray(picture).astype(np.float32) / 255.0
        canvas = np.zeros((dst_h, dst_w, 4), dtype=np.float32)
        canvas[paste_r:paste_r + out_h, paste_c:paste_c + out_w] = resized
        return canvas

    @classmethod
    def _axes_image_rgba(cls, image):
        """RGBA copy of one matplotlib image, with empty cells transparent."""
        parts = cls._image_parts(image)
        if parts is None:
            return None
        return cls._rgba_from_parts(*parts)

    @staticmethod
    def _image_parts(image):
        """(data, cmap, norm, alpha) of a matplotlib image, with the norm copied."""
        data = image.get_array()
        if data is None:
            return None
        norm = image.norm
        try:
            norm = copy.copy(norm)
            # A copied norm still tells the original image when it changes.
            # Give it its own callbacks, so the build thread never reaches the map.
            if hasattr(norm, "callbacks"):
                from matplotlib import cbook

                norm.callbacks = cbook.CallbackRegistry(signals=["changed"])
        except Exception:
            logger.debug("Error ignored", exc_info=True)
        return data, image.cmap, norm, image.get_alpha()

    @staticmethod
    def _rgba_from_parts(data, cmap, norm, alpha):
        """RGBA (0-1, float32) for image parts, with empty cells transparent."""
        arr = np.ma.asarray(data)
        if arr.size == 0:
            return None
        if arr.ndim == 3 and arr.shape[-1] in (3, 4):
            rgba = np.array(arr, dtype=np.float32)
            if rgba.shape[-1] == 3:
                rgba = np.dstack([rgba, np.ones(rgba.shape[:2], dtype=np.float32)])
            if np.nanmax(rgba) > 1.5:
                rgba = rgba / 255.0
            if np.ma.is_masked(arr):
                mask = np.ma.getmaskarray(arr)
                rgba[mask[..., 0], 3] = 0.0
        else:
            sample = np.array(np.ma.filled(arr.astype(float), np.nan), dtype=float)
            rgba = np.asarray(cmap(norm(sample)), dtype=np.float32)
            missing = ~np.isfinite(sample)
            if np.ma.is_masked(arr):
                missing = missing | np.ma.getmaskarray(arr)
            rgba[missing, 3] = 0.0
        if isinstance(alpha, (int, float)):
            rgba[..., 3] *= np.float32(alpha)
        return np.clip(rgba, 0.0, 1.0, out=rgba)

    @staticmethod
    def _composite_rgba(base, src):
        """Lay src over base (both RGBA, 0-1), in 32-bit floats for speed."""
        src = np.asarray(src, dtype=np.float32)
        base = np.asarray(base, dtype=np.float32)
        src_a = src[..., 3:4]
        under = base[..., 3:4] * (np.float32(1.0) - src_a)
        out_a = src_a + under
        out_rgb = src[..., :3] * src_a + base[..., :3] * under
        safe = np.where(out_a > 1e-6, out_a, np.float32(1.0))
        out_rgb /= safe
        out = np.concatenate([out_rgb, out_a], axis=-1)
        return np.clip(out, 0.0, 1.0, out=out)

    def _terrain_artists_present(self):
        """True when the axes hold a raster the map should show under the plan lines."""
        for name in (
            "geotiff_image_plot",
            "geotiff_hillshade_plot",
            "depth_mode_image_plot",
            "topography_hillshade_plot",
            "topography_image_plot",
            "slope_overlay_image_plot",
            "depth_overlay_image_plot",
            "backscatter_slope_areas_overlay_plot",
            "backscatter_raster_plot",
            "contour_plot",
            "eez_image_plot",
        ):
            if getattr(self, name, None) is not None:
                return True
        return any(artist is not None for artist in (getattr(self, "eez_image_plots", None) or []))

    def _web_basemap_images(self):
        """Imagery and NOAA drawings that the map now renders as tile layers."""
        images = []
        images.extend(getattr(self, "basemap_image_plots", None) or [])
        for name in ("basemap_image_plot", "noaa_charts_image_plot"):
            artist = getattr(self, name, None)
            if artist is not None:
                images.append(artist)
        return images

    def _terrain_png(self):
        """Rasterize the current axes window, leaving lines and labels out of the image.

        Returns (png bytes, (west, south, east, north)), or (b"", None).
        """
        import io

        from matplotlib.transforms import Bbox

        ax = getattr(self, "ax", None)
        fig = getattr(self, "figure", None)
        if ax is None or fig is None or not self._terrain_artists_present():
            return b"", None
        hidden = []

        def hide(artist):
            if artist is None:
                return
            try:
                if artist.get_visible():
                    artist.set_visible(False)
                    hidden.append(artist)
            except Exception:
                logger.debug("Error ignored", exc_info=True)

        for artist in list(ax.lines) + list(ax.texts) + list(ax.patches) + list(getattr(ax, "artists", ())):
            hide(artist)
        hide(ax.get_legend())
        for artist in self._web_basemap_images():
            hide(artist)
        axis_was_on = ax.axison
        face = ax.get_facecolor()
        fig_face = fig.get_facecolor()
        fig_alpha = fig.patch.get_alpha()
        ax.set_axis_off()
        ax.set_facecolor((0, 0, 0, 0))
        fig.patch.set_alpha(0)
        try:
            position = ax.get_position()
            width_in, height_in = fig.get_size_inches()
            if width_in < 0.5 or height_in < 0.5:
                width_in, height_in = 12.0, 10.0
            bbox = Bbox.from_extents(
                position.x0 * width_in,
                position.y0 * height_in,
                position.x1 * width_in,
                position.y1 * height_in,
            )
            if bbox.width < 0.05 or bbox.height < 0.05:
                return b"", None
            target_px = self._contour_picture_px()
            dpi = max(48, min(600, int(target_px / max(bbox.width, bbox.height))))
            buffer = io.BytesIO()
            fig.savefig(
                buffer,
                format="png",
                dpi=dpi,
                bbox_inches=bbox,
                pad_inches=0,
                transparent=True,
                facecolor="none",
                pil_kwargs={"compress_level": 1},
            )
            payload = buffer.getvalue()
        except Exception:
            traceback.print_exc()
            return b"", None
        finally:
            ax.set_facecolor(face)
            # Put the alpha back first: a patch alpha overrides the alpha of
            # any face colour, so a left-over 0 made exported map PNGs see-through.
            fig.patch.set_alpha(fig_alpha)
            fig.patch.set_facecolor(fig_face)
            if axis_was_on:
                ax.set_axis_on()
            for artist in hidden:
                try:
                    artist.set_visible(True)
                except Exception:
                    logger.debug("Error ignored", exc_info=True)
        if not payload.startswith(b"\x89PNG"):
            return b"", None
        xlim = ax.get_xlim()
        ylim = ax.get_ylim()
        west, east = sorted((float(xlim[0]), float(xlim[1])))
        south, north = sorted((float(ylim[0]), float(ylim[1])))
        if not np.isfinite([west, south, east, north]).all() or east <= west or north <= south:
            return b"", None
        return payload, (west, south, east, north)

    def _travel_arrow_features(self):
        """Direction-of-travel arrows as a shaft and a map-aligned arrowhead."""
        features = []
        for arrow in getattr(self, "_travel_direction_arrow_artists", None) or []:
            if not arrow.get_visible():
                continue
            ends = getattr(arrow, "_travel_ends", None)
            if not ends:
                continue
            (lon0, lat0), (lon1, lat1) = ends
            lon0, lat0, lon1, lat1 = float(lon0), float(lat0), float(lon1), float(lat1)
            cos_lat = max(0.2, float(np.cos(np.radians((lat0 + lat1) / 2.0))))
            east = (lon1 - lon0) * cos_lat
            north = lat1 - lat0
            length = float(np.hypot(east, north))
            if length < 1e-14:
                continue
            ux, uy = east / length, north / length
            head = length * 0.55
            wing = head * 0.5
            base_e, base_n = -ux * head, -uy * head
            left_e, left_n = base_e - uy * wing, base_n + ux * wing
            right_e, right_n = base_e + uy * wing, base_n - ux * wing

            def _ll(east_off, north_off):
                return [lon1 + east_off / cos_lat, lat1 + north_off]

            features.append({
                "type": "Feature",
                "properties": {"color": "#d00000", "width": 2, "dash": False},
                "geometry": {
                    "type": "LineString",
                    "coordinates": [[lon0, lat0], [lon1, lat1]],
                },
            })
            tip = [lon1, lat1]
            features.append({
                "type": "Feature",
                "properties": {"color": "#d00000"},
                "geometry": {
                    "type": "Polygon",
                    "coordinates": [[tip, _ll(left_e, left_n), _ll(right_e, right_n), tip]],
                },
            })
        return features

    def _should_show_travel_direction_arrows(self):
        """ADCP circle direction arrows when the ADCP tab checkbox is checked."""
        if getattr(self, "_suppress_map_direction_arrows", False):
            return False
        cb = getattr(self, "adcp_show_direction_checkbox", None)
        return cb is not None and cb.isChecked()

    def _clear_travel_direction_arrows(self):
        for artist in getattr(self, "_travel_direction_arrow_artists", None) or []:
            try:
                artist.remove()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
        self._travel_direction_arrow_artists = []

    def _set_travel_direction_arrows_visible(self, visible):
        """Show/hide arrow overlay (used before map PNG export). Returns whether any existed."""
        artists = getattr(self, "_travel_direction_arrow_artists", None) or []
        for artist in artists:
            try:
                artist.set_visible(bool(visible))
            except Exception:
                logger.debug("Error ignored", exc_info=True)
        if hasattr(self, "canvas") and artists:
            self.canvas.draw_idle()
        return bool(artists)

    def _collect_adcp_travel_direction_segments(self):
        """Return (lat1, lon1, lat2, lon2) for each ADCP circle segment."""
        segments = []
        for circle_num in (1, 2):
            for seg in getattr(self, f"adcp_circle{circle_num}_segments", None) or []:
                if seg and len(seg) == 2:
                    segments.append((seg[0][0], seg[0][1], seg[1][0], seg[1][1]))
        return segments

    def _draw_travel_direction_arrow_on_segment(self, lat1, lon1, lat2, lon2):
        t0, t1 = 0.40, 0.60
        x0 = lon1 + t0 * (lon2 - lon1)
        y0 = lat1 + t0 * (lat2 - lat1)
        x1 = lon1 + t1 * (lon2 - lon1)
        y1 = lat1 + t1 * (lat2 - lat1)
        if abs(x1 - x0) < 1e-14 and abs(y1 - y0) < 1e-14:
            return
        arrow = FancyArrowPatch(
            (x0, y0),
            (x1, y1),
            transform=self.ax.transData,
            arrowstyle="-|>",
            color="red",
            linewidth=1.0,
            mutation_scale=9,
            shrinkA=0,
            shrinkB=0,
            zorder=25,
        )
        arrow._travel_ends = ((x0, y0), (x1, y1))
        self.ax.add_patch(arrow)
        self._travel_direction_arrow_artists.append(arrow)

    def _draw_all_travel_direction_arrows(self):
        self._clear_travel_direction_arrows()
        if not self._should_show_travel_direction_arrows():
            return
        self._travel_direction_arrow_artists = []
        for lat1, lon1, lat2, lon2 in self._collect_adcp_travel_direction_segments():
            self._draw_travel_direction_arrow_on_segment(lat1, lon1, lat2, lon2)

    def _update_travel_direction_arrows(self):
        """Refresh ADCP direction arrows on the map (no full replot)."""
        if not hasattr(self, "ax") or self.ax is None:
            return
        self._draw_all_travel_direction_arrows()
        if hasattr(self, "canvas"):
            self.canvas.draw_idle()
        if hasattr(self, "_sync_maplibre_plan"):
            self._sync_maplibre_plan(fit=False, terrain=False)

    def _generate_and_plot(self, show_success_dialog=True, auto_zoom=True):
        if hasattr(self, "_commit_all_deferred_line_edits"):
            self._commit_all_deferred_line_edits()
        # Clear the elevation profile immediately when generating a new plan
        self._draw_crossline_profile()
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning", "Disabled Feature", "Geospatial libraries not loaded. Cannot generate plot.")
            return

        is_valid, values = self._validate_inputs()
        if not is_valid:
            return

        # self._update_survey_time_display(values['line_length'], values['survey_speed'])  # Moved below
        self._clear_plot(full_clear=False)  # Clear only plot data, keep geotiff if loaded

        try:
            central_lat = values['central_lat']
            central_lon = values['central_lon']
            line_length = values['line_length']
            heading = values['heading']
            dist_between_lines = values['dist_between_lines']
            num_lines = values['num_lines']
            bisect_lead = values['bisect_lead']
            offset_direction = values['offset_direction']

            self.central_point_coords = (central_lat, central_lon)
            self.accuracy_central_point_coords = (central_lat, central_lon)

            # 1. Define a local projected CRS (e.g., UTM zone) for calculations
            # Determine UTM zone from central_lon
            utm_zone = int((central_lon + 180) / 6) + 1
            if central_lat >= 0:
                utm_crs = f"EPSG:326{utm_zone}"  # Northern Hemisphere
            else:
                utm_crs = f"EPSG:327{utm_zone}"  # Southern Hemisphere

            print(f"DEBUG: Using UTM CRS: {utm_crs}")

            # Create a transformer from WGS84 (EPSG:4326) to the local UTM CRS
            self.local_proj_transformer = pyproj.Transformer.from_crs(
                "EPSG:4326", utm_crs, always_xy=True
            )
            # Create a transformer back from local UTM to WGS84
            self.wgs84_transformer = pyproj.Transformer.from_crs(
                utm_crs, "EPSG:4326", always_xy=True
            )

            # Convert central point to local projected coordinates (easting, northing)
            central_easting, central_northing = self.local_proj_transformer.transform(central_lon, central_lat)
            print(f"DEBUG: Central point in UTM coordinates: ({central_easting}, {central_northing})")

            self.survey_lines_data = []
            self.cross_line_data = []

            geod = pyproj.Geod(ellps="WGS84")
            # Calculate the index of the center line
            center_index = (num_lines - 1) / 2
            for i in range(num_lines):
                # Calculate offset distance from the central point
                offset_distance = (i - center_index) * dist_between_lines
                # Calculate perpendicular azimuth for offset direction
                if offset_direction == "North":
                    perp_azimuth = heading + 90
                else:  # "South"
                    perp_azimuth = heading - 90
                # Offset the center point geodetically
                lon_center, lat_center, _ = geod.fwd(central_lon, central_lat, perp_azimuth, offset_distance)

                # Use geod.fwd to get endpoints at correct heading
                lon1, lat1, _ = geod.fwd(lon_center, lat_center, heading + 180, line_length / 2)
                lon2, lat2, _ = geod.fwd(lon_center, lat_center, heading, line_length / 2)

                self.survey_lines_data.append([(lat1, lon1), (lat2, lon2)])

                # Debug: Print actual azimuth between endpoints (from start to end)
                try:
                    fwd_azimuth, back_azimuth, distance = geod.inv(lon1, lat1, lon2, lat2)
                    print(f"DEBUG: Survey line {i+1}: Start=({lat1:.6f}, {lon1:.6f}), End=({lat2:.6f}, {lon2:.6f}), Calculated Azimuth: {fwd_azimuth:.2f} deg, Input Heading: {heading}")
                except Exception as e:
                    print(f"DEBUG: Could not calculate azimuth for line {i+1}: {e}")

            # Calculate crossline only when requested by the number of passes.
            try:
                requested_crossline_passes = int(self.crossline_passes_entry.text()) if self.crossline_passes_entry.text() else 2
            except (ValueError, AttributeError):
                requested_crossline_passes = 2
            if requested_crossline_passes > 0:
                # Calculate crossline (perpendicular to main lines, geodetic)
                # Connect midpoints of first and last main survey lines, then extend by lead-in/out
                if len(self.survey_lines_data) >= 2:
                    # Get first and last survey lines
                    first_line = self.survey_lines_data[0]
                    last_line = self.survey_lines_data[-1]

                    # Calculate midpoints of first and last lines
                    first_mid_lat = (first_line[0][0] + first_line[1][0]) / 2
                    first_mid_lon = (first_line[0][1] + first_line[1][1]) / 2
                    last_mid_lat = (last_line[0][0] + last_line[1][0]) / 2
                    last_mid_lon = (last_line[0][1] + last_line[1][1]) / 2

                    # Calculate the azimuth from first midpoint to last midpoint
                    crossline_azimuth, _, _ = geod.inv(first_mid_lon, first_mid_lat, last_mid_lon, last_mid_lat)

                    # Extend the crossline by lead-in/out distance on each end
                    # Start point: extend from last midpoint in forward direction (closer to main survey area)
                    lon1, lat1, _ = geod.fwd(last_mid_lon, last_mid_lat, crossline_azimuth, bisect_lead)
                    # End point: extend from first midpoint in opposite direction (farther from main survey area)
                    lon2, lat2, _ = geod.fwd(first_mid_lon, first_mid_lat, crossline_azimuth + 180, bisect_lead)

                    self.cross_line_data = [(lat1, lon1), (lat2, lon2)]
                else:
                    # Fallback to original method if only one line
                    crossline_azimuth1 = (heading + 90) % 360
                    crossline_azimuth2 = (heading + 270) % 360  # Equivalent to heading - 90
                    cross_line_length_total = line_length + (2 * bisect_lead)

                    # Endpoint 1
                    lon1, lat1, _ = geod.fwd(central_lon, central_lat, crossline_azimuth1, cross_line_length_total / 2)
                    # Endpoint 2
                    lon2, lat2, _ = geod.fwd(central_lon, central_lat, crossline_azimuth2, cross_line_length_total / 2)

                    self.cross_line_data = [(lat1, lon1), (lat2, lon2)]
            else:
                self.cross_line_data = []

            self._plot_survey_plan()
            if auto_zoom:
                self._zoom_to_plan()  # Auto zoom after plotting

            # --- Report Main Line and Crossline summary in info/error area ---
            try:
                geod = pyproj.Geod(ellps="WGS84")
                # Main Line: use the center line (middle index)
                center_index = (num_lines - 1) // 2
                main_line = self.survey_lines_data[center_index]
                (lat1, lon1), (lat2, lon2) = main_line
                _, _, main_length_m = geod.inv(lon1, lat1, lon2, lat2)
                main_length_km = main_length_m / 1000.0
                main_length_nm = main_length_m / 1852.0
                speed_knots = float(self.survey_speed_entry.text()) if self.survey_speed_entry.text() else 8.0
                speed_m_per_h = speed_knots * 1852
                main_time_h = main_length_m / speed_m_per_h if speed_m_per_h > 0 else 0
                main_time_min = main_time_h * 60
                # Calculate total survey time including travel between lines
                total_survey_time = self._calculate_total_survey_time()
                include_crossline = total_survey_time.get('num_crossline_passes', 0) > 0 and total_survey_time.get('crossline_total_distance_m', 0) > 0

                # Calculate single line length and heading
                num_main_lines = len(self.survey_lines_data) if self.survey_lines_data else 0
                length_line = ""
                heading_lines = ""

                if num_main_lines > 0:
                    single_line_length_m = total_survey_time['main_lines_distance_m'] / num_main_lines
                    single_line_length_km = single_line_length_m / 1000
                    single_line_length_nm = single_line_length_m / 1852
                    length_line = f"Length of Main Line: {single_line_length_m:.1f} m ({single_line_length_km:.3f} km, {single_line_length_nm:.3f} nm)\n"

                    # Calculate heading for the first main line
                    try:
                        if pyproj is not None:
                            geod = pyproj.Geod(ellps="WGS84")
                            first_line = self.survey_lines_data[0]
                            lat1, lon1 = first_line[0]
                            lat2, lon2 = first_line[1]
                            fwd_az, back_az, _ = geod.inv(lon1, lat1, lon2, lat2)

                            heading = fwd_az % 360
                            reciprocal_heading = back_az % 360

                            heading_lines = f"Heading: {heading:.1f}°\nReciprocal Heading: {reciprocal_heading:.1f}°\n"
                        else:
                            heading_lines = "Heading: pyproj not available\n"
                    except Exception:
                        heading_lines = "Heading: Unable to calculate\n"

                crossline_distance_block = ""
                crossline_time_block = ""
                if include_crossline:
                    crossline_distance_block = (
                        f"Travel to Crossline: {total_survey_time['travel_to_crossline_distance_m']:.1f} m\n"
                        f"Travel to Crossline: {total_survey_time['travel_to_crossline_distance_km']:.3f} km\n"
                        f"Travel to Crossline: {total_survey_time['travel_to_crossline_distance_nm']:.3f} nm\n"
                        f"Crossline (per pass): {total_survey_time['crossline_single_pass_distance_m']:.1f} m\n"
                        f"Crossline (per pass): {total_survey_time['crossline_single_pass_distance_km']:.3f} km\n"
                        f"Crossline (per pass): {total_survey_time['crossline_single_pass_distance_nm']:.3f} nm\n"
                        f"Crossline Passes: {total_survey_time['num_crossline_passes']}\n"
                        f"Crossline Total Distance: {total_survey_time['crossline_total_distance_m']:.1f} m\n"
                        f"Crossline Total Distance: {total_survey_time['crossline_total_distance_km']:.3f} km\n"
                        f"Crossline Total Distance: {total_survey_time['crossline_total_distance_nm']:.3f} nm\n"
                    )
                    crossline_time_block = (
                        f"Crossline Survey: {total_survey_time['crossline_minutes']:.1f} min\n"
                        f"Travel to Crossline: {total_survey_time['travel_to_crossline_minutes']:.1f} min\n"
                    )
                summary = (
                    f"=== SURVEY DISTANCE BREAKDOWN ===\n"
                    f"{heading_lines}"
                    f"{length_line}"
                    f"Main Lines Total Distance: {total_survey_time['main_lines_distance_m']:.1f} m\n"
                    f"Main Lines Total Distance: {total_survey_time['main_lines_distance_km']:.3f} km\n"
                    f"Main Lines Total Distance: {total_survey_time['main_lines_distance_nm']:.3f} nm\n"
                    f"Travel Between Lines: {total_survey_time['travel_between_lines_distance_m']:.1f} m\n"
                    f"Travel Between Lines: {total_survey_time['travel_between_lines_distance_km']:.3f} km\n"
                    f"Travel Between Lines: {total_survey_time['travel_between_lines_distance_nm']:.3f} nm\n"
                    f"{crossline_distance_block}"
                    f"\n=== TOTAL SURVEY DISTANCE ===\n"
                    f"Total Survey Distance: {total_survey_time['total_distance_m']:.1f} m\n"
                    f"Total Survey Distance: {total_survey_time['total_distance_km']:.3f} km\n"
                    f"Total Survey Distance: {total_survey_time['total_distance_nm']:.3f} nm\n"
                    f"\n=== SURVEY TIME BREAKDOWN ===\n"
                    f"Main Lines Survey: {total_survey_time['main_lines_minutes']:.1f} min\n"
                    f"{crossline_time_block}"
                    f"Travel Between Lines: {total_survey_time['travel_minutes']:.1f} min\n"
                    f"\n=== TOTAL SURVEY TIME ===\n"
                    f"Total Survey Time: {total_survey_time['total_minutes']:.1f} min\n"
                    f"Total Survey Time: {total_survey_time['total_hours']:.2f} hr"
                )

                # Add crossline heading information to summary
                if self.cross_line_data and len(self.cross_line_data) >= 2:
                    try:
                        if pyproj is not None:
                            geod = pyproj.Geod(ellps="WGS84")
                            lat1, lon1 = self.cross_line_data[0]
                            lat2, lon2 = self.cross_line_data[1]
                            fwd_az, back_az, _ = geod.inv(lon1, lat1, lon2, lat2)

                            crossline_heading = fwd_az % 360
                            crossline_reciprocal_heading = back_az % 360

                            summary += f"Crossline Heading: {crossline_heading:.1f}°\n"
                            summary += f"Crossline Reciprocal Heading: {crossline_reciprocal_heading:.1f}°\n"
                        else:
                            summary += f"Crossline Heading: pyproj not available\n"
                    except Exception:
                        summary += f"Crossline Heading: Unable to calculate\n"

                self.set_ref_info_text(summary)
            except Exception as e:
                self.set_ref_info_text(f"Error calculating summary: {e}")

            if hasattr(self, "_update_export_name"):
                self._update_export_name()

            # Success dialog removed as requested
            # if show_success_dialog:
            #     self._show_message("info","Success", "Survey plan generated and plotted.")

        except CRSError as e:
            error_msg = f"Failed to set up projection: {str(e)}"
            print(f"ERROR: {error_msg}")
            self._show_message("error", "Projection Error", error_msg)
        except Exception as e:
            error_msg = f"Failed to generate survey lines: {str(e)}"
            print(f"ERROR: {error_msg}")
            print("Full traceback:")
            traceback.print_exc()
            self._show_message("error", "Calculation Error", error_msg)

        # In _generate_and_plot and _load_geotiff, after plotting/plan generation, call:
        # Use _draw_current_profile to draw the appropriate profile based on active tab
        if hasattr(self, '_draw_current_profile'):
            self._draw_current_profile()
        else:
            self._draw_crossline_profile()

    def _remove_colorbar(self, colorbar_attr):
        colorbar = getattr(self, colorbar_attr, None)
        if colorbar is not None:
            try:
                if hasattr(colorbar, 'ax') and colorbar.ax is not None:
                    # Only remove if the axes is still in the figure
                    if colorbar.ax in self.figure.axes:
                        self.figure.delaxes(colorbar.ax)
            except Exception as e:
                print(f"Warning: Error removing {colorbar_attr}: {e}")
            setattr(self, colorbar_attr, None)
            # Clear stored axes position if no colorbars remain
            has_any_colorbar = (hasattr(self, 'elevation_colorbar') and self.elevation_colorbar is not None) or \
                               (hasattr(self, 'slope_colorbar') and self.slope_colorbar is not None)
            if not has_any_colorbar and hasattr(self, '_axes_pos_with_colorbar'):
                delattr(self, '_axes_pos_with_colorbar')

    def _use_true_scale_hillshade(self, extent=None):
        """True unless Map Options has Classic chosen, or there is no extent."""
        if self._hillshade_method() == "classic":
            return False
        return extent is not None

    def _true_scale_hillshade_settings(self):
        """Vertical exaggeration, light azimuth and light elevation, kept in range."""
        def number(attr, default):
            try:
                value = float(getattr(self, attr, default))
            except (TypeError, ValueError):
                return default
            return value if np.isfinite(value) else default

        vert_exag = min(max(number("hillshade_vert_exag", TRUE_VERT_EXAG), VERT_EXAG_RANGE[0]), VERT_EXAG_RANGE[1])
        azimuth = number("hillshade_azimuth", LIGHT_AZIMUTH) % 360.0
        altitude = min(max(number("hillshade_altitude", LIGHT_ALTITUDE), ALTITUDE_RANGE[0]), ALTITUDE_RANGE[1])
        return vert_exag, azimuth, altitude

    def _hillshade_vert_exag_text(self, vert_exag, label):
        """Info text for the vertical exaggeration the hillshade actually uses."""
        if self._use_true_scale_hillshade(getattr(self, "geotiff_extent", None)):
            ve, azimuth, altitude = self._true_scale_hillshade_settings()
            label = dict(HILLSHADE_METHODS).get(self._hillshade_method(), "Hillshade")
            return (
                f"Hillshade {label}: V.E. {ve:g}, "
                f"light from {azimuth:g}\u00b0 at {altitude:g}\u00b0"
            )
        return f"{label}: {vert_exag:.3f}"

    def _multidirectional_hillshade(self, data, vert_exag, altitude=45, cache_source=None, extent=None):
        """Shade the elevation grid for Shaded Relief and the other hillshade modes.

        With an extent (west, east, south, north) the slope is worked out in
        metres and lit with the Map Options method, exaggeration, azimuth and
        elevation, so vert_exag and altitude are not used. With Classic
        chosen, or no extent, it is the original average of four matplotlib
        hillshades.

        cache_source is the elevation grid this lighting belongs to. The same
        grid and settings reuse the previous result.
        """
        source = data if cache_source is None else cache_source
        true_scale = self._use_true_scale_hillshade(extent)
        try:
            ve_key = round(float(vert_exag), 5)
            altitude_key = float(altitude)
        except (TypeError, ValueError):
            ve_key = vert_exag
            altitude_key = altitude
        if true_scale:
            settings = self._true_scale_hillshade_settings()
            method = self._hillshade_method()
            method_key = (method, tuple(round(float(v), 9) for v in extent), settings)
            ve_key = None
        else:
            method_key = ("classic", altitude_key)
        key = (id(source), ve_key, method_key, tuple(getattr(data, "shape", ())))
        cache = getattr(self, "_hillshade_cache", None)
        if cache is None:
            cache = {}
            self._hillshade_cache = cache
        cached = cache.get(key)
        # A freed grid's id can be reused by a new grid, so check it is the same one.
        if cached is not None and cached[0]() is source:
            return cached[1]
        if true_scale:
            ve, azimuth, light_altitude = settings
            result = true_scale_hillshade(
                data, extent, vert_exag=ve, azimuth=azimuth, altitude=light_altitude, method=method
            )
        else:
            hillshades = []
            for azimuth in (45, 135, 225, 315):
                light = LightSource(azdeg=azimuth, altdeg=altitude)
                hillshades.append(light.hillshade(data, vert_exag=vert_exag))
            result = np.mean(hillshades, axis=0)
        try:
            source_ref = weakref.ref(source)
        except TypeError:
            return result
        cache.pop(key, None)
        cache[key] = (source_ref, result)
        while len(cache) > 4:
            cache.pop(next(iter(cache)))
        return result

    def _hillshade_imshow_kwargs(self, extent):
        """Keep true-scale shading on a fixed 0-1 gray scale, not stretched per view."""
        if self._use_true_scale_hillshade(extent):
            return {"vmin": 0.0, "vmax": 1.0}
        return {}

    def _draw_topography_underlay(self):
        """Draw the land GeoTIFF under every other map layer."""
        data = getattr(self, "topography_data_array", None)
        extent = getattr(self, "topography_extent", None)
        self.topography_hillshade_plot = None
        self.topography_image_plot = None
        if not getattr(self, "show_topography_var", True):
            return
        if data is None or extent is None or not np.any(np.isfinite(data)):
            return
        finite = np.isfinite(data)
        filled = np.nan_to_num(data, nan=float(np.nanmin(data)))
        vert_exag = self._calculate_adaptive_vert_exag(data, inverted=True)
        hillshade = self._multidirectional_hillshade(filled, vert_exag, cache_source=data, extent=extent)
        masked_hillshade = np.ma.masked_where(~finite, hillshade)
        self.topography_hillshade_plot = self.ax.imshow(
            masked_hillshade,
            extent=tuple(extent),
            cmap="gray",
            origin="upper",
            zorder=-5,
            **self._hillshade_imshow_kwargs(extent),
        )
        masked_elev = np.ma.array(data, mask=~finite)
        vmin, vmax = self._visible_elevation_limits(data, extent)
        image_kwargs = dict(
            extent=tuple(extent),
            cmap="gray",
            origin="upper",
            alpha=0.5,
            zorder=-4,
        )
        if vmin is not None and vmax is not None and vmin != vmax:
            image_kwargs["vmin"] = vmin
            image_kwargs["vmax"] = vmax
        self.topography_image_plot = self.ax.imshow(masked_elev, **image_kwargs)

    def _elevations_for_scale(self, values):
        """Finite elevations used for the color scale, ignoring grid-fill values."""
        vals = np.asarray(values, dtype=float).ravel()
        finite = vals[np.isfinite(vals)]
        if finite.size == 0:
            return finite
        realistic = finite[
            (finite >= REALISTIC_ELEVATION_MIN_M) & (finite <= REALISTIC_ELEVATION_MAX_M)
        ]
        if realistic.size:
            return realistic
        return finite

    def _calculate_adaptive_vert_exag(self, data_array, inverted=False):
        """
        Calculate adaptive vertical exaggeration based on elevation range.
        Returns a vert_exag value that adapts to the relief in the data.
        """
        valid_data = self._elevations_for_scale(data_array)
        if len(valid_data) == 0:
            table = getattr(self, "vert_exag_table", None) or self._default_vert_exag_table()
            key = "shaded_relief_dyn" if inverted else "shaded_relief"
            return table[0][key]

        elevation_range = np.max(valid_data) - np.min(valid_data)
        if inverted:
            return self._interp_shaded_relief_dyn_vert_exag(elevation_range)
        return self._interp_shaded_relief_vert_exag(elevation_range)

    def _interp_shaded_relief_vert_exag(self, elevation_range):
        """Piecewise Shaded Relief vertical exaggeration from configured breakpoints."""
        table = getattr(self, "vert_exag_table", None) or self._default_vert_exag_table()
        breakpoints = [row["elevation_range"] for row in table]
        values = [row["shaded_relief"] for row in table]
        amps = (1.5, 0.7, 0.4)

        if elevation_range < breakpoints[1]:
            span = breakpoints[1] - breakpoints[0]
            if span <= 0:
                return values[0]
            return values[0] + (elevation_range - breakpoints[0]) / span * amps[0]
        if elevation_range < breakpoints[2]:
            span = breakpoints[2] - breakpoints[1]
            if span <= 0:
                return values[1]
            return values[1] + (elevation_range - breakpoints[1]) / span * amps[1]
        if elevation_range < breakpoints[3]:
            span = breakpoints[3] - breakpoints[2]
            if span <= 0:
                return values[2]
            return values[2] + (elevation_range - breakpoints[2]) / span * amps[2]
        if elevation_range < breakpoints[4]:
            span = breakpoints[4] - breakpoints[3]
            if span <= 0:
                return values[4]
            decay = max(0.0, values[3] - values[4])
            return max(values[4], values[3] - (elevation_range - breakpoints[3]) / span * decay)
        return values[4]

    def _interp_shaded_relief_dyn_vert_exag(self, elevation_range):
        """Piecewise Shaded Relief Dyn vertical exaggeration from configured breakpoints."""
        table = getattr(self, "vert_exag_table", None) or self._default_vert_exag_table()
        breakpoints = [row["elevation_range"] for row in table]
        values = [row["shaded_relief_dyn"] for row in table]

        for idx in range(len(breakpoints) - 1):
            if elevation_range < breakpoints[idx + 1]:
                span = breakpoints[idx + 1] - breakpoints[idx]
                if span <= 0:
                    return values[idx]
                frac = (elevation_range - breakpoints[idx]) / span
                return values[idx] + frac * (values[idx + 1] - values[idx])
        return values[-1]

    def _calculate_consistent_plot_limits(self):
        """Calculate plot limits that maintain consistent window size regardless of GeoTIFF dimensions."""
        extent = self.geotiff_extent
        if extent is None:
            extent = getattr(self, "topography_extent", None)
        if extent is None:
            # No GeoTIFF loaded, use global limits
            return self.fixed_xlim, self.fixed_ylim

        # Get GeoTIFF extent
        min_lon, max_lon, min_lat, max_lat = extent

        # Calculate the center of the GeoTIFF
        center_lon = (min_lon + max_lon) / 2
        center_lat = (min_lat + max_lat) / 2

        # Calculate the dimensions of the GeoTIFF
        geotiff_width = max_lon - min_lon
        geotiff_height = max_lat - min_lat

        # Calculate geographic aspect ratio at center latitude
        # Longitude degrees get shorter as you move away from equator
        center_lat_rad = np.radians(center_lat)
        geographic_aspect = 1.0 / np.cos(center_lat_rad)
        geographic_aspect = np.clip(geographic_aspect, 0.1, 10.0)

        # Get figure dimensions to calculate figure aspect ratio
        fig_width, fig_height = self.figure.get_size_inches()
        plot_width = fig_width * (0.99 - 0.085)  # right - left margins
        plot_height = fig_height * (0.95 - 0.08)  # top - bottom margins
        figure_aspect = plot_width / plot_height

        # Calculate the GeoTIFF's display aspect ratio (accounting for geographic aspect)
        # When displayed, longitude is stretched by geographic_aspect
        geotiff_display_width = geotiff_width * geographic_aspect
        geotiff_display_height = geotiff_height
        geotiff_display_aspect = geotiff_display_width / geotiff_display_height if geotiff_display_height > 0 else 1.0

        # Use GeoTIFF dimensions directly with minimal buffer (1% to avoid edge clipping)
        buffer_factor = 1.01

        # Calculate limits that will fill the figure while maintaining GeoTIFF aspect ratio
        # We want the display aspect of our limits to match the figure aspect
        # Display aspect = (width * geographic_aspect) / height
        # We want: (width * geographic_aspect) / height = figure_aspect
        # So: width / height = figure_aspect / geographic_aspect

        # Start with GeoTIFF dimensions with minimal buffer
        base_width = geotiff_width * buffer_factor
        base_height = geotiff_height * buffer_factor

        # Calculate what the display aspect would be with these dimensions
        base_display_aspect = (base_width * geographic_aspect) / base_height if base_height > 0 else 1.0

        # Adjust to match figure aspect while maintaining GeoTIFF's aspect ratio
        # Only expand in one dimension to fill the figure, keeping the other at the GeoTIFF size
        if base_display_aspect > figure_aspect:
            # Display would be wider than figure - expand height to fill, keep width at GeoTIFF size
            new_height = (base_width * geographic_aspect) / figure_aspect
            new_width = base_width
        else:
            # Display would be taller than figure - expand width to fill, keep height at GeoTIFF size
            new_width = (base_height * figure_aspect) / geographic_aspect
            new_height = base_height

        # Set minimum size
        min_plot_size = 0.1  # degrees
        new_width = max(new_width, min_plot_size)
        new_height = max(new_height, min_plot_size)

        # Calculate new limits centered on the GeoTIFF
        half_width = new_width / 2
        half_height = new_height / 2
        new_xlim = (center_lon - half_width, center_lon + half_width)
        new_ylim = (center_lat - half_height, center_lat + half_height)

        # Ensure limits don't exceed global bounds
        new_xlim = (max(-180, new_xlim[0]), min(180, new_xlim[1]))
        new_ylim = (max(-90, new_ylim[0]), min(90, new_ylim[1]))

        return new_xlim, new_ylim

    def _backscatter_label_mask_8connected(self, mask):
        """8-connected labeling of True pixels in mask. Returns (labels, n_labels)."""
        mask = np.asarray(mask, dtype=bool)
        h, w = mask.shape
        labels = np.zeros((h, w), dtype=np.int32)
        current_label = 0
        for si in range(h):
            for sj in range(w):
                if not mask[si, sj] or labels[si, sj] != 0:
                    continue
                current_label += 1
                stack = [(si, sj)]
                while stack:
                    i, j = stack.pop()
                    if i < 0 or i >= h or j < 0 or j >= w:
                        continue
                    if not mask[i, j] or labels[i, j] != 0:
                        continue
                    labels[i, j] = current_label
                    for di in (-1, 0, 1):
                        for dj in (-1, 0, 1):
                            if di == 0 and dj == 0:
                                continue
                            ni, nj = i + di, j + dj
                            if (
                                0 <= ni < h
                                and 0 <= nj < w
                                and mask[ni, nj]
                                and labels[ni, nj] == 0
                            ):
                                stack.append((ni, nj))
        return labels, current_label

    def _backscatter_filter_slope_mask_min_area_m2(self, mask, pixel_area_m2, min_area_m2):
        """
        Keep only 8-connected components whose area (pixel count * pixel_area_m2) >= min_area_m2.
        Pure NumPy; no scipy dependency. min_area_m2 <= 0 leaves mask unchanged.
        """
        mask = np.asarray(mask, dtype=bool)
        if min_area_m2 <= 0 or not np.any(mask):
            return mask
        labels, nlab = self._backscatter_label_mask_8connected(mask)
        if nlab == 0:
            return mask
        counts = np.bincount(labels.ravel(), minlength=nlab + 1)
        keep = np.zeros(nlab + 1, dtype=bool)
        for lbl in range(1, nlab + 1):
            if counts[lbl] * pixel_area_m2 >= min_area_m2:
                keep[lbl] = True
        return keep[labels]

    def _backscatter_filter_slope_mask_min_extent_m(self, mask, dx_m, dy_m, min_width_m, min_height_m):
        """
        Keep only 8-connected components whose axis-aligned bbox spans meet minima (meters).
        Width = (max_col - min_col + 1) * |dx_m| (lon / x), height = (max_row - min_row + 1) * |dy_m| (lat / y).
        If min_width_m or min_height_m is <= 0, that axis imposes no constraint.
        """
        mask = np.asarray(mask, dtype=bool)
        if not np.any(mask) or (min_width_m <= 0 and min_height_m <= 0):
            return mask
        labels, nlab = self._backscatter_label_mask_8connected(mask)
        if nlab == 0:
            return mask
        keep = np.zeros(nlab + 1, dtype=bool)
        adx = abs(float(dx_m))
        ady = abs(float(dy_m))
        for lbl in range(1, nlab + 1):
            rows, cols = np.where(labels == lbl)
            if rows.size == 0:
                continue
            width_m = (int(cols.max()) - int(cols.min()) + 1) * adx
            height_m = (int(rows.max()) - int(rows.min()) + 1) * ady
            ok_w = min_width_m <= 0 or width_m >= min_width_m
            ok_h = min_height_m <= 0 or height_m >= min_height_m
            if ok_w and ok_h:
                keep[lbl] = True
        return keep[labels]

    def _active_kongsberg_depth_modes(self):
        """Return the selected system's depth-mode bands, or None when the overlay is off."""
        if not getattr(self, "show_depth_modes_var", False):
            return None
        system = getattr(self, "depth_mode_system_var", DEPTH_MODE_NONE_LABEL)
        return KONGSBERG_DEPTH_MODES.get(system)

    def _depth_mode_name_at_elevation(self, elevation):
        """Name of the depth mode at an elevation, or None when the depth is outside every mode."""
        bands = self._active_kongsberg_depth_modes()
        if not bands or elevation is None:
            return None
        try:
            elevation = float(elevation)
        except (TypeError, ValueError):
            return None
        if np.isnan(elevation):
            return None
        index = int(kongsberg_depth_mode_indices(np.array([-elevation]), bands)[0])
        if index < 0:
            return None
        return bands[index]["name"]

    def _depth_mode_range_label(self, band):
        """Legend text for one mode, with the shared boundary shown on the deeper mode."""
        min_m = int(band["min_m"])
        max_m = band["max_m"]
        if max_m is None:
            return f"{band['name']}\n≥{min_m:,} m"
        return f"{band['name']}\n{min_m:,}–{int(max_m):,} m"

    def _ticks_for_data_range(self, vmin, vmax):
        """Tick values that stay inside the depths the colors actually cover."""
        low = float(min(vmin, vmax))
        high = float(max(vmin, vmax))
        span = high - low
        if not np.isfinite(span) or span <= 0:
            return [low], [f"{low:.0f}"]
        raw = span / 5.0
        magnitude = 10 ** np.floor(np.log10(raw))
        step = magnitude
        for factor in (1, 2, 2.5, 5, 10):
            step = factor * magnitude
            if span / step <= 6:
                break
        decimals = 0 if step >= 1 else 1

        def _label(value):
            return f"{value:.{decimals}f}"

        start = np.ceil((low - 1e-9) / step) * step
        stop = np.floor((high + 1e-9) / step) * step
        interior = []
        if start <= stop:
            interior = np.arange(start, stop + step * 0.5, step).tolist()
        interior = [value for value in interior if (value - low) > 0.4 * step and (high - value) > 0.4 * step]
        values = [low]
        for value in interior:
            if abs(value - values[-1]) > span * 1e-6:
                values.append(float(value))
        if abs(high - values[-1]) > span * 1e-6:
            values.append(high)
        return values, [_label(value) for value in values]

    def _lock_colorbar_to_range(self, colorbar, vmin, vmax):
        """Keep the scale on vmin–vmax so ticks cannot add empty space at the ends."""
        try:
            low = float(vmin)
            high = float(vmax)
        except (TypeError, ValueError):
            return
        if not np.isfinite(low) or not np.isfinite(high) or low == high:
            return
        try:
            if getattr(colorbar, "orientation", "vertical") == "horizontal":
                colorbar.ax.set_xlim(low, high)
            else:
                colorbar.ax.set_ylim(low, high)
            colorbar.ax.margins(0)
        except Exception:
            logger.debug("Error ignored", exc_info=True)

    def _label_colorbar_to_data_range(self, colorbar, vmin, vmax):
        """Label a scale from the depths that are colored, not a wider round range."""
        try:
            low = float(vmin)
            high = float(vmax)
        except (TypeError, ValueError):
            return
        if not np.isfinite(low) or not np.isfinite(high) or low == high:
            return
        ticks, labels = self._ticks_for_data_range(low, high)
        try:
            colorbar.set_ticks(ticks)
            colorbar.set_ticklabels(labels)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return
        self._lock_colorbar_to_range(colorbar, low, high)

    def _visible_elevation_limits(self, data, extent=None, xlim=None, ylim=None):
        """Min/max elevation in a map window, ignoring NaNs."""
        if xlim is None:
            xlim = self.ax.get_xlim()
        if ylim is None:
            ylim = self.ax.get_ylim()
        left, right, bottom, top = tuple(self.geotiff_extent if extent is None else extent)
        nrows, ncols = data.shape
        width = right - left
        height = top - bottom
        if width == 0 or height == 0:
            return None, None
        col_min = int(np.clip((min(xlim) - left) / width * (ncols - 1), 0, ncols - 1))
        col_max = int(np.clip((max(xlim) - left) / width * (ncols - 1), 0, ncols - 1))
        row_min = int(np.clip((top - max(ylim)) / height * (nrows - 1), 0, nrows - 1))
        row_max = int(np.clip((top - min(ylim)) / height * (nrows - 1), 0, nrows - 1))
        r0, r1 = sorted([row_min, row_max])
        c0, c1 = sorted([col_min, col_max])
        visible = data[r0:r1 + 1, c0:c1 + 1]
        chosen = self._elevations_for_scale(visible)
        if chosen.size == 0:
            chosen = self._elevations_for_scale(data)
        if chosen.size == 0:
            return None, None
        return float(np.min(chosen)), float(np.max(chosen))

    def _draw_kongsberg_depth_mode_overlay(self, bands):
        """Paint depth-mode colors over the Shaded Relief hillshade.

        Cells shallower than the first mode keep the normal elevation colors.
        Mode cells use one solid color at the same half opacity as Shaded Relief.
        """
        elev = self.geotiff_data_array
        depth_m = -np.asarray(elev, dtype=float)
        mode_index = kongsberg_depth_mode_indices(depth_m, bands)
        shallow = np.isfinite(elev) & (mode_index < 0)

        self.geotiff_image_plot = None
        self.depth_mode_image_plot = None
        if np.any(shallow):
            cmap = self._normalize_shaded_relief_cmap(getattr(self, "shaded_relief_cmap", None))
            masked_elev = np.ma.array(elev, mask=~shallow)
            vmin_elev, vmax_elev = self._visible_elevation_limits(elev)
            imshow_kwargs = dict(
                extent=tuple(self.geotiff_extent),
                cmap=cmap,
                origin="upper",
                alpha=0.5,
                zorder=-1,
            )
            if vmin_elev is not None and vmax_elev is not None and vmin_elev != vmax_elev:
                imshow_kwargs["vmin"] = vmin_elev
                imshow_kwargs["vmax"] = vmax_elev
            self.geotiff_image_plot = self.ax.imshow(masked_elev, **imshow_kwargs)

        rgba = np.zeros(elev.shape + (4,), dtype=np.float32)
        for i, band in enumerate(bands):
            selected = mode_index == i
            if not np.any(selected):
                continue
            rgba[selected, :3] = to_rgb(band["color_hex"])
            rgba[selected, 3] = 0.5
        self.depth_mode_image_plot = self.ax.imshow(
            rgba,
            extent=tuple(self.geotiff_extent),
            origin="upper",
            interpolation="nearest",
            zorder=-1,
        )

        cmap = ListedColormap([band["color_hex"] for band in bands])
        mappable = ScalarMappable(cmap=cmap, norm=Normalize(vmin=0, vmax=len(bands)))
        mappable.set_array(np.array([]))
        self.elevation_colorbar = self.figure.colorbar(
            mappable,
            ax=self.ax,
            orientation="vertical",
            label="Depth mode",
            pad=0.02,
            fraction=0.1,
            shrink=1.0,
            aspect=40,
        )
        self.elevation_colorbar.set_ticks([i + 0.5 for i in range(len(bands))])
        self.elevation_colorbar.set_ticklabels([self._depth_mode_range_label(band) for band in bands])
        self.elevation_colorbar.ax.tick_params(labelsize=7)
        self.elevation_colorbar.ax.invert_yaxis()

    def _plot_survey_plan(self, preserve_view_limits=True):
        self._plotting_survey_plan = True
        try:
            self._plot_survey_plan_impl(preserve_view_limits=preserve_view_limits)
        finally:
            self._plotting_survey_plan = False

    def _forget_cleared_map_artists(self):
        """Drop preview artists that figure.clear() already detached."""
        for name in (
            "pick_center_crosshair",
            "line_planning_temp_line",
            "survey_temp_line",
            "pitch_line_temp_line",
            "roll_line_temp_line",
            "_temp_line",
            "mouse_hover_info_text",
            "pitch_line_info_text",
            "measurement_line_artist",
        ):
            if getattr(self, name, None) is not None:
                setattr(self, name, None)

    def _plot_survey_plan_impl(self, preserve_view_limits=True):
        try:
            if not self._has_map_planning_content():
                self._show_map_planning_placeholder()
                return

            # Remove all axes except the main one to prevent accumulation of colorbar axes
            for ax in self.figure.axes[:]:
                if ax is not self.ax:
                    self.figure.delaxes(ax)

            # Extra: fully clear the figure and recreate the main axes to guarantee no extra axes remain
            self.figure.clear()
            self.ax = self.figure.add_subplot(111)
            self._forget_cleared_map_artists()
            # Always ensure axes fill the figure area
            self.figure.subplots_adjust(left=0.085, right=0.99, top=0.95, bottom=0.08)
            self.slope_colorbar = None
            self.elevation_colorbar = None

            # After clearing, reset image plot references (do not try to remove them)
            self.geotiff_image_plot = None
            self.geotiff_hillshade_plot = None
            self.depth_mode_image_plot = None
            self.topography_hillshade_plot = None
            self.topography_image_plot = None
            self.contour_plot = None
            self.basemap_image_plot = None
            self.slope_overlay_image_plot = None
            self.depth_overlay_image_plot = None
            self.backscatter_slope_areas_overlay_plot = None
            self.backscatter_raster_plot = None

            # Calculate consistent plot limits before plotting
            self.current_xlim, self.current_ylim = self._calculate_consistent_plot_limits()

            # Patch: preserve user zoom if requested
            prev_xlim = getattr(self, '_last_user_xlim', None)
            prev_ylim = getattr(self, '_last_user_ylim', None)
            if preserve_view_limits and prev_xlim is not None and prev_ylim is not None:
                # Store the preserved limits - they will be set after aspect ratio calculation
                # to ensure they're not overridden by the aspect ratio adjustment.
                # A datalim aspect ignores set_xlim, which left the depth colors on the
                # previous window until the next zoom.
                preserved_xlim = prev_xlim
                preserved_ylim = prev_ylim
                self.ax.set_aspect("auto")
                self.ax.set_xlim(prev_xlim)
                self.ax.set_ylim(prev_ylim)
            else:
                self.ax.set_xlim(self.current_xlim)
                self.ax.set_ylim(self.current_ylim)
                preserved_xlim = None
                preserved_ylim = None

            # Land sits under the imagery basemap and the bathymetry.
            self._draw_topography_underlay()

            # Plot imagery basemap if enabled (plot first so it's in the background)
            if hasattr(self, 'show_imagery_basemap_var') and self.show_imagery_basemap_var:
                self._load_and_plot_basemap(force_reload=True)

            # Plot GeoTIFF if loaded and the bathymetry layer is on.
            if (
                getattr(self, "show_bathymetry_var", True)
                and self.geotiff_data_array is not None
                and self.geotiff_extent is not None
            ):
                # Reset flag for logging vertical exaggeration (only log once per plot cycle)
                self._vert_exag_logged_this_cycle = False
                depth_mode_bands = self._active_kongsberg_depth_modes()
                if self.hillshade_vs_slope_viz_mode == "hillshade" or depth_mode_bands:
                    # Use multidirectional hillshade: average of 4 azimuths
                    masked_data = np.ma.array(self.geotiff_data_array, mask=np.isnan(self.geotiff_data_array))
                    data_for_hillshade = np.nan_to_num(masked_data.filled(np.nanmin(self.geotiff_data_array)))
                    # Calculate adaptive vertical exaggeration based on elevation range
                    # Hillshade-based display modes use the dyn V.E. curve.
                    use_inverted_vert_exag = bool(depth_mode_bands) or self.geotiff_display_mode in (
                        "elevation_dyn", "hillshade_only", "slope")
                    vert_exag = self._calculate_adaptive_vert_exag(
                        self.geotiff_data_array, inverted=use_inverted_vert_exag)
                    # Log vertical exaggeration to activity log (once per plot cycle)
                    vert_exag_label = "Hillshade vertical exaggeration (dyn)" if use_inverted_vert_exag else "Hillshade vertical exaggeration"
                    vert_exag_text = self._hillshade_vert_exag_text(vert_exag, vert_exag_label)
                    if hasattr(self, 'param_notebook'):
                        current_tab = self.param_notebook.currentIndex()
                        if current_tab == 0 and hasattr(self, 'set_cal_info_text'):
                            self.set_cal_info_text(vert_exag_text)
                        elif current_tab == 1 and hasattr(self, 'set_ref_info_text'):
                            self.set_ref_info_text(vert_exag_text)
                        elif current_tab == 2 and hasattr(self, 'set_line_info_text'):
                            self.set_line_info_text(vert_exag_text)
                    self._vert_exag_logged_this_cycle = True
                    hillshade_array = self._multidirectional_hillshade(
                        data_for_hillshade, vert_exag, cache_source=self.geotiff_data_array,
                        extent=self.geotiff_extent,
                    )
                    # Mask NaN values to make them transparent
                    masked_hillshade = np.ma.masked_where(np.isnan(self.geotiff_data_array), hillshade_array)
                    self.geotiff_hillshade_plot = self.ax.imshow(masked_hillshade, extent=tuple(self.geotiff_extent),
                                                                cmap='gray', origin='upper',
                                                                zorder=-2,  # Plot beneath everything
                                                                **self._hillshade_imshow_kwargs(self.geotiff_extent))

                    # Restored: Conditional plotting for elevation or slope overlay.
                    # Depth modes reuse this hillshade and replace the elevation colors.
                    if depth_mode_bands:
                        self._draw_kongsberg_depth_mode_overlay(depth_mode_bands)
                    elif self.geotiff_display_mode in ("elevation", "elevation_dyn"):
                        display_data = self.geotiff_data_array
                        cmap = self._normalize_shaded_relief_cmap(
                            getattr(self, "shaded_relief_cmap", None)
                        )

                        # Scale colors to real depths in view. Grid fill (-99999 and
                        # values resampled from it) is left out of the range.
                        vmin_elev, vmax_elev = self._visible_elevation_limits(display_data)

                        # Only set vmin/vmax if valid range exists
                        if vmin_elev is not None and vmax_elev is not None and vmin_elev != vmax_elev:
                            self.geotiff_image_plot = self.ax.imshow(display_data, extent=tuple(self.geotiff_extent),
                                                                     cmap=cmap, origin='upper', alpha=0.5, zorder=-1,
                                                                     vmin=vmin_elev,
                                                                     vmax=vmax_elev)
                        else:
                            self.geotiff_image_plot = self.ax.imshow(display_data, extent=tuple(self.geotiff_extent),
                                                                     cmap=cmap, origin='upper', alpha=0.5, zorder=-1)

                        # Add colorbar for elevation
                        # Let matplotlib automatically adjust the axes position (like original Tkinter version)
                        self.elevation_colorbar = self.figure.colorbar(self.geotiff_image_plot, ax=self.ax,
                                                                        orientation='vertical', label='Elevation (m)',
                                                                        pad=0.02, fraction=0.1, shrink=1.0, aspect=40)
                        elev_norm = self.geotiff_image_plot.norm
                        self._label_colorbar_to_data_range(
                            self.elevation_colorbar, elev_norm.vmin, elev_norm.vmax
                        )

                    elif self.geotiff_display_mode == "hillshade_only":
                        # Hillshade only mode - no overlay, just the hillshade
                        # The hillshade is already plotted above, so we don't add any overlay
                        # Remove any existing colorbars
                        if hasattr(self, 'elevation_colorbar') and self.elevation_colorbar is not None:
                            self.elevation_colorbar.remove()
                            self.elevation_colorbar = None
                        if hasattr(self, 'slope_colorbar') and self.slope_colorbar is not None:
                            self.slope_colorbar.remove()
                            self.slope_colorbar = None

                    elif self.geotiff_display_mode == "slope":
                        # Calculate slope in degrees for overlay
                        center_lat_geotiff = (self.geotiff_extent[2] + self.geotiff_extent[3]) / 2
                        m_per_deg_lat = 111320.0
                        m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat_geotiff))

                        res_lat_deg = (self.geotiff_extent[3] - self.geotiff_extent[2]) / self.geotiff_data_array.shape[0]
                        res_lon_deg = (self.geotiff_extent[1] - self.geotiff_extent[0]) / self.geotiff_data_array.shape[1]

                        dx_m = res_lon_deg * m_per_deg_lon
                        dy_m = res_lat_deg * m_per_deg_lat

                        temp_data = np.nan_to_num(self.geotiff_data_array, nan=0.0)
                        dz_dy_grid, dz_dx_grid = np.gradient(temp_data, dy_m, dx_m)

                        slope_rad = np.arctan(np.sqrt(dz_dx_grid ** 2 + dz_dy_grid ** 2))
                        slope_degrees = np.degrees(slope_rad)
                        slope_degrees[np.isnan(self.geotiff_data_array)] = np.nan

                        max_slope_for_cmap = 30.0
                        display_data = np.clip(slope_degrees, 0, max_slope_for_cmap)

                        # Add hillshade underlay from a single direction (315, 45)
                        vert_exag = self._calculate_adaptive_vert_exag(self.geotiff_data_array, inverted=True)
                        if not getattr(self, '_vert_exag_logged_this_cycle', True):
                            if hasattr(self, 'param_notebook'):
                                current_tab = self.param_notebook.currentIndex()
                                if current_tab == 0 and hasattr(self, 'set_cal_info_text'):
                                    self.set_cal_info_text(f"Hillshade vertical exaggeration: {vert_exag:.3f}")
                                elif current_tab == 1 and hasattr(self, 'set_ref_info_text'):
                                    self.set_ref_info_text(f"Hillshade vertical exaggeration: {vert_exag:.3f}")
                                elif current_tab == 2 and hasattr(self, 'set_line_info_text'):
                                    self.set_line_info_text(f"Hillshade vertical exaggeration: {vert_exag:.3f}")
                            self._vert_exag_logged_this_cycle = True
                        ls = LightSource(azdeg=315, altdeg=45)
                        hillshade = ls.hillshade(temp_data, vert_exag=vert_exag)
                        masked_hillshade = np.ma.masked_where(np.isnan(self.geotiff_data_array), hillshade)
                        self.ax.imshow(masked_hillshade, extent=tuple(self.geotiff_extent), cmap='gray', origin='upper', alpha=0.5, zorder=-2)

                        cmap = 'plasma'
                        self.geotiff_image_plot = self.ax.imshow(display_data, extent=tuple(self.geotiff_extent),
                                                                 cmap=cmap, origin='upper', alpha=0.5,
                                                                 vmin=0, vmax=max_slope_for_cmap,
                                                                 zorder=-1)

                        self.slope_colorbar = self.figure.colorbar(self.geotiff_image_plot, ax=self.ax,
                                                                   orientation='vertical', label='Slope (degrees)',
                                                                   pad=0.02, fraction=0.1, shrink=1.0, aspect=40)

                        num_ticks = 7
                        tick_values = np.linspace(0, max_slope_for_cmap, num_ticks)
                        self.slope_colorbar.set_ticks(tick_values.tolist())

                        tick_labels = [f"{t:.0f}" for t in tick_values]
                        if np.nanmax(slope_degrees) > max_slope_for_cmap:
                            tick_labels[-1] = f"> {max_slope_for_cmap:.0f}"
                        self.slope_colorbar.set_ticklabels(tick_labels)

                else:  # slope_viz mode
                    # Calculate slope visualization (similar to above but without overlay)
                    center_lat_geotiff = (self.geotiff_extent[2] + self.geotiff_extent[3]) / 2
                    m_per_deg_lat = 111320.0
                    m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat_geotiff))

                    res_lat_deg = (self.geotiff_extent[3] - self.geotiff_extent[2]) / self.geotiff_data_array.shape[0]
                    res_lon_deg = (self.geotiff_extent[1] - self.geotiff_extent[0]) / self.geotiff_data_array.shape[1]

                    dx_m = res_lon_deg * m_per_deg_lon
                    dy_m = res_lat_deg * m_per_deg_lat

                    temp_data = np.nan_to_num(self.geotiff_data_array, nan=0.0)
                    dz_dy_grid, dz_dx_grid = np.gradient(temp_data, dy_m, dx_m)

                    slope_rad = np.arctan(np.sqrt(dz_dx_grid ** 2 + dz_dy_grid ** 2))
                    slope_degrees = np.degrees(slope_rad)
                    slope_degrees[np.isnan(self.geotiff_data_array)] = np.nan

                    max_slope_for_cmap = 30.0
                    display_slope_data = np.clip(slope_degrees, 0, max_slope_for_cmap)

                    self.geotiff_image_plot = self.ax.imshow(display_slope_data, extent=tuple(self.geotiff_extent),
                                                             cmap='inferno', origin='upper', vmin=0,
                                                             vmax=max_slope_for_cmap, zorder=-1)

                    self.slope_colorbar = self.figure.colorbar(self.geotiff_image_plot, ax=self.ax,
                                                              orientation='vertical', label='Slope (degrees)',
                                                              pad=0.02, fraction=0.1, shrink=1.0, aspect=40)

                    num_ticks = 7
                    tick_values = np.linspace(0, max_slope_for_cmap, num_ticks)
                    self.slope_colorbar.set_ticks(tick_values.tolist())

                    tick_labels = [f"{t:.0f}" for t in tick_values]
                    if np.nanmax(slope_degrees) > max_slope_for_cmap:
                        tick_labels[-1] = f"> {max_slope_for_cmap:.0f}"
                    self.slope_colorbar.set_ticklabels(tick_labels)

            # Backscatter GeoTIFF overlay (grey: low = dark, high = bright), aligned to bathymetry grid
            if (
                getattr(self, "show_backscatter_var", False)
                and getattr(self, "backscatter_raster_array", None) is not None
                and self.geotiff_data_array is not None
                and self.geotiff_extent is not None
            ):
                try:
                    bs = self.backscatter_raster_array
                    if bs.shape == self.geotiff_data_array.shape and np.any(np.isfinite(bs)):
                        plot_data = np.ma.array(bs, mask=np.isnan(bs))
                        valid = np.isfinite(bs)
                        if np.any(valid):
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
                                vmin = float(np.nanpercentile(bs[valid], low_q))
                                vmax = float(np.nanpercentile(bs[valid], high_q))
                            else:
                                vmin = float(np.nanmin(bs[valid]))
                                vmax = float(np.nanmax(bs[valid]))
                            if vmin >= vmax:
                                vmin = float(np.nanmin(bs))
                                vmax = float(np.nanmax(bs))
                            if vmin >= vmax:
                                vmax = vmin + 1e-6
                        else:
                            vmin, vmax = 0.0, 1.0
                        self.backscatter_raster_plot = self.ax.imshow(
                            plot_data,
                            extent=tuple(self.geotiff_extent),
                            origin="upper",
                            cmap="gray",
                            vmin=vmin,
                            vmax=vmax,
                            alpha=0.9,
                            zorder=0,
                            interpolation="nearest",
                        )
                except Exception as e:
                    print(f"Warning: could not plot backscatter overlay: {e}")

            # Plot contours if enabled
            if (self.geotiff_data_array is not None and self.geotiff_extent is not None and
                hasattr(self, 'show_contours_var') and self.show_contours_var):
                try:
                    # Get contour interval from entry field (check both tabs)
                    contour_interval = 200.0  # Default
                    try:
                        if hasattr(self, 'contour_interval_entry') and self.contour_interval_entry:
                            contour_interval = float(self.contour_interval_entry.text())
                        if contour_interval <= 0:
                            contour_interval = 200.0  # Default to 200 meters if invalid
                    except (ValueError, AttributeError):
                        contour_interval = 200.0  # Default to 200 meters if invalid

                    # Remove previous contour plot if it exists
                    if hasattr(self, 'contour_plot') and self.contour_plot is not None:
                        for collection in self.contour_plot.collections:
                            collection.remove()
                        self.contour_plot = None

                    # Get bathymetry data (always use elevation data, not slope)
                    bathymetry_data = self.geotiff_data_array

                    # Create coordinate grids for contour plotting
                    left, right, bottom, top = tuple(self.geotiff_extent)
                    nrows, ncols = bathymetry_data.shape
                    lon_grid = np.linspace(left, right, ncols)
                    lat_grid = np.linspace(bottom, top, nrows)
                    lon_mesh, lat_mesh = np.meshgrid(lon_grid, lat_grid)

                    # Flip data vertically because imshow uses origin='upper' (row 0 = top)
                    # but contour expects origin='lower' (row 0 = bottom)
                    bathymetry_data_flipped = np.flipud(bathymetry_data)

                    # Calculate contour levels based on data range and interval
                    valid_data = bathymetry_data[~np.isnan(bathymetry_data)]
                    if len(valid_data) > 0:
                        min_elev = np.nanmin(valid_data)
                        max_elev = np.nanmax(valid_data)

                        # Generate contour levels
                        # Start from the first level above min_elev that's a multiple of interval
                        start_level = np.ceil(min_elev / contour_interval) * contour_interval
                        end_level = np.floor(max_elev / contour_interval) * contour_interval
                        contour_levels = np.arange(start_level, end_level + contour_interval, contour_interval)

                        if len(contour_levels) > 0:
                            # Plot contours using matplotlib contour
                            # Use cyan color when in shaded slope, hillshade, or slope mode, black for shaded relief
                            if hasattr(self, 'geotiff_display_mode'):
                                contour_color = 'cyan' if (
                                    not depth_mode_bands
                                    and self.geotiff_display_mode in ["slope", "hillshade_only", "slope_viz"]
                                ) else 'black'
                            else:
                                contour_color = 'black'
                            self.contour_plot = self.ax.contour(lon_mesh, lat_mesh, bathymetry_data_flipped,
                                                                levels=contour_levels,
                                                                colors=contour_color,
                                                                linewidths=0.5,
                                                                alpha=0.7,
                                                                zorder=12)  # Above slope overlay and other features
                except Exception as e:
                    # Silently fail if contour plotting fails (e.g., invalid data, etc.)
                    if hasattr(self, 'contour_plot') and self.contour_plot is not None:
                        try:
                            for collection in self.contour_plot.collections:
                                collection.remove()
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                        self.contour_plot = None
            else:
                # Remove contours if checkbox is disabled or no GeoTIFF loaded
                if hasattr(self, 'contour_plot') and self.contour_plot is not None:
                    try:
                        for collection in self.contour_plot.collections:
                            collection.remove()
                    except Exception:
                        logger.debug("Error ignored", exc_info=True)
                    self.contour_plot = None

            # Plot slope overlay if enabled
            if (self.geotiff_data_array is not None and self.geotiff_extent is not None and
                hasattr(self, 'show_slope_overlay_var') and self.show_slope_overlay_var):
                try:
                    # Remove previous slope overlay plot if it exists
                    if hasattr(self, 'slope_overlay_image_plot') and self.slope_overlay_image_plot is not None:
                        try:
                            self.slope_overlay_image_plot.remove()
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                        self.slope_overlay_image_plot = None

                    # Calculate slope in degrees (same method as used for slope display mode)
                    center_lat_geotiff = (self.geotiff_extent[2] + self.geotiff_extent[3]) / 2
                    m_per_deg_lat = 111320.0
                    m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat_geotiff))

                    res_lat_deg = (self.geotiff_extent[3] - self.geotiff_extent[2]) / self.geotiff_data_array.shape[0]
                    res_lon_deg = (self.geotiff_extent[1] - self.geotiff_extent[0]) / self.geotiff_data_array.shape[1]

                    dx_m = res_lon_deg * m_per_deg_lon
                    dy_m = res_lat_deg * m_per_deg_lat

                    temp_data = np.nan_to_num(self.geotiff_data_array, nan=0.0)
                    dz_dy_grid, dz_dx_grid = np.gradient(temp_data, dy_m, dx_m)

                    slope_rad = np.arctan(np.sqrt(dz_dx_grid ** 2 + dz_dy_grid ** 2))
                    slope_degrees = np.degrees(slope_rad)
                    slope_degrees[np.isnan(self.geotiff_data_array)] = np.nan

                    bands = getattr(self, "slope_overlay_bands", None)
                    if not bands:
                        bands = [{
                            "min": getattr(self, "slope_overlay_min_var", 10.0),
                            "max": getattr(self, "slope_overlay_max_var", 20.0),
                            "color_hex": getattr(self, "slope_overlay_color_hex", "#00ff00"),
                        }]

                    overlay = np.zeros((slope_degrees.shape[0], slope_degrees.shape[1], 4), dtype=np.float32)
                    any_band = False
                    for band in bands:
                        try:
                            min_slope = band.get("min")
                            max_slope = band.get("max")
                            if min_slope is None or max_slope is None:
                                continue
                            min_slope = float(min_slope)
                            max_slope = float(max_slope)
                            if min_slope >= max_slope:
                                min_slope, max_slope = min(max_slope, min_slope), max(max_slope, min_slope)
                        except (TypeError, ValueError):
                            continue

                        color_hex = str(band.get("color_hex", "#00ff00") or "#00ff00").strip()
                        if not color_hex.startswith("#"):
                            color_hex = f"#{color_hex}"
                        try:
                            r = int(color_hex[1:3], 16) / 255.0
                            g = int(color_hex[3:5], 16) / 255.0
                            b = int(color_hex[5:7], 16) / 255.0
                        except Exception:
                            r, g, b = 0.0, 1.0, 0.0

                        mask = (slope_degrees >= min_slope) & (slope_degrees <= max_slope)
                        if not np.any(mask):
                            continue
                        any_band = True
                        alpha = max(
                            0.0,
                            min(1.0, float(getattr(self, "slope_overlay_opacity", 40)) / 100.0),
                        )
                        overlay[mask, 0] = r
                        overlay[mask, 1] = g
                        overlay[mask, 2] = b
                        overlay[mask, 3] = alpha

                    if any_band:
                        self.slope_overlay_image_plot = self.ax.imshow(
                            overlay,
                            extent=tuple(self.geotiff_extent),
                            origin='upper',
                            zorder=11,
                            interpolation='bilinear'
                        )
                except Exception as e:
                    # Silently fail if slope overlay plotting fails
                    if hasattr(self, 'slope_overlay_image_plot') and self.slope_overlay_image_plot is not None:
                        try:
                            self.slope_overlay_image_plot.remove()
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                        self.slope_overlay_image_plot = None
            else:
                # Remove slope overlay if checkbox is disabled or no GeoTIFF loaded
                if hasattr(self, 'slope_overlay_image_plot') and self.slope_overlay_image_plot is not None:
                    try:
                        self.slope_overlay_image_plot.remove()
                    except Exception:
                        logger.debug("Error ignored", exc_info=True)
                    self.slope_overlay_image_plot = None

            # Plot depth overlay if enabled
            if (self.geotiff_data_array is not None and self.geotiff_extent is not None and
                hasattr(self, 'show_depth_overlay_var') and self.show_depth_overlay_var):
                try:
                    if hasattr(self, 'depth_overlay_image_plot') and self.depth_overlay_image_plot is not None:
                        try:
                            self.depth_overlay_image_plot.remove()
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                        self.depth_overlay_image_plot = None

                    depth_data = self.geotiff_data_array
                    bands = getattr(self, "depth_overlay_bands", None) or []
                    overlay = np.zeros((depth_data.shape[0], depth_data.shape[1], 4), dtype=np.float32)
                    any_band = False
                    for band in bands:
                        try:
                            min_depth = band.get("min")
                            max_depth = band.get("max")
                            if min_depth is None or max_depth is None:
                                continue
                            if hasattr(self, "_depth_overlay_elevation_bounds"):
                                min_depth, max_depth = self._depth_overlay_elevation_bounds(
                                    min_depth, max_depth
                                )
                            else:
                                min_depth = float(min_depth)
                                max_depth = float(max_depth)
                                if min_depth > 0 and max_depth > 0:
                                    min_depth, max_depth = -min_depth, -max_depth
                                if min_depth > max_depth:
                                    min_depth, max_depth = max_depth, min_depth
                        except (TypeError, ValueError):
                            continue

                        color_hex = str(band.get("color_hex", "#fa8072") or "#fa8072").strip()
                        if not color_hex.startswith("#"):
                            color_hex = f"#{color_hex}"
                        try:
                            r = int(color_hex[1:3], 16) / 255.0
                            g = int(color_hex[3:5], 16) / 255.0
                            b = int(color_hex[5:7], 16) / 255.0
                        except Exception:
                            r, g, b = 0.98, 0.50, 0.45

                        mask = (
                            np.isfinite(depth_data)
                            & (depth_data >= min_depth)
                            & (depth_data <= max_depth)
                        )
                        if not np.any(mask):
                            continue
                        any_band = True
                        alpha = max(
                            0.0,
                            min(1.0, float(getattr(self, "depth_overlay_opacity", 40)) / 100.0),
                        )
                        overlay[mask, 0] = r
                        overlay[mask, 1] = g
                        overlay[mask, 2] = b
                        overlay[mask, 3] = alpha

                    if any_band:
                        self.depth_overlay_image_plot = self.ax.imshow(
                            overlay,
                            extent=tuple(self.geotiff_extent),
                            origin='upper',
                            zorder=12,
                            interpolation='bilinear'
                        )
                except Exception:
                    if hasattr(self, 'depth_overlay_image_plot') and self.depth_overlay_image_plot is not None:
                        try:
                            self.depth_overlay_image_plot.remove()
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                        self.depth_overlay_image_plot = None
            else:
                if hasattr(self, 'depth_overlay_image_plot') and self.depth_overlay_image_plot is not None:
                    try:
                        self.depth_overlay_image_plot.remove()
                    except Exception:
                        logger.debug("Error ignored", exc_info=True)
                    self.depth_overlay_image_plot = None

            # Backscatter analysis: magenta overlay for slope between Min and Max (degrees)
            if (self.geotiff_data_array is not None and self.geotiff_extent is not None and
                    getattr(self, 'backscatter_slope_areas_show_var', False)):
                try:
                    min_slope = float(getattr(self, 'backscatter_slope_min_deg', 0.0))
                    max_slope = float(getattr(self, 'backscatter_slope_max_deg', 2.0))
                    if min_slope > max_slope:
                        min_slope, max_slope = max_slope, min_slope

                    if hasattr(self, 'backscatter_slope_areas_overlay_plot') and self.backscatter_slope_areas_overlay_plot is not None:
                        try:
                            self.backscatter_slope_areas_overlay_plot.remove()
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                        self.backscatter_slope_areas_overlay_plot = None

                    center_lat_geotiff = (self.geotiff_extent[2] + self.geotiff_extent[3]) / 2
                    m_per_deg_lat = 111320.0
                    m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat_geotiff))

                    res_lat_deg = (self.geotiff_extent[3] - self.geotiff_extent[2]) / self.geotiff_data_array.shape[0]
                    res_lon_deg = (self.geotiff_extent[1] - self.geotiff_extent[0]) / self.geotiff_data_array.shape[1]

                    dx_m = res_lon_deg * m_per_deg_lon
                    dy_m = res_lat_deg * m_per_deg_lat

                    temp_data = np.nan_to_num(self.geotiff_data_array, nan=0.0)
                    dz_dy_grid, dz_dx_grid = np.gradient(temp_data, dy_m, dx_m)

                    slope_rad = np.arctan(np.sqrt(dz_dx_grid ** 2 + dz_dy_grid ** 2))
                    slope_degrees = np.degrees(slope_rad)
                    slope_degrees[np.isnan(self.geotiff_data_array)] = np.nan

                    if getattr(self, "backscatter_slope_filter_enabled_var", True):
                        mask = (slope_degrees >= min_slope) & (slope_degrees <= max_slope)
                    else:
                        mask = np.isfinite(self.geotiff_data_array)
                    if getattr(self, "backscatter_depth_filter_enabled_var", False):
                        depth_min_m = float(getattr(self, "backscatter_depth_min_m", 0.0))
                        depth_max_m = float(getattr(self, "backscatter_depth_max_m", 11000.0))
                        if depth_min_m > depth_max_m:
                            depth_min_m, depth_max_m = depth_max_m, depth_min_m
                        depth_abs = np.abs(self.geotiff_data_array)
                        depth_mask = (
                            np.isfinite(depth_abs)
                            & (depth_abs >= depth_min_m)
                            & (depth_abs <= depth_max_m)
                        )
                        mask = mask & depth_mask
                    pixel_area_m2 = abs(dx_m * dy_m)
                    if (
                        getattr(self, "backscatter_min_area_enabled_var", False)
                        and float(getattr(self, "backscatter_min_area_m2", 0.0)) > 0
                        and pixel_area_m2 > 0
                    ):
                        mask = self._backscatter_filter_slope_mask_min_area_m2(
                            mask,
                            pixel_area_m2,
                            float(self.backscatter_min_area_m2),
                        )
                    if getattr(self, "backscatter_extent_filter_enabled_var", False):
                        mw = float(getattr(self, "backscatter_min_width_m", 0.0))
                        mh = float(getattr(self, "backscatter_min_height_m", 0.0))
                        if mw > 0 or mh > 0:
                            mask = self._backscatter_filter_slope_mask_min_extent_m(
                                mask, dx_m, dy_m, mw, mh
                            )
                    overlay = np.zeros((slope_degrees.shape[0], slope_degrees.shape[1], 4), dtype=np.float32)
                    color_hex = str(getattr(self, "backscatter_slope_areas_color_hex", "#ff00ff") or "#ff00ff").strip()
                    if not color_hex.startswith("#"):
                        color_hex = f"#{color_hex}"
                    try:
                        rgb = [int(color_hex[i:i + 2], 16) / 255.0 for i in (1, 3, 5)]
                    except Exception:
                        rgb = [1.0, 0.0, 1.0]  # fallback magenta
                    overlay[mask, 0] = float(rgb[0])
                    overlay[mask, 1] = float(rgb[1])
                    overlay[mask, 2] = float(rgb[2])
                    opacity_pct = float(getattr(self, "backscatter_slope_areas_opacity_percent", 40.0))
                    alpha = max(0.0, min(1.0, opacity_pct / 100.0))
                    overlay[mask, 3] = alpha
                    overlay[~mask, 3] = 0.0

                    self.backscatter_slope_areas_overlay_plot = self.ax.imshow(
                        overlay,
                        extent=tuple(self.geotiff_extent),
                        origin='upper',
                        zorder=11.5,
                        interpolation='bilinear',
                    )
                except Exception:
                    if hasattr(self, 'backscatter_slope_areas_overlay_plot') and self.backscatter_slope_areas_overlay_plot is not None:
                        try:
                            self.backscatter_slope_areas_overlay_plot.remove()
                        except Exception:
                            logger.debug("Error ignored", exc_info=True)
                        self.backscatter_slope_areas_overlay_plot = None
            else:
                if hasattr(self, 'backscatter_slope_areas_overlay_plot') and self.backscatter_slope_areas_overlay_plot is not None:
                    try:
                        self.backscatter_slope_areas_overlay_plot.remove()
                    except Exception:
                        logger.debug("Error ignored", exc_info=True)
                    self.backscatter_slope_areas_overlay_plot = None

            # Plot main survey lines
            for i, line in enumerate(self.survey_lines_data):
                latitudes = [p[0] for p in line]
                longitudes = [p[1] for p in line]
                label = "Accuracy Line" if i == 0 else "_nolegend_"
                self._tag_line_label(
                    self.ax.plot(longitudes, latitudes, color='blue', linewidth=1.5, linestyle='-', label=label),
                    "L{0}".format(i + 1),
                )
                run_points = (
                    self._accuracy_main_run_points(i, line)
                    if hasattr(self, "_accuracy_main_run_points")
                    else None
                )
                if run_points and len(run_points) >= 3:
                    lead = run_points[0]
                    start_point = run_points[1]
                    self.ax.plot(
                        [lead[1], start_point[1]],
                        [lead[0], start_point[0]],
                        color='blue',
                        linewidth=1.5,
                        linestyle='--',
                        label='_nolegend_',
                    )
                    self.ax.annotate(
                        f'L{i+1}LI',
                        (lead[1], lead[0]),
                        xytext=(5, 5),
                        textcoords='offset points',
                        fontsize=8,
                        color='blue',
                        weight='bold',
                        bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                    )

                # For alternating lines, flip the start/end points to show survey order
                # Even lines (0, 2, 4...) use normal order, odd lines (1, 3, 5...) use flipped order
                if i % 2 == 0:  # Even lines - normal order
                    start_lon, start_lat = longitudes[0], latitudes[0]
                    end_lon, end_lat = longitudes[1], latitudes[1]
                    start_label = f'L{i+1}S'
                    end_label = f'L{i+1}E'
                else:  # Odd lines - flipped order to show zigzag survey pattern
                    start_lon, start_lat = longitudes[1], latitudes[1]
                    end_lon, end_lat = longitudes[0], latitudes[0]
                    start_label = f'L{i+1}S'
                    end_label = f'L{i+1}E'

                # Add labels for start and end points
                self.ax.annotate(start_label, (start_lon, start_lat),
                                xytext=(5, 5), textcoords='offset points',
                                fontsize=8, color='blue', weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))
                self.ax.annotate(end_label, (end_lon, end_lat),
                                xytext=(5, 5), textcoords='offset points',
                                fontsize=8, color='blue', weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))

            # Plot crossline
            if self.cross_line_data:
                latitudes = [p[0] for p in self.cross_line_data]
                longitudes = [p[1] for p in self.cross_line_data]
                self._tag_line_label(
                    self.ax.plot(longitudes, latitudes, color='navy', linestyle='-', linewidth=1.5,
                                 label='Crossline'),
                    "Crossline",
                )

                # Add labels for crossline points
                self.ax.annotate('CLS', (longitudes[0], latitudes[0]),
                                xytext=(5, 5), textcoords='offset points',
                                fontsize=8, color='navy', weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))
                self.ax.annotate('CLE', (longitudes[1], latitudes[1]),
                                xytext=(5, 5), textcoords='offset points',
                                fontsize=8, color='navy', weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))

            # Plot accuracy central point only when an accuracy plan has set it (not shared with performance central)
            acc_center = getattr(self, "accuracy_central_point_coords", (None, None))
            if (
                acc_center
                and acc_center[0] is not None
                and acc_center[1] is not None
            ):
                self.ax.plot(acc_center[1], acc_center[0], 'o', color='green', markersize=5, label='Acc Central Pt')
                self.ax.annotate('ACP', (acc_center[1], acc_center[0]),
                                xytext=(5, 5), textcoords='offset points',
                                fontsize=8, color='green', weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))

            # Plot performance central point
            perf_center = getattr(self, 'performance_central_point_coords', None)
            if perf_center and perf_center[0] is not None:
                self.ax.plot(perf_center[1], perf_center[0], 'o', color='darkorange', markersize=5, label='Perf Central Pt')
                self.ax.annotate('PCP', (perf_center[1], perf_center[0]),
                                xytext=(5, -10), textcoords='offset points',
                                fontsize=8, color='darkorange', weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))

            cal_geod = pyproj.Geod(ellps="WGS84") if pyproj is not None else None
            cal_lead_in_m = self._get_cal_lead_in_m() if hasattr(self, "_get_cal_lead_in_m") else 0.0
            build_cal_points = getattr(self, "_build_calibration_export_points", None)

            # Plot pitch line if defined
            if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
                latitudes = [p[0] for p in self.pitch_line_points]
                longitudes = [p[1] for p in self.pitch_line_points]
                self._tag_line_label(
                    self.ax.plot(longitudes, latitudes, color='red', linewidth=2.5, linestyle='-', marker='o', label='Pitch Line'),
                    "Pitch Line",
                )
                if callable(build_cal_points) and cal_lead_in_m > 0:
                    pitch_ext = build_cal_points('pitch', self.pitch_line_points, cal_geod, cal_lead_in_m)
                    if len(pitch_ext) >= 4:
                        self.ax.plot(
                            [pitch_ext[0][1], pitch_ext[1][1]],
                            [pitch_ext[0][0], pitch_ext[1][0]],
                            color='red',
                            linewidth=2.0,
                            linestyle='--',
                            label='_nolegend_',
                        )
                        self.ax.plot(
                            [pitch_ext[2][1], pitch_ext[3][1]],
                            [pitch_ext[2][0], pitch_ext[3][0]],
                            color='red',
                            linewidth=2.0,
                            linestyle='--',
                            label='_nolegend_',
                        )
                        self.ax.plot(pitch_ext[0][1], pitch_ext[0][0], marker='o', color='red', markersize=5, linestyle='None', label='_nolegend_')
                        self.ax.plot(pitch_ext[3][1], pitch_ext[3][0], marker='o', color='red', markersize=5, linestyle='None', label='_nolegend_')
                        self.ax.annotate(
                            'PLLI',
                            (pitch_ext[0][1], pitch_ext[0][0]),
                            xytext=(5, 5),
                            textcoords='offset points',
                            fontsize=8,
                            color='red',
                            weight='bold',
                            bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                        )
                        self.ax.annotate(
                            'PLLO',
                            (pitch_ext[3][1], pitch_ext[3][0]),
                            xytext=(5, 5),
                            textcoords='offset points',
                            fontsize=8,
                            color='red',
                            weight='bold',
                            bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                        )

                # Add labels for pitch line points
                self.ax.annotate('PLS', (longitudes[0], latitudes[0]),
                                xytext=(5, 5), textcoords='offset points',
                                fontsize=8, color='red', weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))
                self.ax.annotate('PLE', (longitudes[1], latitudes[1]),
                                xytext=(5, 5), textcoords='offset points',
                                fontsize=8, color='red', weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))

            # Plot roll line if defined
            if hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2:
                latitudes = [p[0] for p in self.roll_line_points]
                longitudes = [p[1] for p in self.roll_line_points]
                self._tag_line_label(
                    self.ax.plot(longitudes, latitudes, color='purple', linewidth=2.5, linestyle='-', marker='o', label='Roll'),
                    "Roll",
                )
                if callable(build_cal_points) and cal_lead_in_m > 0:
                    roll_ext = build_cal_points('roll', self.roll_line_points, cal_geod, cal_lead_in_m)
                    if len(roll_ext) >= 4:
                        self.ax.plot(
                            [roll_ext[0][1], roll_ext[1][1]],
                            [roll_ext[0][0], roll_ext[1][0]],
                            color='purple',
                            linewidth=2.0,
                            linestyle='--',
                            label='_nolegend_',
                        )
                        self.ax.plot(
                            [roll_ext[2][1], roll_ext[3][1]],
                            [roll_ext[2][0], roll_ext[3][0]],
                            color='purple',
                            linewidth=2.0,
                            linestyle='--',
                            label='_nolegend_',
                        )
                        self.ax.plot(roll_ext[0][1], roll_ext[0][0], marker='o', color='purple', markersize=5, linestyle='None', label='_nolegend_')
                        self.ax.plot(roll_ext[3][1], roll_ext[3][0], marker='o', color='purple', markersize=5, linestyle='None', label='_nolegend_')
                        self.ax.annotate(
                            'RLLI',
                            (roll_ext[0][1], roll_ext[0][0]),
                            xytext=(5, 5),
                            textcoords='offset points',
                            fontsize=8,
                            color='purple',
                            weight='bold',
                            bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                        )
                        self.ax.annotate(
                            'RLLO',
                            (roll_ext[3][1], roll_ext[3][0]),
                            xytext=(5, 5),
                            textcoords='offset points',
                            fontsize=8,
                            color='purple',
                            weight='bold',
                            bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                        )

                # Add labels for roll line points
                self.ax.annotate('RLS', (longitudes[0], latitudes[0]),
                                xytext=(5, 5), textcoords='offset points',
                                fontsize=8, color='purple', weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))
                self.ax.annotate('RLE', (longitudes[1], latitudes[1]),
                                xytext=(5, 5), textcoords='offset points',
                                fontsize=8, color='purple', weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))

            # Plot heading lines if present
            if hasattr(self, 'heading_lines') and len(self.heading_lines) == 2:
                for i, line in enumerate(self.heading_lines):
                    latitudes = [p[0] for p in line]
                    longitudes = [p[1] for p in line]
                    label = 'Heading1' if i == 0 else 'Heading2'
                    heading_color = 'darkgreen' if i == 0 else 'deeppink'
                    self._tag_line_label(
                        self.ax.plot(longitudes, latitudes, color=heading_color, linewidth=2, linestyle='-', marker='x', label=label),
                        label,
                    )
                    if callable(build_cal_points) and cal_lead_in_m > 0:
                        heading_key = 'heading1' if i == 0 else 'heading2'
                        heading_ext = build_cal_points(heading_key, line, cal_geod, cal_lead_in_m)
                        if len(heading_ext) >= 3:
                            self.ax.plot(
                                [heading_ext[0][1], heading_ext[1][1]],
                                [heading_ext[0][0], heading_ext[1][0]],
                                color=heading_color,
                                linewidth=1.8,
                                linestyle='--',
                                label='_nolegend_',
                            )
                            li_label = 'H1LI' if i == 0 else 'H2LI'
                            self.ax.plot(heading_ext[0][1], heading_ext[0][0], marker='x', color=heading_color, markersize=6, linestyle='None', label='_nolegend_')
                            self.ax.annotate(
                                li_label,
                                (heading_ext[0][1], heading_ext[0][0]),
                                xytext=(5, 5),
                                textcoords='offset points',
                                fontsize=8,
                                color=heading_color,
                                weight='bold',
                                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                            )

                    # Add labels for heading line points
                    prefix = 'H1' if i == 0 else 'H2'
                    self.ax.annotate(f'{prefix}S', (longitudes[0], latitudes[0]),
                                    xytext=(5, 5), textcoords='offset points',
                                    fontsize=8, color=heading_color, weight='bold',
                                    bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))
                    self.ax.annotate(f'{prefix}E', (longitudes[1], latitudes[1]),
                                    xytext=(5, 5), textcoords='offset points',
                                    fontsize=8, color=heading_color, weight='bold',
                                    bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))

            # Plot performance test lines if present
            if hasattr(self, 'performance_test_lines_data') and len(self.performance_test_lines_data) == 4:
                perf_colors = ['sienna', 'sienna', 'sienna', 'sienna']
                for i, line in enumerate(self.performance_test_lines_data):
                    latitudes = [p[0] for p in line]
                    longitudes = [p[1] for p in line]
                    label = 'Perf Lines' if i == 0 else "_nolegend_"
                    self._tag_line_label(
                        self.ax.plot(
                            longitudes,
                            latitudes,
                            color=perf_colors[i],
                            linewidth=2.0 if i == 0 else 1.6,
                            linestyle='-',
                            marker='o',
                            markersize=3,
                            label=label,
                        ),
                        "P{0}".format(i + 1),
                    )
                    self.ax.annotate(
                        f'P{i + 1}S',
                        (longitudes[0], latitudes[0]),
                        xytext=(5, 5),
                        textcoords='offset points',
                        fontsize=8,
                        color=perf_colors[i],
                        weight='bold',
                        bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                    )
                    self.ax.annotate(
                        f'P{i + 1}E',
                        (longitudes[1], latitudes[1]),
                        xytext=(5, 5),
                        textcoords='offset points',
                        fontsize=8,
                        color=perf_colors[i],
                        weight='bold',
                        bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                    )

            # Plot performance BIST collection segments if present
            if hasattr(self, 'performance_bist_segments_data') and len(self.performance_bist_segments_data) > 0:
                for i, segment in enumerate(self.performance_bist_segments_data):
                    latitudes = [p[0] for p in segment]
                    longitudes = [p[1] for p in segment]
                    label = 'BIST Collection' if i == 0 else "_nolegend_"
                    self._tag_line_label(
                        self.ax.plot(
                            longitudes,
                            latitudes,
                            color='gold',
                            linewidth=2.0,
                            linestyle='-',
                            marker='o',
                            markersize=3,
                            label=label,
                            zorder=14,
                        ),
                        "B{0}".format(i + 1),
                    )
                    self.ax.annotate(
                        f'B{i + 1}S',
                        (longitudes[0], latitudes[0]),
                        xytext=(5, 5),
                        textcoords='offset points',
                        fontsize=8,
                        color='goldenrod',
                        weight='bold',
                        bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                    )
                    self.ax.annotate(
                        f'B{i + 1}E',
                        (longitudes[1], latitudes[1]),
                        xytext=(5, 5),
                        textcoords='offset points',
                        fontsize=8,
                        color='goldenrod',
                        weight='bold',
                        bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                    )

            # Plot ADCP calibration circles if present
            if hasattr(self, 'adcp_circle1_center') and self.adcp_circle1_center is not None:
                c1c = self.adcp_circle1_center
                if not getattr(self, 'adcp_circle1_segments', None):
                    preview = getattr(self, '_adcp_preview_circle_vertices', None)
                    if callable(preview) and getattr(self, 'adcp_circle1_start', None) is None:
                        verts = preview(c1c, clockwise=True)
                        if len(verts) >= 2:
                            self._tag_line_label(
                                self.ax.plot(
                                    [p[1] for p in verts] + [verts[0][1]],
                                    [p[0] for p in verts] + [verts[0][0]],
                                    color='dodgerblue',
                                    linewidth=1.2,
                                    linestyle=':',
                                    label='ADCP Circle 1 (preview)',
                                ),
                                "ADCP Circle 1",
                            )
                self.ax.plot(c1c[1], c1c[0], marker='+', color='dodgerblue', markersize=10, linestyle='None', label='_nolegend_')
                if getattr(self, 'adcp_circle1_start', None) is not None:
                    s = self.adcp_circle1_start
                    self.ax.plot(s[1], s[0], marker='o', color='dodgerblue', markersize=5, linestyle='None', label='_nolegend_')
                    self.ax.annotate(
                        'C1S',
                        (s[1], s[0]),
                        xytext=(5, 5),
                        textcoords='offset points',
                        fontsize=8,
                        color='dodgerblue',
                        weight='bold',
                        bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                    )
            if hasattr(self, 'adcp_circle1_segments') and len(self.adcp_circle1_segments) == 36:
                for i, seg in enumerate(self.adcp_circle1_segments):
                    lats = [p[0] for p in seg]
                    lons = [p[1] for p in seg]
                    label = 'ADCP Circle 1' if i == 0 else '_nolegend_'
                    plotted = self.ax.plot(lons, lats, color='dodgerblue', linewidth=2.0, linestyle='-', label=label)
                    if i == 0:
                        self._tag_line_label(plotted, "ADCP Circle 1")

            if hasattr(self, 'adcp_circle2_center') and self.adcp_circle2_center is not None:
                c2c = self.adcp_circle2_center
                if not getattr(self, 'adcp_circle2_segments', None):
                    preview = getattr(self, '_adcp_preview_circle_vertices', None)
                    if callable(preview) and getattr(self, 'adcp_circle2_start', None) is None:
                        verts = preview(c2c, clockwise=False)
                        if len(verts) >= 2:
                            self._tag_line_label(
                                self.ax.plot(
                                    [p[1] for p in verts] + [verts[0][1]],
                                    [p[0] for p in verts] + [verts[0][0]],
                                    color='darkorange',
                                    linewidth=1.2,
                                    linestyle=':',
                                    label='ADCP Circle 2 (preview)',
                                ),
                                "ADCP Circle 2",
                            )
                self.ax.plot(c2c[1], c2c[0], marker='+', color='darkorange', markersize=10, linestyle='None', label='_nolegend_')
                if getattr(self, 'adcp_circle2_start', None) is not None:
                    s = self.adcp_circle2_start
                    self.ax.plot(s[1], s[0], marker='o', color='darkorange', markersize=5, linestyle='None', label='_nolegend_')
                    self.ax.annotate(
                        'C2S',
                        (s[1], s[0]),
                        xytext=(5, 5),
                        textcoords='offset points',
                        fontsize=8,
                        color='darkorange',
                        weight='bold',
                        bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7),
                    )
            if hasattr(self, 'adcp_circle2_segments') and len(self.adcp_circle2_segments) == 36:
                for i, seg in enumerate(self.adcp_circle2_segments):
                    lats = [p[0] for p in seg]
                    lons = [p[1] for p in seg]
                    label = 'ADCP Circle 2' if i == 0 else '_nolegend_'
                    plotted = self.ax.plot(lons, lats, color='darkorange', linewidth=2.0, linestyle='-', label=label)
                    if i == 0:
                        self._tag_line_label(plotted, "ADCP Circle 2")

            # --- Plot the drawn line in Line Planning tab if it exists ---
            if hasattr(self, 'line_planning_points') and len(self.line_planning_points) >= 2:
                points = self.line_planning_points
                lats = [p[0] for p in points]
                lons = [p[1] for p in points]
                self.ax.plot(lons, lats, color='orange', linewidth=0, marker='o', label='_nolegend_')
                for i in range(len(points) - 1):
                    lat1, lon1 = points[i]
                    lat2, lon2 = points[i + 1]
                    self._tag_line_label(
                        self.ax.plot(
                            [lon1, lon2],
                            [lat1, lat2],
                            color='orange',
                            linewidth=2,
                            label='Line Planning' if i == 0 else '_nolegend_',
                        ),
                        "LS{0}".format(i + 1),
                    )

                # Add labels for line planning waypoints
                for i, (lon, lat) in enumerate(zip(lons, lats)):
                    self.ax.annotate(f'WP{i+1}', (lon, lat),
                                    xytext=(5, 5), textcoords='offset points',
                                    fontsize=8, color='orange', weight='bold',
                                    bbox=dict(boxstyle='round,pad=0.2', facecolor='white', alpha=0.7))

            if hasattr(self, "_plot_survey_mapping_lines"):
                self._plot_survey_mapping_lines()

            # Standard plot elements
            self.ax.set_xlabel("Longitude")
            self.ax.set_ylabel("Latitude")
            self.ax.set_title("Survey Plan")
            self.ax.grid(True)

            # Format axis tick labels as DDM (degrees-decimal minutes)
            self.ax.xaxis.set_major_formatter(
                FuncFormatter(lambda x, _: decimal_degrees_to_ddm(x, is_latitude=False))
            )
            self.ax.yaxis.set_major_formatter(
                FuncFormatter(lambda y, _: decimal_degrees_to_ddm(y, is_latitude=True))
            )

            # Calculate aspect ratio based on center latitude for equal scaling
            # Longitude degrees get shorter as you move away from equator
            # Aspect ratio = 1 / cos(latitude) to maintain equal distance scaling
            try:
                # Get initial limits for center calculation
                xlim = self.ax.get_xlim()
                ylim = self.ax.get_ylim()
                center_lat = (ylim[0] + ylim[1]) / 2.0
                center_x = (xlim[0] + xlim[1]) / 2.0
                center_y = (ylim[0] + ylim[1]) / 2.0

                # Convert to radians and calculate aspect ratio
                center_lat_rad = np.radians(center_lat)
                aspect_ratio = 1.0 / np.cos(center_lat_rad)
                # Clamp aspect ratio to reasonable bounds to avoid extreme values at poles
                aspect_ratio = np.clip(aspect_ratio, 0.1, 10.0)

                # Get figure size
                fig_width, fig_height = self.figure.get_size_inches()
                # Use subplot_adjust margins: left=0.085, right=0.99, top=0.95, bottom=0.08
                # This gives us the actual plotable area
                plot_width = fig_width * (0.99 - 0.085)  # right - left
                plot_height = fig_height * (0.95 - 0.08)  # top - bottom
                figure_aspect = plot_width / plot_height

                # Calculate current data extent
                data_width = xlim[1] - xlim[0]
                data_height = ylim[1] - ylim[0]

                # Calculate how the data would display with the geographic aspect ratio
                # With aspect_ratio applied, longitude is stretched, so display aspect is:
                data_display_aspect = (data_width * aspect_ratio) / data_height

                # Only adjust limits to fill the figure if we're not preserving user's zoom level
                # When preserve_view_limits=True, skip this adjustment to maintain user's zoom
                if not preserve_view_limits:
                    # Adjust limits to fill the figure while maintaining geographic aspect
                    if data_display_aspect > figure_aspect:
                        # Data would appear wider than figure - expand height (latitude) to fill
                        new_height = (data_width * aspect_ratio) / figure_aspect
                        ylim_new = (center_y - new_height / 2.0, center_y + new_height / 2.0)
                        self.ax.set_ylim(ylim_new)
                        # Update xlim to match the new center in case it shifted
                        self.ax.set_xlim(xlim)
                    elif data_display_aspect < figure_aspect:
                        # Data would appear taller than figure - expand width (longitude) to fill
                        new_width = (data_height * figure_aspect) / aspect_ratio
                        xlim_new = (center_x - new_width / 2.0, center_x + new_width / 2.0)
                        self.ax.set_xlim(xlim_new)
                        # Update ylim to match the new center in case it shifted
                        self.ax.set_ylim(ylim)
                    # If equal, no adjustment needed

                # datalim aspect changes the data window to fit the axes, and a later
                # set_xlim is ignored. While the user is keeping their zoom, leave the
                # limits alone so the visible map does not jump.
                if preserve_view_limits and 'preserved_xlim' in locals() and preserved_xlim is not None:
                    self.ax.set_aspect('auto')
                    self.ax.set_xlim(preserved_xlim)
                    self.ax.set_ylim(preserved_ylim)
                else:
                    self.ax.set_aspect(aspect_ratio, adjustable='datalim')

            except Exception:
                # Fallback to auto if calculation fails
                self.ax.set_aspect('auto')

            # Plot EEZ overlay just above bathymetry and below most other layers.
            if hasattr(self, 'show_eez_var') and self.show_eez_var:
                self._load_and_plot_eez(force_reload=True)

            # Plot NOAA ENC Charts overlay if enabled (plot last so it overlays everything)
            if hasattr(self, 'show_noaa_charts_var') and self.show_noaa_charts_var:
                self._load_and_plot_noaa_charts(force_reload=True)

            # Plot user-loaded shapefile visualization overlay.
            shapefile_overlays = getattr(self, 'visualization_shapefile_geometries', [])
            for overlay_geom in shapefile_overlays:
                geom_type = overlay_geom.get("type")
                coords = overlay_geom.get("coords", [])
                if geom_type == "point":
                    if len(coords) < 1:
                        continue
                    point_lon, point_lat = coords[0][0], coords[0][1]
                    self.ax.plot(
                        point_lon,
                        point_lat,
                        marker='o',
                        color='black',
                        markersize=7,
                        linestyle='None',
                        zorder=30,
                    )
                    continue
                if len(coords) < 2:
                    continue
                lons = [pt[0] for pt in coords]
                lats = [pt[1] for pt in coords]
                self.ax.plot(
                    lons,
                    lats,
                    color='black',
                    linewidth=3.0,
                    linestyle='-',
                    zorder=30,
                )

            # Plot saved Backscatter statistics area (cyan dashed outline) if present.
            box_vertices = getattr(self, "backscatter_box_vertices", None)
            if box_vertices is not None and len(box_vertices) == 4:
                self.backscatter_box_patch = Polygon(
                    box_vertices,
                    closed=True,
                    fill=False,
                    edgecolor="cyan",
                    linewidth=2.0,
                    linestyle="--",
                    zorder=40,
                )
                self.ax.add_patch(self.backscatter_box_patch)

            # Plot saved Backscatter normalization centerline (solid cyan) if present.
            extended_centerline = None
            if hasattr(self, "_get_backscatter_centerline_with_lead_in"):
                extended_centerline = self._get_backscatter_centerline_with_lead_in()
            if extended_centerline and len(extended_centerline) == 2:
                (a_lat, a_lon), (b_lat, b_lon) = extended_centerline
                self.backscatter_box_centerline_line = self._tag_line_label(
                    self.ax.plot(
                        [a_lon, b_lon],
                        [a_lat, b_lat],
                        color="cyan",
                        linewidth=2.0,
                        linestyle="-",
                        zorder=41,
                    ),
                    "Backscatter",
                )
                # Label backscatter waypoints on-map: Lead-in, Start, End, Lead-out.
                try:
                    stats = self._calculate_backscatter_line_statistics() if hasattr(self, "_calculate_backscatter_line_statistics") else None
                    line_waypoints = stats.get("line_waypoints", []) if isinstance(stats, dict) else []
                    if len(line_waypoints) == 4:
                        waypoint_labels = ["BS1LI", "BS1S", "BS1E", "BS1LO"]
                        for label, (wp_lat, wp_lon) in zip(waypoint_labels, line_waypoints):
                            self.ax.plot(
                                wp_lon,
                                wp_lat,
                                marker="o",
                                color="cyan",
                                markersize=5,
                                linestyle="None",
                                zorder=42,
                            )
                            self.ax.annotate(
                                label,
                                (wp_lon, wp_lat),
                                textcoords="offset points",
                                xytext=(5, 5),
                                ha="left",
                                va="bottom",
                                fontsize=8,
                                color="black",
                                bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.75),
                                zorder=43,
                            )
                except Exception:
                    logger.debug("Error ignored", exc_info=True)

            self._draw_all_travel_direction_arrows()

            # Draw legend after all overlays so it sits above every layer.
            handles, labels = self.ax.get_legend_handles_labels()
            if handles and any(label and not label.startswith('_') for label in labels):
                legend = self.ax.legend()
                if legend is not None:
                    legend.set_zorder(1000)
            else:
                if self.ax.get_legend() is not None:
                    self.ax.get_legend().remove()

            if hasattr(self, "_connect_map_axis_callbacks"):
                self._connect_map_axis_callbacks()

            if hasattr(self, "_update_shared_survey_io_ui"):
                self._update_shared_survey_io_ui()

            self._apply_point_label_visibility()
            self._refresh_line_label_artists()
            if hasattr(self, "_apply_visible_depth_range"):
                self._apply_visible_depth_range()
            # The on-screen map is the MapLibre picture. Drawing the hidden
            # matplotlib canvas here only repeats that work.
            if getattr(self, "map_view", None) is None:
                self.canvas.draw_idle()
            self._sync_maplibre_plan(fit=not preserve_view_limits, terrain=True)
            if (
                hasattr(self, "_draw_current_profile")
                and hasattr(self, "_survey_tab_is_current")
                and self._survey_tab_is_current()
                and not getattr(self, "_drawing_survey_profile", False)
            ):
                self._drawing_survey_profile = True
                try:
                    self._draw_current_profile()
                    profile_canvas = getattr(self, "profile_canvas", None)
                    if profile_canvas is not None:
                        profile_canvas.draw()
                except Exception:
                    traceback.print_exc()
                finally:
                    self._drawing_survey_profile = False

        except Exception as e:
            print(f"Error in _plot_survey_plan: {str(e)}")
            traceback.print_exc()
            self._show_message("error", "Plot Error", f"Failed to generate plot: {str(e)}")
            # Attempt to recover by reinitializing the plot
            self._clear_plot(full_clear=True)
            self.ax = self.figure.add_subplot(111)
            self.figure.subplots_adjust(left=0.085, right=0.99, top=0.95, bottom=0.08)
            self.canvas.draw_idle()
            self._sync_maplibre_plan(fit=not preserve_view_limits, terrain=True)

    def _clear_plot(self, full_clear=True):
        """Clear the plot and optionally reset all data."""
        # Clear the axes
        if self.ax:
            self.ax.clear()

        # Reset to fixed plot limits
        self.current_xlim = self.fixed_xlim
        self.current_ylim = self.fixed_ylim
        self.ax.set_xlim(self.current_xlim)
        self.ax.set_ylim(self.current_ylim)

        # Reset accuracy / survey plan data (always)
        self.survey_lines_data = []
        self.cross_line_data = []
        self.central_point_coords = (None, None)
        self.accuracy_central_point_coords = (None, None)

        # Performance test lines: only clear on full clear (e.g. remove GeoTIFF).
        # Partial clear is used by _generate_and_plot; keep performance overlay visible with accuracy plan.
        if full_clear:
            self.performance_central_point_coords = (None, None)
            if hasattr(self, 'performance_test_lines_data'):
                self.performance_test_lines_data = []
            if hasattr(self, 'performance_bist_segments_data'):
                self.performance_bist_segments_data = []
            if hasattr(self, 'performance_profile_line'):
                self.performance_profile_line = []

        # Clear GeoTIFF related data only if full_clear is True
        if full_clear:
            if self.geotiff_dataset_original:
                self.geotiff_dataset_original.close()
                self.geotiff_dataset_original = None
            self._profile_grid_cache = None
            if hasattr(self, 'current_geotiff_path'):
                self.current_geotiff_path = None
            self.current_geotiff_bathy_source_tag = None
            self.geotiff_data_array = None
            self.geotiff_extent = None
            self.geotiff_original_extent = None
            self.initial_geotiff_xlim = None
            self.initial_geotiff_ylim = None
            self.geotiff_image_plot = None
            self.geotiff_hillshade_plot = None
            self.depth_mode_image_plot = None
            self.slope_overlay_image_plot = None
            self.depth_overlay_image_plot = None
            self.backscatter_slope_areas_overlay_plot = None
            self.backscatter_raster_plot = None
            self.contour_plot = None
            # Robustly remove colorbars
            self._remove_colorbar('slope_colorbar')
            self._remove_colorbar('elevation_colorbar')

            # Restored: geotiff_display_mode reset
            self.geotiff_display_mode = "elevation_dyn"
            self.show_depth_modes_var = False
            self.depth_mode_system_var = DEPTH_MODE_NONE_LABEL
            # Update combo box if it exists
            if hasattr(self, 'elevation_slope_combo'):
                self._update_display_mode_combo()

            self.hillshade_vs_slope_viz_mode = "hillshade"

            # Reset transformers
            self.geotiff_to_wgs84_transformer = None
            self.wgs84_to_geotiff_transformer = None

            self.backscatter_geotiff_path = None
            self.backscatter_raster_array = None
            self.backscatter_raster_bands = []
            self.backscatter_is_rgb = False
            self.backscatter_selected_band = 1
            self.show_backscatter_var = False
            self.backscatter_box_draw_mode = False
            self.backscatter_box_edit_width_mode = False
            if hasattr(self, "_stop_backscatter_move_waypoints_mode"):
                self._stop_backscatter_move_waypoints_mode(redraw=False)
            self.backscatter_box_stage = 0
            self.backscatter_box_centerline = None
            self.backscatter_box_width_point = None
            self.backscatter_box_vertices = None
            self.backscatter_box_half_width_m = None
            self.backscatter_box_patch = None
            self.backscatter_box_centerline_line = None
            self.backscatter_box_stats = None
            if hasattr(self, "show_backscatter_checkbox"):
                self.show_backscatter_checkbox.blockSignals(True)
                self.show_backscatter_checkbox.setChecked(False)
                self.show_backscatter_checkbox.blockSignals(False)
            if hasattr(self, "_set_backscatter_band_controls_visibility"):
                self._set_backscatter_band_controls_visibility(False)
            if hasattr(self, "backscatter_draw_box_btn"):
                self.backscatter_draw_box_btn.blockSignals(True)
                self.backscatter_draw_box_btn.setChecked(False)
                self.backscatter_draw_box_btn.blockSignals(False)
            if hasattr(self, "backscatter_edit_width_btn"):
                self.backscatter_edit_width_btn.blockSignals(True)
                self.backscatter_edit_width_btn.setChecked(False)
                self.backscatter_edit_width_btn.blockSignals(False)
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

            # Disable Remove GeoTIFF, Pick Center, and Zoom to GeoTIFF buttons
            if hasattr(self, 'remove_geotiff_btn'):
                self.remove_geotiff_btn.setEnabled(False)
            if hasattr(self, 'pick_center_btn'):
                self.pick_center_btn.setEnabled(False)
                self.pick_center_btn.setStyleSheet("")  # Reset to normal style when GeoTIFF is removed
            if hasattr(self, 'performance_pick_center_btn'):
                self.performance_pick_center_btn.setEnabled(False)
                self.performance_pick_center_btn.setStyleSheet("")
            if hasattr(self, '_adcp_set_pick_mode'):
                self._adcp_set_pick_mode(None)
            if hasattr(self, 'adcp_pick_circle1_center_btn'):
                self.adcp_pick_circle1_center_btn.setEnabled(False)
                self.adcp_pick_circle1_center_btn.setStyleSheet("")
            if hasattr(self, '_update_adcp_button_states'):
                self._update_adcp_button_states()
            if hasattr(self, 'zoom_to_geotiff_btn'):
                self.zoom_to_geotiff_btn.setEnabled(False)
            # Reset "Start Drawing Line" button to normal style when GeoTIFF is removed
            if hasattr(self, 'line_start_draw_btn'):
                self.line_start_draw_btn.setStyleSheet("")
            # Reset Load GeoTIFF button to orange and bold when GeoTIFF is removed
            if hasattr(self, 'load_geotiff_btn'):
                self.load_geotiff_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")

        if full_clear:
            self.topography_hillshade_plot = None
            self.topography_image_plot = None
            if (
                getattr(self, "topography_data_array", None) is not None
                and not getattr(self, "_plotting_survey_plan", False)
            ):
                self._plot_survey_plan(preserve_view_limits=False)
            else:
                self._show_map_planning_placeholder()
            if hasattr(self, "_show_profile_planning_placeholder"):
                self._show_profile_planning_placeholder()
            if hasattr(self, "_update_shared_survey_io_ui"):
                self._update_shared_survey_io_ui()
            return

        # Reset plot elements
        if self.ax:
            self.ax.set_xlabel("")
            self.ax.set_ylabel("")
            self.ax.set_title("")
            if self.ax.legend_ is not None:  # Check if legend exists before trying to remove
                self.ax.legend().remove()

        # Redraw the canvas
        if hasattr(self, 'canvas'):
            self.canvas.draw_idle()

        # Also clear the crossline elevation profile
        self._draw_crossline_profile()

    def _clear_reference_plan(self):
        """Remove only the reference plan (survey lines, crossline, central point). Keeps GeoTIFF and other data."""
        self.survey_lines_data = []
        self.cross_line_data = []
        self.central_point_coords = (None, None)
        self.accuracy_central_point_coords = (None, None)
        self._plot_survey_plan(preserve_view_limits=True)
        self._draw_crossline_profile()

    def _clear_calibration_plan(self):
        """Remove only the calibration lines (pitch line, roll line, heading lines). Keeps GeoTIFF and other data."""
        if hasattr(self, 'pitch_line_points'):
            self.pitch_line_points = []
        if hasattr(self, 'roll_line_points'):
            self.roll_line_points = []
        if hasattr(self, 'heading_lines'):
            self.heading_lines = []
        # Exit edit modes so UI state is clean
        if hasattr(self, 'edit_pitch_line_mode'):
            self.edit_pitch_line_mode = False
        if hasattr(self, 'edit_roll_line_mode'):
            self.edit_roll_line_mode = False
        self._plot_survey_plan(preserve_view_limits=True)
        if hasattr(self, '_draw_current_profile'):
            self._draw_current_profile()
        elif hasattr(self, '_draw_pitch_line_profile'):
            self._draw_pitch_line_profile()
        if hasattr(self, "_update_pitch_line_button_states"):
            self._update_pitch_line_button_states()
        if hasattr(self, "_update_roll_line_button_states"):
            self._update_roll_line_button_states()
