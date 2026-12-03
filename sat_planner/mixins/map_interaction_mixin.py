"""
Map interaction: plot click, scroll zoom, middle-button pan, zoom-to helpers, pick center.
_on_plot_click, _on_scroll, _on_middle_*, _zoom_to_*, _toggle_pick_center_mode.
"""
import logging
import traceback

import numpy as np
from PyQt6.QtCore import Qt, QTimer
from PyQt6.QtGui import QColor, QCursor, QPainter, QPen, QPixmap

from sat_planner.constants import GEOSPATIAL_LIBS_AVAILABLE, pyproj, rowcol
from sat_planner.utils_geo import decimal_degrees_to_ddm


logger = logging.getLogger(__name__)


class _MapLibreEvent:
    """Pointer event from the MapLibre page, shaped like a matplotlib mouse event."""

    def __init__(self, ax, lon, lat, button=1):
        self.from_maplibre = True
        self.inaxes = ax
        self.xdata = lon
        self.ydata = lat
        self.x = 0
        self.y = 0
        self.button = button
        self.dblclick = False
        self.step = 0
        self.key = None


class _MapPickEvent:
    """Pick event aimed at a waypoint handle, shaped like matplotlib's pick event."""

    def __init__(self, artist, mouseevent):
        self.artist = artist
        self.mouseevent = mouseevent


class MapInteractionMixin:
    """Mixin for map interaction: click, scroll, pan, zoom-to, pick center."""

    def _main_map_click_lonlat(self, event):
        """Return (lon, lat) in the current main map axes, or (None, None).

        ``_plot_survey_plan`` does ``figure.clear()`` and replaces ``self.ax``. Matplotlib can
        still deliver ``button_press_event`` with ``event.inaxes`` pointing at the old axes (or
        ``None``) while ``motion_notify_event`` tracks the new axes — so relying on ``inaxes`` /
        ``xdata`` alone drops clicks even though the cyan preview (motion on ``self.ax``) works.
        """
        if getattr(event, "from_maplibre", False):
            lon = getattr(event, "xdata", None)
            lat = getattr(event, "ydata", None)
            if lon is None or lat is None:
                return None, None
            return float(lon), float(lat)
        ax = getattr(self, "ax", None)
        if ax is None or event.x is None or event.y is None:
            return None, None
        try:
            if not ax.contains(event)[0]:
                return None, None
            lon, lat = ax.transData.inverted().transform((event.x, event.y))
            return float(lon), float(lat)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return None, None

    @staticmethod
    def _approx_map_distance_m(lat0, lon0, lat1, lon1):
        """Chord length in meters using the same local degree→meter scaling as the oriented box."""
        center_lat = (lat0 + lat1) * 0.5
        m_per_deg_lat = 111320.0
        m_per_deg_lon = 111320.0 * np.cos(np.radians(center_lat))
        if abs(m_per_deg_lon) < 1e-6:
            return 0.0
        dx = (lon1 - lon0) * m_per_deg_lon
        dy = (lat1 - lat0) * m_per_deg_lat
        return float(np.hypot(dx, dy))

    @staticmethod
    def _format_distance_triplet(distance_m):
        """Format a distance in meters, kilometers, and nautical miles."""
        km = distance_m / 1000.0
        nm = distance_m / 1852.0
        return f"{distance_m:,.1f} m | {km:,.3f} km | {nm:,.3f} nm"

    def _set_backscatter_draw_tooltip(self, centerline_m=None, width_m=None):
        """Show/update tooltip text for backscatter centerline/width drawing."""
        lines = ["Backscatter Area Planning"]
        if centerline_m is not None and np.isfinite(centerline_m):
            lines.append(f"Centerline: {self._format_distance_triplet(centerline_m)}")
        if width_m is not None and np.isfinite(width_m):
            lines.append(f"Width: {self._format_distance_triplet(width_m)}")
        if centerline_m is None and width_m is None:
            lines.append("Click first centerline point.")
        text = "\n".join(lines)
        if hasattr(self, "backscatter_draw_info_text") and self.backscatter_draw_info_text is not None:
            self.backscatter_draw_info_text.set_text(text)
            self.backscatter_draw_info_text.set_visible(True)
        else:
            self.backscatter_draw_info_text = self.ax.text(
                0.02, 0.86, text,
                transform=self.ax.transAxes,
                fontsize=9,
                va='top',
                ha='left',
                bbox=dict(boxstyle='round', facecolor='lightcyan', alpha=0.85),
                zorder=41,
            )

    def _clear_backscatter_draw_tooltip(self):
        """Hide and clear backscatter draw tooltip text."""
        if hasattr(self, "backscatter_draw_info_text") and self.backscatter_draw_info_text is not None:
            self.backscatter_draw_info_text.set_visible(False)
            self.backscatter_draw_info_text = None

    def _save_map_display_snapshot(self):
        """Capture the map, then save a PNG or copy the picture to the clipboard."""
        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "capture_png"):
            self._show_message("warning", "Save Map", "The map is not ready to capture.")
            return
        # The page answers later; a second click while it works is ignored.
        view.capture_png(self._finish_map_display_snapshot)

    def _finish_map_display_snapshot(self, data):
        """Save or copy the map picture once capture_png has it."""
        import os

        from PyQt6.QtGui import QImage
        from PyQt6.QtWidgets import QApplication, QFileDialog

        view = getattr(self, "map_view", None)
        if not data:
            self._show_message("warning", "Save Map", "The map is not ready to capture.")
            return
        if not getattr(view, "_last_capture_includes_overlays", False):
            data = self._decorate_map_snapshot(data)
        image = QImage()
        if not image.loadFromData(data, "PNG") or image.isNull():
            self._show_message("warning", "Save Map", "The map picture could not be prepared.")
            return
        choice = self._ask_map_snapshot_action()
        if choice == "clipboard":
            clipboard = QApplication.clipboard()
            if clipboard is None:
                self._show_message("error", "Copy Map", "The clipboard is not available.")
                return
            clipboard.setImage(image)
            return
        if choice != "save":
            return
        start_dir = getattr(self, "last_export_dir", None) or os.path.expanduser("~")
        path, _selected = QFileDialog.getSaveFileName(
            self,
            "Save Map Display",
            os.path.join(start_dir, "map_display.png"),
            "PNG (*.png)",
        )
        if not path:
            return
        if not path.lower().endswith(".png"):
            path += ".png"
        try:
            with open(path, "wb") as handle:
                handle.write(data)
        except OSError as exc:
            self._show_message("error", "Save Map", "Could not save the map picture: {0}".format(exc))
            return
        self.last_export_dir = os.path.dirname(path)
        if hasattr(self, "_save_last_export_dir"):
            self._save_last_export_dir()

    def _ask_map_snapshot_action(self):
        """Ask whether to save the captured map or copy it. None means cancel."""
        from PyQt6.QtWidgets import QDialog, QHBoxLayout, QLabel, QPushButton, QVBoxLayout

        dialog = QDialog(self)
        dialog.setWindowTitle("Map Picture")
        layout = QVBoxLayout(dialog)
        layout.addWidget(QLabel("Save this map picture or copy it to the clipboard."))
        row = QHBoxLayout()
        save_btn = QPushButton("Save PNG")
        copy_btn = QPushButton("Copy to clipboard")
        choice = {"value": None}

        def pick(value):
            choice["value"] = value
            dialog.accept()

        save_btn.clicked.connect(lambda: pick("save"))
        copy_btn.clicked.connect(lambda: pick("clipboard"))
        row.addWidget(save_btn)
        row.addWidget(copy_btn)
        layout.addLayout(row)
        if dialog.exec() != QDialog.DialogCode.Accepted:
            return None
        return choice["value"]

    def _decorate_map_snapshot(self, png_bytes):
        """Draw the on-screen legend and colorbar onto a map capture."""
        import io

        try:
            from PIL import Image
        except ImportError:
            return png_bytes
        try:
            base = Image.open(io.BytesIO(png_bytes)).convert("RGBA")
        except Exception:
            logger.debug("Error ignored", exc_info=True)
            return png_bytes
        view = getattr(self, "map_view", None)
        widget_w = max(1, view.width()) if view is not None else base.width
        widget_h = max(1, view.height()) if view is not None else base.height
        scale_x = base.width / float(widget_w)
        scale_y = base.height / float(widget_h)

        def paste(raw, css_left, css_top, css_right, css_bottom, max_w_frac, max_h_frac):
            if not raw:
                return
            try:
                overlay = Image.open(io.BytesIO(raw)).convert("RGBA")
            except Exception:
                logger.debug("Error ignored", exc_info=True)
                return
            max_css_w = widget_w * max_w_frac
            max_css_h = widget_h * max_h_frac
            css_scale = min(max_css_w / float(overlay.width), max_css_h / float(overlay.height), 1.0)
            css_w = overlay.width * css_scale
            css_h = overlay.height * css_scale
            width = max(1, int(round(css_w * scale_x)))
            height = max(1, int(round(css_h * scale_y)))
            if overlay.size != (width, height):
                overlay = overlay.resize((width, height), Image.Resampling.LANCZOS)
            if css_right is not None:
                x = base.width - overlay.width - int(round(css_right * scale_x))
            else:
                x = int(round((css_left or 0) * scale_x))
            if css_bottom is not None:
                y = base.height - overlay.height - int(round(css_bottom * scale_y))
            else:
                y = int(round((css_top or 0) * scale_y))
            x = max(0, min(x, base.width - overlay.width))
            y = max(0, min(y, base.height - overlay.height))
            base.alpha_composite(overlay, (x, y))

        if getattr(self, "show_map_legend_var", False):
            legend = getattr(self, "_map_legend_png_bytes", None)
            if not legend and hasattr(self, "_render_legend_png"):
                legend = self._render_legend_png()
            paste(legend, None, 10, 10, None, 0.46, 0.42)
        if getattr(self, "show_map_colorbar_var", False) and getattr(self, "show_bathymetry_var", True):
            colorbar = getattr(self, "_map_colorbar_png_bytes", None)
            if not colorbar and hasattr(self, "_render_colorbar_png"):
                colorbar = self._render_colorbar_png()
            bar_height_frac = max(0.3, (widget_h - 150) / float(widget_h))
            paste(colorbar, None, None, 10, 28, 0.28, bar_height_frac)
        buffer = io.BytesIO()
        base.save(buffer, format="PNG")
        return buffer.getvalue()

    def _update_measurement_button_state(self):
        """Refresh measurement tool icon from mode state."""
        btn = getattr(self, "measurement_tool_btn", None)
        if btn is None:
            return
        active = bool(getattr(self, "measurement_tool_mode", False))
        icon = getattr(self, "_measurement_icon_off", None)
        if icon is not None and not icon.isNull():
            btn.setIcon(icon)
            self._set_map_tool_button_active(btn, active)
        elif active:
            btn.setText("Click to Stop")
            btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
        else:
            btn.setText("Measurement Tool")
            btn.setStyleSheet("")
        self._update_bottom_strip_prompt()

    def _update_bottom_strip_prompt(self):
        """Show or clear the left-side bottom-strip user prompt."""
        label = getattr(self, "bottom_strip_prompt_label", None)
        if label is None:
            return
        if getattr(self, "measurement_tool_mode", False):
            label.setText("Click the Measure icon on the map to deactivate.")
        else:
            label.setText("")

    def _clear_measurement_line_overlay(self):
        """Remove temporary/final measurement line from plot."""
        line = getattr(self, "measurement_line_artist", None)
        if line is not None:
            try:
                line.remove()
            except Exception:
                logger.debug("Error ignored", exc_info=True)
        self.measurement_line_artist = None
        self._publish_measurement_line()

    def _publish_measurement_line(self):
        """Draw the measurement line on the overview map. Survey maps copy it with the plan."""
        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "set_measurement"):
            return
        show = bool(getattr(self, "_overview_map_active", False) and getattr(self, "measurement_tool_mode", False))
        segment = self._measurement_line_lonlat() if show else None
        if segment is None:
            if getattr(self, "_measurement_overlay_shown", False):
                view.set_measurement(None, None, None, None, False)
                self._measurement_overlay_shown = False
            return
        start_lon, start_lat, end_lon, end_lat, dashed = segment
        view.set_measurement(start_lon, start_lat, end_lon, end_lat, dashed)
        self._measurement_overlay_shown = True

    def _measurement_line_lonlat(self):
        """(start lon, start lat, end lon, end lat, dashed) for the current measurement."""
        line = getattr(self, "measurement_line_artist", None)
        if line is not None:
            try:
                xs = np.asarray(line.get_xdata(), dtype=float).ravel()
                ys = np.asarray(line.get_ydata(), dtype=float).ravel()
            except (TypeError, ValueError, AttributeError):
                xs = ys = np.array([])
            if xs.size >= 2 and ys.size >= 2 and np.isfinite([xs[0], ys[0], xs[-1], ys[-1]]).all():
                return (
                    float(xs[0]),
                    float(ys[0]),
                    float(xs[-1]),
                    float(ys[-1]),
                    self._line_style_dashed(line.get_linestyle()),
                )
        start = getattr(self, "measurement_start_point", None)
        if not start:
            return None
        end = getattr(self, "measurement_end_point", None)
        if end is None:
            end_lat = getattr(self, "_hover_mouse_lat", None)
            end_lon = getattr(self, "_hover_mouse_lon", None)
            if end_lat is None or end_lon is None:
                end = start
            else:
                end = (end_lat, end_lon)
            dashed = True
        else:
            dashed = False
        return float(start[1]), float(start[0]), float(end[1]), float(end[0]), dashed

    def _draw_measurement_line_overlay(self, start_lat, start_lon, end_lat, end_lon, locked=False):
        """Create/update the on-map measurement line."""
        line = getattr(self, "measurement_line_artist", None)
        line_kwargs = {
            "color": "orange",
            "linewidth": 2.0,
            "zorder": 14,
            "alpha": 0.9,
            "linestyle": "-" if locked else "--",
        }
        ax = getattr(self, "ax", None)
        if ax is None:
            self._publish_measurement_line()
            return
        if line is not None and line in ax.lines:
            line.set_data([start_lon, end_lon], [start_lat, end_lat])
            line.set_linestyle(line_kwargs["linestyle"])
            line.set_color(line_kwargs["color"])
            line.set_linewidth(line_kwargs["linewidth"])
            line.set_alpha(line_kwargs["alpha"])
            line.set_zorder(line_kwargs["zorder"])
            self._publish_measurement_line()
            return
        self.measurement_line_artist, = ax.plot(
            [start_lon, end_lon], [start_lat, end_lat], **line_kwargs
        )
        self._publish_measurement_line()

    def _measurement_cursor(self):
        """Return a thick orange cross cursor centered on its hotspot."""
        cursor = getattr(self, "_measurement_cross_cursor", None)
        if cursor is not None:
            return cursor

        size = 32
        center = size // 2
        pixmap = QPixmap(size, size)
        pixmap.fill(Qt.GlobalColor.transparent)

        painter = QPainter(pixmap)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, False)
        painter.setPen(QPen(QColor(255, 165, 0), 3))
        painter.drawLine(center, 2, center, size - 3)
        painter.drawLine(2, center, size - 3, center)
        painter.end()

        self._measurement_cross_cursor = QCursor(pixmap, center, center)
        return self._measurement_cross_cursor

    def _toggle_measurement_tool_mode(self):
        """Enable/disable interactive map measurement mode."""
        self.measurement_tool_mode = not bool(getattr(self, "measurement_tool_mode", False))
        if self.measurement_tool_mode:
            if getattr(self, "pick_center_mode", False):
                self._toggle_pick_center_mode()
            self.measurement_start_point = None
            self.measurement_end_point = None
            self._clear_measurement_line_overlay()
            self.canvas_widget.setCursor(self._measurement_cursor())
        else:
            self.measurement_start_point = None
            self.measurement_end_point = None
            self._clear_measurement_line_overlay()
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
        self._update_measurement_button_state()
        if getattr(self, "_overview_map_active", False):
            lat = getattr(self, "_hover_mouse_lat", None)
            lon = getattr(self, "_hover_mouse_lon", None)
            if lat is not None and lon is not None:
                self._update_default_hover_info(lat, lon)
                self._push_maplibre_hover()
        self._draw_visible_map_canvas()

    def _toggle_pick_center_mode(self):
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning","Disabled Feature", "Geospatial libraries not loaded. Cannot pick center.")
            return

        if self.geotiff_dataset_original is None:
            self._show_message("warning","No GeoTIFF", "Load a GeoTIFF first to pick center.")
            return

        self.pick_center_mode = not self.pick_center_mode
        if self.pick_center_mode:
            if hasattr(self, 'pick_center_btn'):
                self.pick_center_btn.setText("Picking Enabled (Click Plot)")
            if hasattr(self, 'performance_pick_center_btn'):
                self.performance_pick_center_btn.setText("Picking Enabled (Click Plot)")
            # Change cursor to cross
            self.canvas_widget.setCursor(Qt.CursorShape.CrossCursor)
            if hasattr(self, 'set_ref_info_text') and self.param_notebook.currentIndex() == 1:
                self.set_ref_info_text("Click on the Survey Plan Plot to set Central Lat/Lon, Line Length (Depth * Line Length Multiplier) and Line Spacing (Depth * Separation Multiplier).")
            # Remove info text if present
            if hasattr(self, 'pick_center_info_text') and self.pick_center_info_text is not None:
                self.pick_center_info_text.set_visible(False)
                self.pick_center_info_text = None
                self._draw_visible_map_canvas()
        else:
            if hasattr(self, 'pick_center_btn'):
                self.pick_center_btn.setText("Pick Center from GeoTIFF")
            if hasattr(self, 'performance_pick_center_btn'):
                self.performance_pick_center_btn.setText("Pick Center from GeoTIFF")
            # Restore cursor to default
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            # Remove info text if present
            if hasattr(self, 'pick_center_info_text') and self.pick_center_info_text is not None:
                self.pick_center_info_text.set_visible(False)
                self.pick_center_info_text = None
                self._draw_visible_map_canvas()

    def _on_plot_click(self, event):
        # Ignore middle button (button 2) - let it be handled by pan handlers
        if event.button == 2:
            return
        if getattr(self, "backscatter_box_move_waypoints_mode", False):
            return
        # Backscatter oriented box drawing must win over Line tab handlers when user explicitly enabled draw mode.
        if getattr(self, "backscatter_box_draw_mode", False):
            clicked_lon, clicked_lat = self._main_map_click_lonlat(event)
            if clicked_lon is None or clicked_lat is None:
                return
            stage = int(getattr(self, "backscatter_box_stage", 0))
            if stage == 0:
                self.backscatter_box_centerline = ((clicked_lat, clicked_lon), None)
                self.backscatter_box_width_point = None
                self.backscatter_box_stage = 1
                self._set_backscatter_draw_tooltip(centerline_m=0.0)
            elif stage == 1:
                first = getattr(self, "backscatter_box_centerline", (None, None))[0]
                if first is None:
                    return
                a_lat, a_lon = first
                axis_len_m = self._approx_map_distance_m(a_lat, a_lon, clicked_lat, clicked_lon)
                if not np.isfinite(axis_len_m) or axis_len_m <= 0.05:
                    self._show_message(
                        "warning",
                        "Backscatter Box",
                        "Centerline length is too small (or identical points). Click farther away for the second point.",
                    )
                    return
                self.backscatter_box_centerline = (first, (clicked_lat, clicked_lon))
                self.backscatter_box_stage = 2
                if hasattr(self, "backscatter_draw_box_btn"):
                    self.backscatter_draw_box_btn.setText("Set Width")
                    self.backscatter_draw_box_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
                self._set_backscatter_draw_tooltip(centerline_m=axis_len_m, width_m=0.0)
            else:
                centerline = getattr(self, "backscatter_box_centerline", None)
                if not centerline or centerline[0] is None or centerline[1] is None:
                    return
                (a_lat, a_lon), (b_lat, b_lon) = centerline
                if hasattr(self, "_backscatter_half_width_from_point") and hasattr(self, "_backscatter_oriented_box_vertices"):
                    half_width_m = self._backscatter_half_width_from_point(
                        a_lat, a_lon, b_lat, b_lon, clicked_lat, clicked_lon
                    )
                    if half_width_m <= 0:
                        self._show_message("warning", "Backscatter Box", "Width must be greater than zero.")
                        return
                    self.backscatter_box_width_point = (clicked_lat, clicked_lon)
                    vertices = self._backscatter_oriented_box_vertices(a_lat, a_lon, b_lat, b_lon, half_width_m)
                    if hasattr(self, "_finalize_backscatter_box"):
                        self._finalize_backscatter_box(vertices, centerline, half_width_m)
                self.backscatter_box_stage = 0
                self.backscatter_box_draw_mode = False
                if hasattr(self, "backscatter_draw_box_btn"):
                    self.backscatter_draw_box_btn.blockSignals(True)
                    self.backscatter_draw_box_btn.setChecked(False)
                    self.backscatter_draw_box_btn.setText("Select Area/Line")
                    self.backscatter_draw_box_btn.setStyleSheet("")
                    self.backscatter_draw_box_btn.blockSignals(False)
                self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
                self._clear_backscatter_draw_tooltip()
            return
        if getattr(self, "backscatter_box_edit_width_mode", False):
            clicked_lon, clicked_lat = self._main_map_click_lonlat(event)
            if clicked_lon is None or clicked_lat is None:
                return
            centerline = getattr(self, "backscatter_box_centerline", None)
            if not centerline or centerline[0] is None or centerline[1] is None:
                return
            (a_lat, a_lon), (b_lat, b_lon) = centerline
            if hasattr(self, "_backscatter_half_width_from_point") and hasattr(self, "_backscatter_oriented_box_vertices"):
                half_width_m = self._backscatter_half_width_from_point(
                    a_lat, a_lon, b_lat, b_lon, clicked_lat, clicked_lon
                )
                if half_width_m <= 0:
                    self._show_message("warning", "Backscatter Box", "Width must be greater than zero.")
                    return
                self.backscatter_box_width_point = (clicked_lat, clicked_lon)
                vertices = self._backscatter_oriented_box_vertices(a_lat, a_lon, b_lat, b_lon, half_width_m)
                if hasattr(self, "_finalize_backscatter_box"):
                    self._finalize_backscatter_box(vertices, centerline, half_width_m)
            self.backscatter_box_edit_width_mode = False
            if hasattr(self, "backscatter_edit_width_btn"):
                self.backscatter_edit_width_btn.blockSignals(True)
                self.backscatter_edit_width_btn.setChecked(False)
                self.backscatter_edit_width_btn.setText("Edit Area Width")
                self.backscatter_edit_width_btn.setStyleSheet("")
                self.backscatter_edit_width_btn.blockSignals(False)
            self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            self._clear_backscatter_draw_tooltip()
            return
        if getattr(self, "measurement_tool_mode", False):
            clicked_lon, clicked_lat = self._main_map_click_lonlat(event)
            if clicked_lon is None or clicked_lat is None:
                return
            start_point = getattr(self, "measurement_start_point", None)
            end_point = getattr(self, "measurement_end_point", None)

            # First click starts the measurement, second click locks it,
            # and any subsequent click starts a new measurement from that point.
            if start_point is None or end_point is not None:
                self.measurement_start_point = (clicked_lat, clicked_lon)
                self.measurement_end_point = None
                self._draw_measurement_line_overlay(clicked_lat, clicked_lon, clicked_lat, clicked_lon, locked=False)
            else:
                start_lat, start_lon = start_point
                self.measurement_end_point = (clicked_lat, clicked_lon)
                self._draw_measurement_line_overlay(start_lat, start_lon, clicked_lat, clicked_lon, locked=True)

            self._update_default_hover_info(clicked_lat, clicked_lon)
            self._schedule_eez_hover_lookup(clicked_lat, clicked_lon)
            self._draw_visible_map_canvas()
            return
        if getattr(self, '_handle_adcp_plot_click', lambda e: False)(event):
            return
        if getattr(self, '_handle_survey_plot_click', lambda e: False)(event):
            return
        if getattr(self, '_handle_line_planning_plot_click', lambda e: False)(event):
            return
        if self.pick_pitch_line_mode:
            if event.inaxes != self.ax:
                print("DEBUG: Clicked outside plot axes. Click ignored.")
                return
            clicked_lon = event.xdata
            clicked_lat = event.ydata
            if clicked_lon is None or clicked_lat is None:
                self._show_message("warning","Click Error", "Could not get valid coordinates from click. Try clicking within the displayed GeoTIFF area.")
                return
            self.pitch_line_points.append((clicked_lat, clicked_lon))
            if len(self.pitch_line_points) == 1:
                self.pick_pitch_line_btn.setText("Click Pitch End Point")
                # Start drawing temporary line
                self._temp_line = self.ax.plot([clicked_lon, clicked_lon], [clicked_lat, clicked_lat], color='orange', linestyle='--', linewidth=2)[0]
                self._temp_line_start = (clicked_lat, clicked_lon)
                self._temp_line_motion_cid = self.canvas.mpl_connect('motion_notify_event', self._on_temp_line_motion)
                self._draw_visible_map_canvas()
                # Remove info text if present
                if hasattr(self, 'pitch_line_info_text') and self.pitch_line_info_text is not None:
                    self.pitch_line_info_text.set_visible(False)
                    self.pitch_line_info_text = None
                    self._draw_visible_map_canvas()
            elif len(self.pitch_line_points) == 2:
                self.pick_pitch_line_btn.setText("Draw Pitch Line")
                self.pick_pitch_line_mode = False
                self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
                # Remove temporary line
                if hasattr(self, '_temp_line') and self._temp_line in self.ax.lines:
                    self._temp_line.remove()
                    del self._temp_line
                self.canvas.mpl_disconnect(self._temp_line_motion_cid)
                self._plot_survey_plan(preserve_view_limits=True)  # Redraw to show pitch line
                # Make "Draw Pitch Line" normal, "Add Heading Lines" and "Draw Roll Line" bold and orange
                if hasattr(self, 'pick_pitch_line_btn'):
                    self.pick_pitch_line_btn.setStyleSheet("")  # Reset to normal
                if hasattr(self, 'add_heading_lines_btn'):
                    self.add_heading_lines_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
                if hasattr(self, 'pick_roll_line_btn'):
                    self.pick_roll_line_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
                # Remove info text if present
                if hasattr(self, 'pitch_line_info_text') and self.pitch_line_info_text is not None:
                    self.pitch_line_info_text.set_visible(False)
                    self.pitch_line_info_text = None
                    self._draw_visible_map_canvas()
                # Report pitch line summary in info/error box
                try:
                    import pyproj
                    geod = pyproj.Geod(ellps="WGS84")
                    (lat1, lon1), (lat2, lon2) = self.pitch_line_points
                    az12, az21, dist_m = geod.inv(lon1, lat1, lon2, lat2)
                    dist_nm = dist_m / 1852.0
                    speed_knots = float(self.cal_survey_speed_entry.text()) if self.cal_survey_speed_entry.text() else 8.0
                    speed_m_per_h = speed_knots * 1852
                    time_hours = dist_m / speed_m_per_h if speed_m_per_h > 0 else 0
                    time_minutes = time_hours * 60
                    summary = (
                        f"Pitch Line Length: {dist_m:.1f} m\n"
                        f"Pitch Line Length: {dist_nm:.3f} nautical miles\n"
                        f"Pitch Line Azimuth: {az12:.1f}°\n"
                        f"Pitch Line Survey Time: {time_minutes:.1f} min\n"
                        f"Pitch Line Survey Time: {time_hours:.2f} hr"
                    )
                    self.set_cal_info_text(summary)
                except Exception as e:
                    self.set_cal_info_text(f"Error calculating pitch line summary: {e}")
                # self._show_message("info","Pitch Line Picked", f"Pitch line defined from\nStart: {self.pitch_line_points[0]}\nEnd: {self.pitch_line_points[1]}")
                if hasattr(self, "_clear_imported_cal_line_offset_lock"):
                    self._clear_imported_cal_line_offset_lock()
                self._update_cal_line_offset_from_pitch_line()
                if hasattr(self, "_draw_current_profile"):
                    self._draw_current_profile()
                elif hasattr(self, "_draw_pitch_line_profile"):
                    self._draw_pitch_line_profile()
                self._update_cal_export_name_from_pitch_line()
                self._update_cal_line_times()
                self._update_pitch_line_button_states()
            return  # Do not process as center pick if in pitch line mode
        if self.pick_roll_line_mode:
            if event.inaxes != self.ax:
                print("DEBUG: Clicked outside plot axes. Click ignored.")
                return
            clicked_lon = event.xdata
            clicked_lat = event.ydata
            if clicked_lon is None or clicked_lat is None:
                self._show_message("warning","Click Error", "Could not get valid coordinates from click. Try clicking within the displayed GeoTIFF area.")
                return
            self.roll_line_points.append((clicked_lat, clicked_lon))
            if len(self.roll_line_points) == 1:
                self.pick_roll_line_btn.setText("Click Roll Line End Point")
                # Start drawing temporary line
                self._temp_line = self.ax.plot([clicked_lon, clicked_lon], [clicked_lat, clicked_lat], color='purple', linestyle='--', linewidth=2)[0]
                self._temp_line_start = (clicked_lat, clicked_lon)
                self._temp_line_motion_cid = self.canvas.mpl_connect('motion_notify_event', self._on_temp_line_motion)
                self._draw_visible_map_canvas()
            elif len(self.roll_line_points) == 2:
                self.pick_roll_line_btn.setText("Draw Roll Line")
                self.pick_roll_line_mode = False
                self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
                # Remove temporary line
                if hasattr(self, '_temp_line') and self._temp_line in self.ax.lines:
                    self._temp_line.remove()
                    del self._temp_line
                self.canvas.mpl_disconnect(self._temp_line_motion_cid)
                self._plot_survey_plan(preserve_view_limits=True)  # Redraw to show roll line
                # Make "Draw Roll Line" button normal after drawing
                if hasattr(self, 'pick_roll_line_btn'):
                    self.pick_roll_line_btn.setStyleSheet("")  # Reset to normal
                # Report roll line summary in info/error box
                try:
                    import pyproj
                    geod = pyproj.Geod(ellps="WGS84")
                    (lat1, lon1), (lat2, lon2) = self.roll_line_points
                    az12, az21, dist_m = geod.inv(lon1, lat1, lon2, lat2)
                    dist_nm = dist_m / 1852.0
                    speed_knots = float(self.cal_survey_speed_entry.text()) if self.cal_survey_speed_entry.text() else 8.0
                    speed_m_per_h = speed_knots * 1852
                    time_hours = dist_m / speed_m_per_h if speed_m_per_h > 0 else 0
                    time_minutes = time_hours * 60
                    summary = (
                        f"Roll Line Length: {dist_m:.1f} m\n"
                        f"Roll Line Length: {dist_nm:.3f} nautical miles\n"
                        f"Roll Line Azimuth: {az12:.1f}°\n"
                        f"Roll Line Survey Time: {time_minutes:.1f} min\n"
                        f"Roll Line Survey Time: {time_hours:.2f} hr"
                    )
                    self.set_cal_info_text(summary)
                except Exception as e:
                    self.set_cal_info_text(f"Error calculating roll line summary: {e}")
                if hasattr(self, "_draw_current_profile"):
                    self._draw_current_profile()
                self._update_cal_line_times()
                self._update_roll_line_button_states()
            return  # Do not process as center pick if in roll line mode
        if not self.pick_center_mode:
            print("DEBUG: Pick center mode is OFF. Click ignored.")
            return

        if event.inaxes != self.ax:
            print("DEBUG: Clicked outside plot axes. Click ignored.")
            return

        clicked_lon = event.xdata
        clicked_lat = event.ydata

        print(f"DEBUG: Clicked raw coordinates (Lon: {clicked_lon}, Lat: {clicked_lat})")

        if clicked_lon is None or clicked_lat is None:
            self._show_message("warning","Click Error",
                                   "Could not get valid coordinates from click. Try clicking within the displayed GeoTIFF area.")
            print("DEBUG: Clicked coordinates are None. Returning.")
            return

        # Show click tooltip on map including optional EEZ name.
        lat_str = decimal_degrees_to_ddm(clicked_lat, is_latitude=True)
        lon_str = decimal_degrees_to_ddm(clicked_lon, is_latitude=False)
        elevation = None
        slope = None
        if hasattr(self, 'hillshade_vs_slope_viz_mode') and self.hillshade_vs_slope_viz_mode in ["hillshade", "slope_viz"]:
            elevation, slope = self._calculate_slope_at_point(clicked_lat, clicked_lon)
        depth_str = f"{abs(elevation):.1f} m" if elevation is not None and not np.isnan(elevation) else "-"
        slope_str = f"{slope:.1f}°" if slope is not None and not np.isnan(slope) else "-"
        eez_name = None
        if getattr(self, 'show_eez_var', False) and hasattr(self, '_get_eez_geoname_at_point'):
            eez_name = self._get_eez_geoname_at_point(clicked_lat, clicked_lon)
        info_lines = [
            f"Lat: {lat_str}",
            f"Lon: {lon_str}",
            f"Depth: {depth_str}",
            f"Slope: {slope_str}",
        ]
        if getattr(self, 'show_eez_var', False):
            info_lines.append(f"EEZ: {eez_name if eez_name else '-'}")
        info_msg = "\n".join(info_lines)
        if hasattr(self, 'mouse_hover_info_text') and self.mouse_hover_info_text is not None:
            self.mouse_hover_info_text.set_text(info_msg)
            self.mouse_hover_info_text.set_visible(True)
        else:
            self.mouse_hover_info_text = self.ax.text(
                0.02, 0.98, info_msg,
                transform=self.ax.transAxes,
                fontsize=9,
                va='top',
                ha='left',
                bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8),
                zorder=13
            )
        self._draw_visible_map_canvas()
        print(f"INFO: {info_msg.replace(chr(10), ', ')}")

        current_tab = self.param_notebook.currentIndex() if hasattr(self, 'param_notebook') else -1
        is_accuracy_tab = current_tab == 1
        is_performance_tab = current_tab == 4

        if is_accuracy_tab:
            if hasattr(self, "_deferred_set_line_edit"):
                self._deferred_set_line_edit(self.central_lat_entry, f"{clicked_lat:.6f}")
                self._deferred_set_line_edit(self.central_lon_entry, f"{clicked_lon:.6f}")
            else:
                self.central_lat_entry.blockSignals(True)
                self.central_lon_entry.blockSignals(True)
                self.central_lat_entry.setText(f"{clicked_lat:.6f}")
                self.central_lon_entry.setText(f"{clicked_lon:.6f}")
                self.central_lat_entry.blockSignals(False)
                self.central_lon_entry.blockSignals(False)
        elif is_performance_tab and hasattr(self, '_update_performance_center_from_pick'):
            self._update_performance_center_from_pick(clicked_lat, clicked_lon)
        print(f"DEBUG: Center coordinates updated for tab {current_tab}: {clicked_lat:.6f}, {clicked_lon:.6f}")

        # Read Z-value from original GeoTIFF using the appropriate transformer
        if self.geotiff_dataset_original:
            try:
                # Transform clicked WGS84 point to original GeoTIFF CRS
                if self.wgs84_to_geotiff_transformer:
                    src_x, src_y = self.wgs84_to_geotiff_transformer.transform(clicked_lon, clicked_lat)
                    print(
                        f"DEBUG: Transformed WGS84 ({clicked_lon}, {clicked_lat}) to GeoTIFF CRS: (X: {src_x}, Y: {src_y})")
                else:  # No reprojection was done, assume original is already WGS84
                    src_x, src_y = clicked_lon, clicked_lat
                    print("DEBUG: GeoTIFF is already WGS84, no transformation needed for picking original pixel.")

                # Get row, col in original dataset
                row, col = rowcol(self.geotiff_dataset_original.transform, src_x, src_y)
                print(f"DEBUG: Calculated row: {row}, col: {col} in original GeoTIFF.")
                print(
                    f"DEBUG: Original GeoTIFF dimensions: height={self.geotiff_dataset_original.height}, width={self.geotiff_dataset_original.width}")

                # Check if row, col are within bounds of the ORIGINAL GeoTIFF
                if 0 <= row < self.geotiff_dataset_original.height and 0 <= col < self.geotiff_dataset_original.width:
                    # Make sure to read from the correct band, usually band 1
                    z_value = self.geotiff_dataset_original.read(1)[row, col]
                    z_value = float(z_value)  # Ensure float type for calculations
                    print(f"DEBUG: Raw Z-value from original GeoTIFF at pixel ({row}, {col}): {z_value}")
                    if is_accuracy_tab and hasattr(self, 'central_pt_depth_value_label'):
                        if not np.isnan(z_value):
                            self.central_pt_depth_value_label.setText(f"{abs(z_value):.1f}")
                        else:
                            self.central_pt_depth_value_label.setText("-")
                    if is_performance_tab and hasattr(self, '_update_performance_depth_from_pick'):
                        self._update_performance_depth_from_pick(z_value)

                    # Check if Z-value is valid and represents depth (non-positive elevation)
                    # Using abs(z_value) for multipliers to ensure positive length/distance
                    if is_accuracy_tab and not np.isnan(z_value) and z_value <= 0:

                        # Store depth so separation multiplier slider can update distance/bisect when slid
                        self._depth_at_picked_point = abs(z_value)

                        # Apply Distance Between Lines Multiplier
                        dist_multiplier = self.dist_between_lines_multiplier
                        # Use absolute value of Z for calculation, as depth is positive for multipliers
                        calculated_dist_between_lines = abs(z_value) * dist_multiplier
                        print(
                            f"DEBUG: Dist Multiplier: {dist_multiplier}, Calculated Dist Between Lines: {calculated_dist_between_lines:.2f}")

                        if calculated_dist_between_lines > 0:  # Ensure distance is positive
                            bisect_lead = 0.2 * calculated_dist_between_lines
                            if hasattr(self, "_deferred_set_line_edit"):
                                self._deferred_set_line_edit(
                                    self.dist_between_lines_entry,
                                    f"{calculated_dist_between_lines:.2f}",
                                )
                                self._deferred_set_line_edit(
                                    self.bisect_lead_entry, f"{bisect_lead:.2f}"
                                )
                            else:
                                self.dist_between_lines_entry.blockSignals(True)
                                self.dist_between_lines_entry.setText(f"{calculated_dist_between_lines:.2f}")
                                self.dist_between_lines_entry.blockSignals(False)
                                self.bisect_lead_entry.blockSignals(True)
                                self.bisect_lead_entry.setText(f"{bisect_lead:.2f}")
                                self.bisect_lead_entry.blockSignals(False)
                        else:
                            self._show_message("warning","Input Warning",
                                                   "Calculated Distance Between Lines is not positive. Not setting Distance automatically.")
                            print(
                                "DEBUG: Warning: Calculated Distance Between Lines is not positive after multiplication.")

                        # Apply Line Length Multiplier
                        len_multiplier = self.line_length_multiplier
                        # Use absolute value of Z for calculation
                        calculated_line_length = abs(z_value) * len_multiplier
                        print(
                            f"DEBUG: Length Multiplier: {len_multiplier}, Calculated Line Length: {calculated_line_length:.2f}")
                        if calculated_line_length > 0:  # Ensure line length is positive
                            if hasattr(self, "_deferred_set_line_edit"):
                                self._deferred_set_line_edit(
                                    self.line_length_entry, f"{calculated_line_length:.2f}"
                                )
                            else:
                                self.line_length_entry.blockSignals(True)
                                self.line_length_entry.setText(f"{calculated_line_length:.2f}")
                                self.line_length_entry.blockSignals(False)
                        else:
                            self._show_message("warning","Input Warning",
                                                   "Calculated Line Length is not positive. Not setting Line Length automatically.")
                            print("DEBUG: Warning: Calculated Line Length is not positive after multiplication.")
                    elif is_accuracy_tab:
                        self._depth_at_picked_point = None
                        self._show_message("warning","GeoTIFF Warning",
                                               f"Invalid Z-value ({z_value}) at clicked location (NaN or positive elevation). Line spacing and length not set.")
                        print(
                            f"DEBUG: Warning: Z-value is NaN or positive ({z_value}). Conditions for setting parameters not met.")
                elif is_accuracy_tab:
                    self._depth_at_picked_point = None
                    if hasattr(self, 'central_pt_depth_value_label'):
                        self.central_pt_depth_value_label.setText("-")
                    self._show_message("warning","GeoTIFF Warning",
                                           f"Clicked location (row={row}, col={col}) is outside GeoTIFF bounds (height={self.geotiff_dataset_original.height}, width={self.geotiff_dataset_original.width}). Line spacing and length not set.")
                    print(f"DEBUG: Warning: Clicked location ({row}, {col}) is outside GeoTIFF bounds.")

            except Exception as e:
                self._show_message("error","GeoTIFF Read Error",
                                     f"Failed to read Z-value from GeoTIFF: {e}. See console for more details.")
                print(f"DEBUG ERROR: Failed to read Z-value from GeoTIFF: {e}")
                traceback.print_exc()  # Print full traceback for deeper debugging
        elif is_accuracy_tab:
            self._depth_at_picked_point = None
            if hasattr(self, 'central_pt_depth_value_label'):
                self.central_pt_depth_value_label.setText("-")
            print("DEBUG: self.geotiff_dataset_original is None. GeoTIFF not loaded.")

        if is_performance_tab and hasattr(self, "_apply_performance_param_commit"):
            self._apply_performance_param_commit()

        # Reset "Pick Center from GeoTIFF" button to normal style after center is selected
        if hasattr(self, 'pick_center_btn'):
            self.pick_center_btn.setStyleSheet("")
        if hasattr(self, 'performance_pick_center_btn'):
            self.performance_pick_center_btn.setStyleSheet("")

        self._toggle_pick_center_mode()  # Turn off pick mode after click
        if hasattr(self, 'param_notebook') and self.param_notebook.currentIndex() == 1:
            self._generate_and_plot(show_success_dialog=False, auto_zoom=False)  # Re-generate plot for Accuracy tab

    def _on_scroll(self, event):
        """Callback for mouse scroll event to zoom in/out from the center of the window."""
        if event.inaxes != self.ax:
            return

        # Set rapid zoom mode to prevent resolution updates during continuous zooming
        self._rapid_zoom_mode = True
        if not hasattr(self, '_rapid_zoom_timer'):
            self._rapid_zoom_timer = QTimer()
            self._rapid_zoom_timer.setSingleShot(True)
            self._rapid_zoom_timer.timeout.connect(self._clear_rapid_zoom_mode)
        self._rapid_zoom_timer.stop()
        self._rapid_zoom_timer.start(2000)
        
        # Get current view limits (only once)
        cur_xlim = self.ax.get_xlim()
        cur_ylim = self.ax.get_ylim()
        
        # Store the current zoom level before changing it (only if GeoTIFF is loaded)
        old_zoom_level = None
        ref_extent = getattr(self, "_dynamic_resolution_reference_extent", lambda: getattr(self, "geotiff_extent", None))()
        if (self.geotiff_dataset_original is not None and 
            self.dynamic_resolution_enabled and
            ref_extent is not None):
            full_width = ref_extent[1] - ref_extent[0]
            full_height = ref_extent[3] - ref_extent[2]
            current_width = cur_xlim[1] - cur_xlim[0]
            current_height = cur_ylim[1] - cur_ylim[0]
            width_ratio = current_width / full_width if full_width > 0 else 1.0
            height_ratio = current_height / full_height if full_height > 0 else 1.0
            old_zoom_level = max(width_ratio, height_ratio)
            
            # Initialize cumulative zoom change tracking
            if not hasattr(self, '_cumulative_zoom_change'):
                self._cumulative_zoom_change = 0.0
                self._last_zoom_level = old_zoom_level
                self._zoom_operation_count = 0
        
        # Calculate center of current view
        center_x = (cur_xlim[0] + cur_xlim[1]) / 2
        center_y = (cur_ylim[0] + cur_ylim[1]) / 2
        
        # Calculate current ranges
        cur_xrange = (cur_xlim[1] - cur_xlim[0]) * 0.5
        cur_yrange = (cur_ylim[1] - cur_ylim[0]) * 0.5

        # Handle scroll events - check both event.button and event.step for compatibility
        if hasattr(event, 'step') and event.step != 0:
            # Use event.step if available (positive = up/zoom in, negative = down/zoom out)
            if event.step > 0:
                scale_factor = 0.9  # Zoom in
            else:
                scale_factor = 1.1  # Zoom out
        elif event.button == 'up':
            # Zoom in
            scale_factor = 0.9  # Smaller factor zooms in more
        elif event.button == 'down':
            # Zoom out
            scale_factor = 1.1  # Larger factor zooms out more
        else:
            return  # Not a scroll wheel event

        # Set new limits, centered at the center of the current view
        new_xlim = (center_x - cur_xrange * scale_factor, center_x + cur_xrange * scale_factor)
        new_ylim = (center_y - cur_yrange * scale_factor, center_y + cur_yrange * scale_factor)
        
        # Set new limits
        self.ax.set_xlim(new_xlim)
        self.ax.set_ylim(new_ylim)
        
        # Set aspect ratio with 'datalim' to keep axes position fixed (like original Tkinter version)
        # Don't manually set position - let matplotlib handle it automatically
        try:
            center_lat = (new_ylim[0] + new_ylim[1]) / 2.0
            center_lat_rad = np.radians(center_lat)
            aspect_ratio = 1.0 / np.cos(center_lat_rad)
            aspect_ratio = np.clip(aspect_ratio, 0.1, 10.0)
            # Use 'datalim' to keep axes position fixed - it will adjust limits if needed
            self.ax.set_aspect(aspect_ratio, adjustable='datalim')
        except Exception:
            logger.debug("Error ignored", exc_info=True)
        
        # Update zoom level for dynamic resolution loading (only if GeoTIFF is loaded and dynamic resolution enabled)
        if (old_zoom_level is not None and 
            self.geotiff_dataset_original is not None and 
            self.dynamic_resolution_enabled and
            ref_extent is not None):
            
            # Calculate new zoom level based on the updated view
            full_width = ref_extent[1] - ref_extent[0]
            full_height = ref_extent[3] - ref_extent[2]
            new_width = new_xlim[1] - new_xlim[0]
            new_height = new_ylim[1] - new_ylim[0]
            
            # New zoom level is the ratio of current view to full extent
            width_ratio = new_width / full_width if full_width > 0 else 1.0
            height_ratio = new_height / full_height if full_height > 0 else 1.0
            new_zoom_level = max(width_ratio, height_ratio)
            new_zoom_level = max(0.01, min(10.0, new_zoom_level))
            
            # Track cumulative zoom changes
            zoom_change = abs(new_zoom_level - old_zoom_level)
            self._cumulative_zoom_change += zoom_change
            self._zoom_operation_count += 1
            
            # Check if cumulative zoom change is significant enough to trigger resolution update
            if self._cumulative_zoom_change > 0.15 or self._zoom_operation_count >= 10:
                self.geotiff_zoom_level = new_zoom_level
                self._cumulative_zoom_change = 0.0
                self._zoom_operation_count = 0
                self._last_zoom_level = new_zoom_level
                # Use a timer to avoid interfering with continuous zooming
                if not hasattr(self, '_zoom_timer'):
                    self._zoom_timer = QTimer()
                    self._zoom_timer.setSingleShot(True)
                    self._zoom_timer.timeout.connect(self._reload_geotiff_at_current_zoom)
                self._zoom_timer.stop()
                self._zoom_timer.start(1000)

        self._last_user_xlim = new_xlim
        self._last_user_ylim = new_ylim

        # Reload basemap if enabled (throttled via timer)
        if hasattr(self, 'show_imagery_basemap_var') and self.show_imagery_basemap_var:
            if not hasattr(self, '_basemap_reload_timer'):
                self._basemap_reload_timer = QTimer()
                self._basemap_reload_timer.setSingleShot(True)
                self._basemap_reload_timer.timeout.connect(self._load_and_plot_basemap)
            self._basemap_reload_timer.stop()
            self._basemap_reload_timer.start(150)
        # Reload NOAA charts if enabled
        if hasattr(self, 'show_noaa_charts_var') and self.show_noaa_charts_var:
            if not hasattr(self, '_noaa_charts_reload_timer'):
                self._noaa_charts_reload_timer = QTimer()
                self._noaa_charts_reload_timer.setSingleShot(True)
                self._noaa_charts_reload_timer.timeout.connect(self._load_and_plot_noaa_charts)
            self._noaa_charts_reload_timer.stop()
            self._noaa_charts_reload_timer.start(150)
        if hasattr(self, 'show_eez_var') and self.show_eez_var:
            if not hasattr(self, '_eez_reload_timer'):
                self._eez_reload_timer = QTimer()
                self._eez_reload_timer.setSingleShot(True)
                self._eez_reload_timer.timeout.connect(self._load_and_plot_eez)
            self._eez_reload_timer.stop()
            self._eez_reload_timer.start(200)

        # Use draw_idle() for non-blocking updates during zoom
        self._draw_visible_map_canvas()

    def _on_axis_limits_changed(self, ax):
        """Callback for axis limit changes (e.g., from toolbar zoom/pan)."""
        if ax != self.ax:
            return
        if hasattr(self, '_rapid_zoom_mode') and self._rapid_zoom_mode:
            return
        if hasattr(self, '_setting_limits_programmatically') and self._setting_limits_programmatically:
            return
        if not hasattr(self, '_processing_limit_change'):
            self._processing_limit_change = False
        if self._processing_limit_change:
            return
        self._processing_limit_change = True
        if not hasattr(self, '_limit_change_flag_timer'):
            self._limit_change_flag_timer = QTimer()
            self._limit_change_flag_timer.setSingleShot(True)
            self._limit_change_flag_timer.timeout.connect(lambda: setattr(self, '_processing_limit_change', False))
        self._limit_change_flag_timer.stop()
        self._limit_change_flag_timer.start(100)

        current_xlim = self.ax.get_xlim()
        current_ylim = self.ax.get_ylim()

        ref_extent = getattr(self, "_dynamic_resolution_reference_extent", lambda: getattr(self, "geotiff_extent", None))()
        if (self.geotiff_dataset_original is not None and
            self.dynamic_resolution_enabled and
            ref_extent is not None):
            full_width = ref_extent[1] - ref_extent[0]
            full_height = ref_extent[3] - ref_extent[2]
            new_width = current_xlim[1] - current_xlim[0]
            new_height = current_ylim[1] - current_ylim[0]
            width_ratio = new_width / full_width if full_width > 0 else 1.0
            height_ratio = new_height / full_height if full_height > 0 else 1.0
            new_zoom_level = max(width_ratio, height_ratio)
            new_zoom_level = max(0.01, min(10.0, new_zoom_level))
            old_zoom_level = getattr(self, 'geotiff_zoom_level', 1.0)
            zoom_change = abs(new_zoom_level - old_zoom_level)
            if zoom_change > 0.05:
                self.geotiff_zoom_level = new_zoom_level
                self._last_user_xlim = current_xlim
                self._last_user_ylim = current_ylim
                if not hasattr(self, '_limit_change_timer'):
                    self._limit_change_timer = QTimer()
                    self._limit_change_timer.setSingleShot(True)
                    self._limit_change_timer.timeout.connect(self._reload_geotiff_at_current_zoom)
                self._limit_change_timer.stop()
                self._limit_change_timer.start(500)

        if hasattr(self, 'show_imagery_basemap_var') and self.show_imagery_basemap_var:
            if not hasattr(self, '_basemap_reload_timer'):
                self._basemap_reload_timer = QTimer()
                self._basemap_reload_timer.setSingleShot(True)
                self._basemap_reload_timer.timeout.connect(self._load_and_plot_basemap)
            self._basemap_reload_timer.stop()
            self._basemap_reload_timer.start(150)
        if hasattr(self, 'show_noaa_charts_var') and self.show_noaa_charts_var:
            if not hasattr(self, '_noaa_charts_reload_timer'):
                self._noaa_charts_reload_timer = QTimer()
                self._noaa_charts_reload_timer.setSingleShot(True)
                self._noaa_charts_reload_timer.timeout.connect(self._load_and_plot_noaa_charts)
            self._noaa_charts_reload_timer.stop()
            self._noaa_charts_reload_timer.start(150)
        if hasattr(self, 'show_eez_var') and self.show_eez_var:
            if not hasattr(self, '_eez_reload_timer'):
                self._eez_reload_timer = QTimer()
                self._eez_reload_timer.setSingleShot(True)
                self._eez_reload_timer.timeout.connect(self._load_and_plot_eez)
            self._eez_reload_timer.stop()
            self._eez_reload_timer.start(200)

    def _zoom_to_plan(self):
        all_lats = []
        all_lons = []

        # Add survey line points, including each main-line lead-in
        for i, line in enumerate(self.survey_lines_data):
            points = (
                self._accuracy_main_run_points(i, line)
                if hasattr(self, "_accuracy_main_run_points")
                else line
            )
            for p in points:
                all_lats.append(p[0])
                all_lons.append(p[1])

        # Add crossline points
        if self.cross_line_data:
            for p in self.cross_line_data:
                all_lats.append(p[0])
                all_lons.append(p[1])

        if all_lats and all_lons:
            min_lat, max_lat = min(all_lats), max(all_lats)
            min_lon, max_lon = min(all_lons), max(all_lons)

            # Add a small buffer (5% of range)
            buffer_lat = (max_lat - min_lat) * 0.05 if (max_lat - min_lat) != 0 else 0.01
            buffer_lon = (max_lon - min_lon) * 0.05 if (max_lon - min_lon) != 0 else 0.01

            xlim = (min_lon - buffer_lon, max_lon + buffer_lon)
            ylim = (min_lat - buffer_lat, max_lat + buffer_lat)
            self._apply_map_zoom_limits_and_reload_geotiff(xlim, ylim)
        else:
            # If nothing to zoom to, just reset view
            self.ax.autoscale_view()
            self._draw_visible_map_canvas()

    def _on_middle_press(self, event):
        # Only handle middle button (button 2)
        if event.button != 2:
            return
        if event.inaxes != self.ax:
            return
        self._pan_start = (event.x, event.y)
        # Store data coordinates as fallback
        if event.xdata is not None and event.ydata is not None:
            self._pan_start_data = (event.xdata, event.ydata)
        self._orig_xlim = self.ax.get_xlim()
        self._orig_ylim = self.ax.get_ylim()
        # Store the correct axes position - check if colorbar exists NOW
        has_colorbar = (hasattr(self, 'elevation_colorbar') and self.elevation_colorbar is not None) or \
                       (hasattr(self, 'slope_colorbar') and self.slope_colorbar is not None)
        if has_colorbar and hasattr(self, '_axes_pos_with_colorbar'):
            # Use the position that was set when colorbar was created
            self._pan_ax_pos = list(self._axes_pos_with_colorbar)  # (left, bottom, width, height)
        else:
            # No colorbar - use full width to fill available space
            self._pan_ax_pos = [0.08, 0.08, 0.87, 0.87]  # [left, bottom, width, height]
        # Set panning mode to prevent resolution updates during pan
        self._panning_mode = True
        # Set a safety timeout to clear panning mode if it gets stuck
        if hasattr(self, '_panning_timeout'):
            self._panning_timeout.stop()
        self._panning_timeout = QTimer()
        self._panning_timeout.setSingleShot(True)
        self._panning_timeout.timeout.connect(self._clear_panning_mode)
        self._panning_timeout.start(5000)

    def _on_middle_motion(self, event):
        if not hasattr(self, '_pan_start'):
            return
        if event.inaxes != self.ax:
            return
        
        # Convert pixel movement to data coordinates
        # Match the original Tkinter version exactly
        inv = self.ax.transData.inverted()
        try:
            x0, y0 = inv.transform((self._pan_start[0], self._pan_start[1]))
            x1, y1 = inv.transform((event.x, event.y))
            dx_data = x0 - x1  # start - current (matches original)
            dy_data = y0 - y1  # start - current (matches original)
        except Exception:
            # Fallback: use data coordinates if available
            if event.xdata is not None and event.ydata is not None and hasattr(self, '_pan_start_data'):
                dx_data = self._pan_start_data[0] - event.xdata
                dy_data = self._pan_start_data[1] - event.ydata
            else:
                return
        
        # Update limits
        # For x: add dx_data (when dragging right, dx_data is negative, so adding it increases limits, shows right)
        # For y: add dy_data (when dragging up, dy_data is negative, so adding it increases limits, shows up)
        new_xlim = (self._orig_xlim[0] + dx_data, self._orig_xlim[1] + dx_data)
        new_ylim = (self._orig_ylim[0] + dy_data, self._orig_ylim[1] + dy_data)
        self.ax.set_xlim(new_xlim)
        self.ax.set_ylim(new_ylim)
        
        # Update stored user limits so reload uses correct position
        self._last_user_xlim = new_xlim
        self._last_user_ylim = new_ylim
        
        # Set aspect ratio with 'datalim' to keep axes position fixed (like original Tkinter version)
        # Don't manually set position - let matplotlib handle it automatically
        try:
            center_lat = (new_ylim[0] + new_ylim[1]) / 2.0
            center_lat_rad = np.radians(center_lat)
            aspect_ratio = 1.0 / np.cos(center_lat_rad)
            aspect_ratio = np.clip(aspect_ratio, 0.1, 10.0)
            # Use 'datalim' to keep axes position fixed - it will adjust limits if needed
            self.ax.set_aspect(aspect_ratio, adjustable='datalim')
        except Exception:
            logger.debug("Error ignored", exc_info=True)
        
        # Use draw_idle() for non-blocking updates during panning
        self._draw_visible_map_canvas()

    def _on_middle_release(self, event):
        # Only handle middle button (button 2)
        if event.button != 2:
            return
        if hasattr(self, '_pan_start'):
            del self._pan_start
            del self._orig_xlim
            del self._orig_ylim
            
            # Store current view limits immediately after panning
            current_xlim = self.ax.get_xlim()
            current_ylim = self.ax.get_ylim()
            self._current_view_limits = (current_xlim, current_ylim)
            
            # Clear panning mode and timeout
            if hasattr(self, '_panning_mode'):
                del self._panning_mode
            if hasattr(self, '_panning_timeout'):
                self._panning_timeout.stop()
                del self._panning_timeout
            
            # Always reload GeoTIFF after panning to ensure data is loaded for the new view area
            # This is especially important when dynamic resolution is enabled, as the loaded data
            # might only cover the previous view area
            if self.geotiff_dataset_original is not None:
                # Get current view limits
                xlim = self.ax.get_xlim()
                ylim = self.ax.get_ylim()
                
                # Check if current view is outside the loaded GeoTIFF extent
                # If so, we definitely need to reload
                needs_reload = False
                if hasattr(self, 'geotiff_extent') and self.geotiff_extent is not None:
                    # Check if view extends beyond loaded extent (with small tolerance)
                    tolerance = 0.01  # degrees
                    if (xlim[0] < self.geotiff_extent[0] - tolerance or
                        xlim[1] > self.geotiff_extent[1] + tolerance or
                        ylim[0] < self.geotiff_extent[2] - tolerance or
                        ylim[1] > self.geotiff_extent[3] + tolerance):
                        needs_reload = True
                
                # Also reload if dynamic resolution is enabled and zoom level changed
                ref_extent = getattr(self, "_dynamic_resolution_reference_extent", lambda: getattr(self, "geotiff_extent", None))()
                if self.dynamic_resolution_enabled and ref_extent is not None:
                    full_width = ref_extent[1] - ref_extent[0]
                    full_height = ref_extent[3] - ref_extent[2]
                    current_width = xlim[1] - xlim[0]
                    current_height = ylim[1] - ylim[0]
                    
                    width_ratio = current_width / full_width if full_width > 0 else 1.0
                    height_ratio = current_height / full_height if full_height > 0 else 1.0
                    new_zoom_level = max(width_ratio, height_ratio)
                    
                    # Update zoom level if it changed significantly
                    if abs(new_zoom_level - self.geotiff_zoom_level) > 0.2:
                        self.geotiff_zoom_level = new_zoom_level
                        needs_reload = True
                
                # Reload if needed
                if needs_reload:
                    # Use a timer to avoid reloading too frequently
                    if hasattr(self, '_pan_timer'):
                        self._pan_timer.stop()
                    self._pan_timer = QTimer()
                    self._pan_timer.setSingleShot(True)
                    self._pan_timer.timeout.connect(self._reload_geotiff_at_current_zoom)
                    self._pan_timer.start(300)  # Short delay to batch rapid panning
                else:
                    # Even if zoom level didn't change, we might need to reload if view moved
                    # outside the currently loaded data extent. Check if we have loaded data array.
                    if hasattr(self, 'geotiff_data_array') and self.geotiff_data_array is not None:
                        # Check if the current view center is significantly outside the loaded extent
                        view_center_x = (xlim[0] + xlim[1]) / 2
                        view_center_y = (ylim[0] + ylim[1]) / 2
                        if hasattr(self, 'geotiff_extent') and self.geotiff_extent is not None:
                            loaded_center_x = (self.geotiff_extent[0] + self.geotiff_extent[1]) / 2
                            loaded_center_y = (self.geotiff_extent[2] + self.geotiff_extent[3]) / 2
                            # If view center moved significantly (more than 50% of view width/height), reload
                            view_width = xlim[1] - xlim[0]
                            view_height = ylim[1] - ylim[0]
                            if (abs(view_center_x - loaded_center_x) > view_width * 0.5 or
                                abs(view_center_y - loaded_center_y) > view_height * 0.5):
                                if hasattr(self, '_pan_timer'):
                                    self._pan_timer.stop()
                                self._pan_timer = QTimer()
                                self._pan_timer.setSingleShot(True)
                                self._pan_timer.timeout.connect(self._reload_geotiff_at_current_zoom)
                                self._pan_timer.start(300)

            # Reload basemap if enabled (after panning)
            if hasattr(self, 'show_imagery_basemap_var') and self.show_imagery_basemap_var:
                self._load_and_plot_basemap()
            # Reload NOAA charts if enabled (after panning)
            if hasattr(self, 'show_noaa_charts_var') and self.show_noaa_charts_var:
                self._load_and_plot_noaa_charts()

    def _zoom_to_pitch_line(self):
        if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
            (lat1, lon1), (lat2, lon2) = self.pitch_line_points
            min_lat, max_lat = min(lat1, lat2), max(lat1, lat2)
            min_lon, max_lon = min(lon1, lon2), max(lon1, lon2)
            # Add a small buffer (5% of range or 0.01 if range is 0)
            buffer_lat = (max_lat - min_lat) * 0.05 if (max_lat - min_lat) != 0 else 0.01
            buffer_lon = (max_lon - min_lon) * 0.05 if (max_lon - min_lon) != 0 else 0.01
            xlim = (min_lon - buffer_lon, max_lon + buffer_lon)
            ylim = (min_lat - buffer_lat, max_lat + buffer_lat)
            self._apply_map_zoom_limits_and_reload_geotiff(xlim, ylim)

    def _zoom_to_line(self):
        """Zoom to the line planning points."""
        if not hasattr(self, 'line_planning_points') or len(self.line_planning_points) < 2:
            self._show_message("info","Zoom to Line", "No line planning points to zoom to.")
            return
        
        lats = [p[0] for p in self.line_planning_points]
        lons = [p[1] for p in self.line_planning_points]
        min_lat, max_lat = min(lats), max(lats)
        min_lon, max_lon = min(lons), max(lons)
        
        # Add a small buffer (5% of range or 0.01 if range is 0)
        buffer_lat = (max_lat - min_lat) * 0.05 if (max_lat - min_lat) != 0 else 0.01
        buffer_lon = (max_lon - min_lon) * 0.05 if (max_lon - min_lon) != 0 else 0.01
        
        xlim = (min_lon - buffer_lon, max_lon + buffer_lon)
        ylim = (min_lat - buffer_lat, max_lat + buffer_lat)
        self._apply_map_zoom_limits_and_reload_geotiff(xlim, ylim)

    def _zoom_to_tab_plan(self, tab_index=None):
        """Zoom the map to the bounds of the plan on the given tab.

        Dispatches by ``param_notebook`` tab index to the per-tab zoom
        helper (Calibration -> ``_zoom_to_any_lines``, Accuracy ->
        ``_zoom_to_plan``, Line -> ``_zoom_to_line``, Backscatter ->
        ``_zoom_to_backscatter_line_or_area``, Performance ->
        ``_zoom_to_performance_lines``).

        ``tab_index`` defaults to the currently active tab, but callers
        like the post-import GMRT callback should pass the tab that
        kicked off the import (the user may have switched tabs while the
        download was running).

        Quietly no-ops when no plan data is present on the target tab,
        so it can be called unconditionally after a GMRT load without
        flashing "No lines to zoom to" dialogs.

        Tab order (see ``app_core._create_widgets``):
            0: Calibration, 1: Accuracy, 2: Line, 3: Backscatter,
            4: Performance, 5: ADCP, then Survey, then Overview.
        """
        if not hasattr(self, "param_notebook"):
            return
        if tab_index is None:
            tab_index = self.param_notebook.currentIndex()

        # Pre-check data presence so the per-tab helpers don't surface
        # their "no lines" info popups when called as a post-load
        # housekeeping step.
        if tab_index == 0:
            has_lines = (
                (getattr(self, "pitch_line_points", None) and len(self.pitch_line_points) == 2)
                or any(len(h) == 2 for h in getattr(self, "heading_lines", []) or [])
                or (getattr(self, "roll_line_points", None) and len(self.roll_line_points) == 2)
            )
            if has_lines and hasattr(self, "_zoom_to_any_lines"):
                self._zoom_to_any_lines()
        elif tab_index == 1:
            has_lines = bool(
                getattr(self, "survey_lines_data", None)
                or getattr(self, "cross_line_data", None)
            )
            if has_lines and hasattr(self, "_zoom_to_plan"):
                self._zoom_to_plan()
        elif tab_index == 2:
            line_pts = getattr(self, "line_planning_points", None)
            if line_pts and len(line_pts) >= 2 and hasattr(self, "_zoom_to_line"):
                self._zoom_to_line()
        elif tab_index == 3:
            has_geom = bool(
                (getattr(self, "backscatter_box_centerline", None) and len(self.backscatter_box_centerline) == 2)
                or (getattr(self, "backscatter_box_vertices", None) and len(self.backscatter_box_vertices) == 4)
            )
            if has_geom and hasattr(self, "_zoom_to_backscatter_line_or_area"):
                self._zoom_to_backscatter_line_or_area()
        elif tab_index == 4:
            has_lines = (
                getattr(self, "performance_test_lines_data", None)
                and len(self.performance_test_lines_data) == 4
            )
            if has_lines and hasattr(self, "_zoom_to_performance_lines"):
                self._zoom_to_performance_lines()
        elif tab_index == 5:
            if self._adcp_plan_has_any_geometry() if hasattr(self, "_adcp_plan_has_any_geometry") else False:
                if hasattr(self, "_zoom_to_adcp_cal"):
                    self._zoom_to_adcp_cal()
        elif tab_index == getattr(self, "survey_tab_index", None):
            points = getattr(self, "survey_center_points", None) or []
            if len(points) >= 2 and hasattr(self, "_zoom_to_survey_plan"):
                self._zoom_to_survey_plan()

    def _zoom_to_any_lines(self):
        # Collect all points from pitch line and heading lines
        points = []
        cal_geod = pyproj.Geod(ellps="WGS84") if pyproj is not None else None
        cal_lead_in_m = self._get_cal_lead_in_m() if hasattr(self, "_get_cal_lead_in_m") else 0.0
        build_cal_points = getattr(self, "_build_calibration_export_points", None)
        if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
            if callable(build_cal_points) and cal_lead_in_m > 0:
                points.extend(build_cal_points('pitch', self.pitch_line_points, cal_geod, cal_lead_in_m))
            else:
                points.extend(self.pitch_line_points)
        if hasattr(self, 'heading_lines') and len(self.heading_lines) == 2:
            for idx, line in enumerate(self.heading_lines):
                if callable(build_cal_points) and cal_lead_in_m > 0 and len(line) == 2:
                    key = 'heading1' if idx == 0 else 'heading2'
                    points.extend(build_cal_points(key, line, cal_geod, cal_lead_in_m))
                else:
                    points.extend(line)
        if hasattr(self, 'roll_line_points') and len(self.roll_line_points) == 2:
            if callable(build_cal_points) and cal_lead_in_m > 0:
                points.extend(build_cal_points('roll', self.roll_line_points, cal_geod, cal_lead_in_m))
            else:
                points.extend(self.roll_line_points)
        if not points:
            self._show_message("info","Zoom to Lines", "No lines to zoom to.")
            return
        lats = [p[0] for p in points]
        lons = [p[1] for p in points]
        min_lat, max_lat = min(lats), max(lats)
        min_lon, max_lon = min(lons), max(lons)
        # Add a small buffer (5% of range or 0.01 if range is 0)
        buffer_lat = (max_lat - min_lat) * 0.05 if (max_lat - min_lat) != 0 else 0.01
        buffer_lon = (max_lon - min_lon) * 0.05 if (max_lon - min_lon) != 0 else 0.01
        
        xlim = (min_lon - buffer_lon, max_lon + buffer_lon)
        ylim = (min_lat - buffer_lat, max_lat + buffer_lat)
        self._apply_map_zoom_limits_and_reload_geotiff(xlim, ylim)

    def _zoom_to_pitch_heading_lines(self):
        # Collect all points from pitch line and heading lines
        points = []
        if hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 2:
            points.extend(self.pitch_line_points)
        if hasattr(self, 'heading_lines') and len(self.heading_lines) == 2:
            for line in self.heading_lines:
                points.extend(line)
        if not points:
            self._show_message("info","Zoom To Pitch/Heading", "No pitch or heading lines to zoom to.")
            return
        lats = [p[0] for p in points]
        lons = [p[1] for p in points]
        min_lat, max_lat = min(lats), max(lats)
        min_lon, max_lon = min(lons), max(lons)
        # Add a small buffer (5% of range or 0.01 if range is 0)
        buffer_lat = (max_lat - min_lat) * 0.05 if (max_lat - min_lat) != 0 else 0.01
        buffer_lon = (max_lon - min_lon) * 0.05 if (max_lon - min_lon) != 0 else 0.01
        xlim = (min_lon - buffer_lon, max_lon + buffer_lon)
        ylim = (min_lat - buffer_lat, max_lat + buffer_lat)
        self._apply_map_zoom_limits_and_reload_geotiff(xlim, ylim)

    def _zoom_to_roll_line(self):
        # Zoom to the area around the roll line only
        if not hasattr(self, 'roll_line_points') or len(self.roll_line_points) != 2:
            self._show_message("info","Zoom to Roll", "No roll line to zoom to.")
            return
        lats = [p[0] for p in self.roll_line_points]
        lons = [p[1] for p in self.roll_line_points]
        min_lat, max_lat = min(lats), max(lats)
        min_lon, max_lon = min(lons), max(lons)
        # Add a small buffer (5% of range or 0.01 if range is 0)
        buffer_lat = (max_lat - min_lat) * 0.05 if (max_lat - min_lat) != 0 else 0.01
        buffer_lon = (max_lon - min_lon) * 0.05 if (max_lon - min_lon) != 0 else 0.01
        xlim = (min_lon - buffer_lon, max_lon + buffer_lon)
        ylim = (min_lat - buffer_lat, max_lat + buffer_lat)
        self._apply_map_zoom_limits_and_reload_geotiff(xlim, ylim)

    def _draw_visible_map_canvas(self):
        """Redraw the matplotlib map only when it is the map on screen.

        The MapLibre view is what the user sees. Hover and pan updates there
        do not need a second draw of the hidden plot canvas.
        """
        if getattr(self, "map_view", None) is not None:
            return
        canvas = getattr(self, "canvas", None)
        if canvas is not None:
            canvas.draw_idle()

    def _on_mouse_motion(self, event):
        """Handle all mouse motion events including hover info, line planning, pitch line, and pick center."""
        if event.inaxes != self.ax:
            self._cancel_eez_hover_lookup()
            if hasattr(self, 'mouse_hover_info_text') and self.mouse_hover_info_text is not None:
                self.mouse_hover_info_text.set_visible(False)
                self.mouse_hover_info_text = None
                self._draw_visible_map_canvas()
            return

        mouse_lon = event.xdata
        mouse_lat = event.ydata

        if mouse_lon is None or mouse_lat is None:
            self._cancel_eez_hover_lookup()
            if hasattr(self, 'mouse_hover_info_text') and self.mouse_hover_info_text is not None:
                self.mouse_hover_info_text.set_visible(False)
                self.mouse_hover_info_text = None
                self._draw_visible_map_canvas()
            return

        if getattr(self, "backscatter_box_draw_mode", False):
            self._cancel_eez_hover_lookup()
            stage = int(getattr(self, "backscatter_box_stage", 0))
            centerline = getattr(self, "backscatter_box_centerline", None)
            if stage == 1 and centerline and centerline[0] is not None:
                (a_lat, a_lon) = centerline[0]
                centerline_m = self._approx_map_distance_m(a_lat, a_lon, mouse_lat, mouse_lon)
                self._set_backscatter_draw_tooltip(centerline_m=centerline_m)
                if hasattr(self, "_backscatter_oriented_box_vertices") and hasattr(self, "_update_backscatter_box_patch"):
                    vertices = self._backscatter_oriented_box_vertices(a_lat, a_lon, mouse_lat, mouse_lon, 0.0)
                    if vertices is not None:
                        self._update_backscatter_box_patch(vertices)
                        self._draw_visible_map_canvas()
            elif stage == 2 and centerline and centerline[0] is not None and centerline[1] is not None:
                (a_lat, a_lon), (b_lat, b_lon) = centerline
                centerline_m = self._approx_map_distance_m(a_lat, a_lon, b_lat, b_lon)
                if (
                    hasattr(self, "_backscatter_half_width_from_point")
                    and hasattr(self, "_backscatter_oriented_box_vertices")
                    and hasattr(self, "_update_backscatter_box_patch")
                ):
                    half_width_m = self._backscatter_half_width_from_point(
                        a_lat, a_lon, b_lat, b_lon, mouse_lat, mouse_lon
                    )
                    self._set_backscatter_draw_tooltip(centerline_m=centerline_m, width_m=(2.0 * half_width_m))
                    vertices = self._backscatter_oriented_box_vertices(a_lat, a_lon, b_lat, b_lon, half_width_m)
                    if vertices is not None:
                        self._update_backscatter_box_patch(vertices)
                        self._draw_visible_map_canvas()
            else:
                self._set_backscatter_draw_tooltip()
            return
        if getattr(self, "backscatter_box_edit_width_mode", False):
            self._cancel_eez_hover_lookup()
            centerline = getattr(self, "backscatter_box_centerline", None)
            if centerline and centerline[0] is not None and centerline[1] is not None:
                (a_lat, a_lon), (b_lat, b_lon) = centerline
                centerline_m = self._approx_map_distance_m(a_lat, a_lon, b_lat, b_lon)
                if (
                    hasattr(self, "_backscatter_half_width_from_point")
                    and hasattr(self, "_backscatter_oriented_box_vertices")
                    and hasattr(self, "_update_backscatter_box_patch")
                ):
                    half_width_m = self._backscatter_half_width_from_point(
                        a_lat, a_lon, b_lat, b_lon, mouse_lat, mouse_lon
                    )
                    self._set_backscatter_draw_tooltip(centerline_m=centerline_m, width_m=(2.0 * half_width_m))
                    vertices = self._backscatter_oriented_box_vertices(a_lat, a_lon, b_lat, b_lon, half_width_m)
                    if vertices is not None:
                        self._update_backscatter_box_patch(vertices)
                        self._draw_visible_map_canvas()
            return
        if getattr(self, "measurement_tool_mode", False):
            start_point = getattr(self, "measurement_start_point", None)
            end_point = getattr(self, "measurement_end_point", None)
            if start_point is not None and end_point is None:
                start_lat, start_lon = start_point
                self._draw_measurement_line_overlay(start_lat, start_lon, mouse_lat, mouse_lon, locked=False)
            self._hover_mouse_lat = mouse_lat
            self._hover_mouse_lon = mouse_lon
            self._update_default_hover_info(mouse_lat, mouse_lon)
            self._schedule_eez_hover_lookup(mouse_lat, mouse_lon)
            self._draw_visible_map_canvas()
            return

        if hasattr(self, 'line_planning_mode') and self.line_planning_mode and len(self.line_planning_points) >= 1:
            self._cancel_eez_hover_lookup()
            self._on_line_planning_motion(event)
            return
        if getattr(self, "_on_survey_draw_motion", None) and self._on_survey_draw_motion(event):
            self._cancel_eez_hover_lookup()
            return

        if hasattr(self, 'pick_pitch_line_mode') and self.pick_pitch_line_mode:
            self._cancel_eez_hover_lookup()
            if len(self.pitch_line_points) == 0:
                if hasattr(self, 'geotiff_data_array') and self.geotiff_data_array is not None:
                    elevation, slope = self._calculate_slope_at_point(mouse_lat, mouse_lon)
                    try:
                        depth_str = f"{abs(elevation):.1f} m" if elevation is not None and not np.isnan(elevation) else "-"
                        slope_str = f"{slope:.1f}°" if slope is not None and not np.isnan(slope) else "-"
                    except Exception:
                        depth_str = "-"
                        slope_str = "-"
                    info_str = f"Depth: {depth_str}\nSlope: {slope_str}"
                    if hasattr(self, 'mouse_hover_info_text') and self.mouse_hover_info_text is not None:
                        self.mouse_hover_info_text.set_text(info_str)
                        self.mouse_hover_info_text.set_visible(True)
                    else:
                        self.mouse_hover_info_text = self.ax.text(0.02, 0.98, info_str, transform=self.ax.transAxes,
                                                                 fontsize=9, va='top', ha='left',
                                                                 bbox=dict(boxstyle='round', facecolor='plum', alpha=0.8),
                                                                 zorder=13)
                    self._draw_visible_map_canvas()
                return
            if len(self.pitch_line_points) == 1:
                lats = [self.pitch_line_points[0][0], mouse_lat]
                lons = [self.pitch_line_points[0][1], mouse_lon]
                if hasattr(self, 'pitch_line_temp_line') and self.pitch_line_temp_line is not None:
                    self.pitch_line_temp_line.set_data(lons, lats)
                else:
                    self.pitch_line_temp_line, = self.ax.plot(lons, lats, color='red', linewidth=2, linestyle='--', alpha=0.7)

                if hasattr(self, 'geotiff_data_array') and self.geotiff_data_array is not None:
                    geod = pyproj.Geod(ellps="WGS84")
                    _, _, line_length_m = geod.inv(lons[0], lats[0], lons[1], lats[1])
                    line_length_nm = line_length_m / 1852.0
                    try:
                        speed_knots = float(self.cal_survey_speed_entry.text()) if hasattr(self, 'cal_survey_speed_entry') else 8.0
                    except Exception:
                        speed_knots = 8.0
                    speed_m_per_h = speed_knots * 1852
                    time_hours = line_length_m / speed_m_per_h if speed_m_per_h > 0 else 0
                    time_minutes = time_hours * 60
                    elevation, slope = self._calculate_slope_at_point(mouse_lat, mouse_lon)
                    try:
                        depth_str = f"{abs(elevation):.1f} m" if elevation is not None and not np.isnan(elevation) else "-"
                        slope_str = f"{slope:.1f}°" if slope is not None and not np.isnan(slope) else "-"
                    except Exception:
                        depth_str = "-"
                        slope_str = "-"
                    info_str = f"Depth: {depth_str}\nSlope: {slope_str}\nLine Length: {line_length_m:.1f} m\nLine Length: {line_length_nm:.3f} nm\nSurvey Time: {time_minutes:.1f} min"
                    if hasattr(self, 'mouse_hover_info_text') and self.mouse_hover_info_text is not None:
                        self.mouse_hover_info_text.set_text(info_str)
                        self.mouse_hover_info_text.set_visible(True)
                    else:
                        self.mouse_hover_info_text = self.ax.text(0.02, 0.98, info_str, transform=self.ax.transAxes,
                                                                 fontsize=9, va='top', ha='left',
                                                                 bbox=dict(boxstyle='round', facecolor='plum', alpha=0.8),
                                                                 zorder=13)
                self._draw_visible_map_canvas()
            return

        if hasattr(self, 'pick_center_mode') and self.pick_center_mode:
            self._cancel_eez_hover_lookup()
            crosshair = getattr(self, "pick_center_crosshair", None)
            if crosshair is not None:
                try:
                    crosshair.remove()
                except (NotImplementedError, ValueError, AttributeError):
                    pass
                self.pick_center_crosshair = None
            self.pick_center_crosshair, = self.ax.plot(mouse_lon, mouse_lat, '+', color='red', markersize=15, markeredgewidth=2)
            self._draw_visible_map_canvas()
            return

        if hasattr(self, 'pick_roll_line_mode') and self.pick_roll_line_mode:
            self._cancel_eez_hover_lookup()
            if len(self.roll_line_points) == 1:
                lats = [self.roll_line_points[0][0], mouse_lat]
                lons = [self.roll_line_points[0][1], mouse_lon]
                if hasattr(self, 'roll_line_temp_line') and self.roll_line_temp_line is not None:
                    self.roll_line_temp_line.set_data(lons, lats)
                else:
                    self.roll_line_temp_line, = self.ax.plot(lons, lats, color='purple', linewidth=2, linestyle='--', alpha=0.7)

                if hasattr(self, 'geotiff_data_array') and self.geotiff_data_array is not None:
                    geod = pyproj.Geod(ellps="WGS84")
                    _, _, line_length_m = geod.inv(lons[0], lats[0], lons[1], lats[1])
                    line_length_nm = line_length_m / 1852.0
                    try:
                        speed_knots = float(self.cal_survey_speed_entry.text()) if hasattr(self, 'cal_survey_speed_entry') else 8.0
                    except Exception:
                        speed_knots = 8.0
                    speed_m_per_h = speed_knots * 1852
                    time_hours = line_length_m / speed_m_per_h if speed_m_per_h > 0 else 0
                    time_minutes = time_hours * 60
                    elevation, slope = self._calculate_slope_at_point(mouse_lat, mouse_lon)
                    try:
                        depth_str = f"{abs(elevation):.1f} m" if elevation is not None and not np.isnan(elevation) else "-"
                        slope_str = f"{slope:.1f}°" if slope is not None and not np.isnan(slope) else "-"
                    except Exception:
                        depth_str = "-"
                        slope_str = "-"
                    info_str = f"Depth: {depth_str}\nSlope: {slope_str}\nLine Length: {line_length_m:.1f} m\nLine Length: {line_length_nm:.3f} nm\nSurvey Time: {time_minutes:.1f} min"
                    if hasattr(self, 'mouse_hover_info_text') and self.mouse_hover_info_text is not None:
                        self.mouse_hover_info_text.set_text(info_str)
                        self.mouse_hover_info_text.set_visible(True)
                    else:
                        self.mouse_hover_info_text = self.ax.text(0.02, 0.98, info_str, transform=self.ax.transAxes,
                                                                 fontsize=9, va='top', ha='left',
                                                                 bbox=dict(boxstyle='round', facecolor='plum', alpha=0.8),
                                                                 zorder=13)
                self._draw_visible_map_canvas()
            return

        if not (hasattr(self, 'line_planning_mode') and self.line_planning_mode or
                hasattr(self, 'pick_pitch_line_mode') and self.pick_pitch_line_mode or
                hasattr(self, 'pick_center_mode') and self.pick_center_mode or
                hasattr(self, 'pick_roll_line_mode') and self.pick_roll_line_mode):

            has_geotiff = hasattr(self, 'geotiff_data_array') and self.geotiff_data_array is not None
            if not has_geotiff and not getattr(self, 'show_eez_var', False):
                self._cancel_eez_hover_lookup()
                if hasattr(self, 'mouse_hover_info_text') and self.mouse_hover_info_text is not None:
                    self.mouse_hover_info_text.set_visible(False)
                    self.mouse_hover_info_text = None
                    self._draw_visible_map_canvas()
                return

            self._hover_mouse_lat = mouse_lat
            self._hover_mouse_lon = mouse_lon
            self._update_default_hover_info(mouse_lat, mouse_lon)
            self._schedule_eez_hover_lookup(mouse_lat, mouse_lon)
            self._draw_visible_map_canvas()

    def _cancel_eez_hover_lookup(self):
        if hasattr(self, '_eez_hover_timer') and self._eez_hover_timer is not None:
            self._eez_hover_timer.stop()
        self._eez_hover_lookup_point = None

    def _schedule_eez_hover_lookup(self, mouse_lat, mouse_lon):
        """Schedule an EEZ point query after cursor dwell."""
        if not (getattr(self, 'show_eez_var', False) and hasattr(self, '_get_eez_geoname_at_point')):
            self._cancel_eez_hover_lookup()
            return
        self._eez_hover_lookup_point = (float(mouse_lat), float(mouse_lon))
        if not hasattr(self, '_eez_hover_timer') or self._eez_hover_timer is None:
            self._eez_hover_timer = QTimer()
            self._eez_hover_timer.setSingleShot(True)
            self._eez_hover_timer.timeout.connect(self._perform_eez_hover_lookup)
        self._eez_hover_timer.stop()
        self._eez_hover_timer.start(450)

    def _perform_eez_hover_lookup(self):
        """Run EEZ query for the most recent dwell point and refresh tooltip."""
        if not (getattr(self, 'show_eez_var', False) and hasattr(self, '_get_eez_geoname_at_point')):
            return
        point = getattr(self, '_eez_hover_lookup_point', None)
        if not point:
            return
        lat, lon = point
        geoname = self._get_eez_geoname_at_point(lat, lon)
        self._hover_eez_lookup_point = point
        self._hover_eez_name = geoname
        # Only refresh if cursor is still near the queried point.
        current_lat = getattr(self, '_hover_mouse_lat', None)
        current_lon = getattr(self, '_hover_mouse_lon', None)
        if current_lat is None or current_lon is None:
            return
        if abs(current_lat - lat) > 0.001 or abs(current_lon - lon) > 0.001:
            return
        self._update_default_hover_info(current_lat, current_lon)
        self._draw_visible_map_canvas()
        if hasattr(self, "_push_maplibre_hover"):
            self._push_maplibre_hover()

    def _update_default_hover_info(self, mouse_lat, mouse_lon, include_measurement=True):
        """Render the default hover text and include EEZ info when enabled."""
        elevation, slope = (None, None)
        if hasattr(self, 'geotiff_data_array') and self.geotiff_data_array is not None:
            elevation, slope = self._calculate_slope_at_point(mouse_lat, mouse_lon)
        try:
            elev_str = f"{elevation:.1f} m" if elevation is not None and not np.isnan(elevation) else "-"
            slope_str = f"{slope:.1f}°" if slope is not None and not np.isnan(slope) else "-"
        except Exception:
            elev_str = "-"
            slope_str = "-"
        lat_str = decimal_degrees_to_ddm(mouse_lat, is_latitude=True)
        lon_str = decimal_degrees_to_ddm(mouse_lon, is_latitude=False)
        info_str = f"Lat: {lat_str}\nLon: {lon_str}\nElevation: {elev_str}\nSlope: {slope_str}"
        if hasattr(self, "_active_kongsberg_depth_modes") and self._active_kongsberg_depth_modes():
            mode_name = self._depth_mode_name_at_elevation(elevation)
            info_str += f"\nDepth Mode: {mode_name if mode_name else '-'}"
        if include_measurement and getattr(self, "measurement_tool_mode", False):
            start_point = getattr(self, "measurement_start_point", None)
            if start_point is None:
                info_str += "\nMeasurement: click first point"
            else:
                end_point = getattr(self, "measurement_end_point", None)
                start_lat, start_lon = start_point
                if end_point is not None:
                    target_lat, target_lon = end_point
                    self._draw_measurement_line_overlay(start_lat, start_lon, target_lat, target_lon, locked=True)
                else:
                    target_lat, target_lon = mouse_lat, mouse_lon
                try:
                    geod = pyproj.Geod(ellps="WGS84")
                    fwd_az, _, distance_m = geod.inv(start_lon, start_lat, target_lon, target_lat)
                    heading = fwd_az % 360.0
                    distance_nm = distance_m / 1852.0
                    if distance_m < 1000.0:
                        info_str += (
                            f"\nDistance: {distance_m:,.1f} m"
                            f"\nDistance: {distance_nm:,.3f} nm"
                            f"\nHeading: {heading:.1f}°"
                        )
                    else:
                        info_str += (
                            f"\nDistance: {distance_m / 1000.0:,.3f} km"
                            f"\nDistance: {distance_nm:,.3f} nm"
                            f"\nHeading: {heading:.1f}°"
                        )
                except Exception:
                    info_str += "\nDistance: -\nHeading: -"
        if getattr(self, 'show_eez_var', False):
            eez_name = None
            lookup_point = getattr(self, '_hover_eez_lookup_point', None)
            if lookup_point and abs(lookup_point[0] - mouse_lat) <= 0.001 and abs(lookup_point[1] - mouse_lon) <= 0.001:
                eez_name = getattr(self, '_hover_eez_name', None)
            else:
                # Point moved; clear stale EEZ name until dwell query refreshes.
                self._hover_eez_name = None
                self._hover_eez_lookup_point = None
            info_str += f"\nEEZ: {eez_name if eez_name else '...'}"
        if hasattr(self, 'mouse_hover_info_text') and self.mouse_hover_info_text is not None:
            self.mouse_hover_info_text.set_text(info_str)
            self.mouse_hover_info_text.set_visible(True)
        else:
            self.mouse_hover_info_text = self.ax.text(0.02, 0.98, info_str, transform=self.ax.transAxes,
                                                     fontsize=9, va='top', ha='left',
                                                     bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8),
                                                     zorder=13)

    def _connect_map_axis_callbacks(self):
        """Reconnect axis limit callbacks after ``_plot_survey_plan`` recreates ``self.ax``."""
        if not hasattr(self, "ax") or self.ax is None:
            return
        if not hasattr(self, "_on_axis_limits_changed"):
            return
        try:
            if hasattr(self, "cid_xlim_changed"):
                self.ax.callbacks.disconnect(self.cid_xlim_changed)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
        try:
            if hasattr(self, "cid_ylim_changed"):
                self.ax.callbacks.disconnect(self.cid_ylim_changed)
        except Exception:
            logger.debug("Error ignored", exc_info=True)
        self.cid_xlim_changed = self.ax.callbacks.connect("xlim_changed", self._on_axis_limits_changed)
        self.cid_ylim_changed = self.ax.callbacks.connect("ylim_changed", self._on_axis_limits_changed)

    def _hide_map_hover_tooltip_for_export(self):
        """Hide on-map hover tooltip (lat/lon, depth, etc.) so exported map PNGs are clean."""
        if hasattr(self, 'mouse_hover_info_text') and self.mouse_hover_info_text is not None:
            self.mouse_hover_info_text.set_visible(False)
        if hasattr(self, 'pitch_line_tooltip_text') and self.pitch_line_tooltip_text is not None:
            self.pitch_line_tooltip_text.set_visible(False)
        if hasattr(self, "_set_travel_direction_arrows_visible"):
            self._set_travel_direction_arrows_visible(False)

    def _on_map_home(self):
        """Zoom to the current tab's survey, or to the whole overview."""
        if hasattr(self, "_overview_tab_is_current") and self._overview_tab_is_current():
            if hasattr(self, "_zoom_overview_home"):
                self._zoom_overview_home()
            return
        if hasattr(self, "_zoom_to_tab_plan"):
            self._zoom_to_tab_plan()

    def _connect_maplibre_bridge(self):
        """Send map clicks, moves, and settled view bounds into the existing handlers."""
        view = getattr(self, "map_view", None)
        if view is None or getattr(self, "_maplibre_bridge_connected", False):
            return
        view.mapClicked.connect(self._on_maplibre_click)
        view.mapPressed.connect(self._on_maplibre_press)
        view.mapReleased.connect(self._on_maplibre_release)
        view.mapMoved.connect(self._on_maplibre_move)
        view.viewChanged.connect(self._on_maplibre_view_changed)
        view.homeClicked.connect(self._on_map_home)
        canvas = getattr(self, "canvas", None)
        if canvas is not None and not getattr(canvas, "_maplibre_cursor_wrapped", False):
            original_set_cursor = canvas.setCursor

            def set_cursor(cursor, _original=original_set_cursor):
                _original(cursor)
                self._push_maplibre_cursor(cursor)

            canvas.setCursor = set_cursor
            canvas._maplibre_cursor_wrapped = True
        self._maplibre_bridge_connected = True
        if hasattr(self, "_sync_maplibre_web_layers"):
            self._sync_maplibre_web_layers()

    def _overview_map_pick_active(self):
        """True while an overview point or survey-end click is waiting."""
        return bool(getattr(self, "_overview_point_pick", None) or getattr(self, "_overview_end_pick", None))

    def _on_maplibre_click(self, lon, lat, button, activity=""):
        if getattr(self, "_overview_map_active", False):
            if (
                int(button) == 1
                and getattr(self, "measurement_tool_mode", False)
                and not self._overview_map_pick_active()
            ):
                try:
                    self._on_plot_click(_MapLibreEvent(getattr(self, "ax", None), lon, lat, button))
                    self._push_maplibre_hover()
                except Exception:
                    traceback.print_exc()
                return
            if int(button) == 1 and self._overview_map_pick_active() and hasattr(self, "_overview_apply_map_click"):
                self._overview_apply_map_click(float(lon), float(lat))
                return
            if int(button) == 1 and activity and hasattr(self, "_overview_select_activity"):
                self._overview_select_activity(activity)
            return
        try:
            self._on_plot_click(_MapLibreEvent(getattr(self, "ax", None), lon, lat, button))
            if hasattr(self, "_sync_maplibre_plan"):
                self._sync_maplibre_plan(fit=False)
            self._push_maplibre_hover()
        except Exception:
            traceback.print_exc()

    def _pick_handle_artists(self):
        """Waypoint handles the user can drag in the active edit mode."""
        artists = []
        if getattr(self, "edit_line_planning_mode", False):
            artists.extend(getattr(self, "line_planning_handles", None) or [])
        if getattr(self, "survey_edit_mode", False):
            artists.extend(getattr(self, "survey_vertex_handles", None) or [])
        if getattr(self, "edit_pitch_line_mode", False):
            artists.append(getattr(self, "pitch_line_start_handle", None))
            artists.append(getattr(self, "pitch_line_end_handle", None))
        if getattr(self, "edit_roll_line_mode", False):
            artists.append(getattr(self, "roll_line_start_handle", None))
            artists.append(getattr(self, "roll_line_end_handle", None))
        if getattr(self, "backscatter_box_move_waypoints_mode", False):
            artists.append(getattr(self, "backscatter_move_start_handle", None))
            artists.append(getattr(self, "backscatter_move_end_handle", None))
        return [artist for artist in artists if artist is not None]

    def _nearest_pick_handle(self, lon, lat):
        """Return the handle nearest the click, within a small fraction of the view."""
        ax = getattr(self, "ax", None)
        if ax is None:
            return None
        x_span = abs(float(ax.get_xlim()[1]) - float(ax.get_xlim()[0])) or 1.0
        y_span = abs(float(ax.get_ylim()[1]) - float(ax.get_ylim()[0])) or 1.0
        best = None
        best_dist = 0.02 ** 2
        for artist in self._pick_handle_artists():
            try:
                offsets = np.asarray(artist.get_offsets(), dtype=float)
            except (TypeError, ValueError, AttributeError):
                continue
            if offsets.ndim != 2 or offsets.shape[1] < 2:
                continue
            for x_value, y_value in offsets[:, :2]:
                if not (np.isfinite(x_value) and np.isfinite(y_value)):
                    continue
                dist = ((lon - x_value) / x_span) ** 2 + ((lat - y_value) / y_span) ** 2
                if dist < best_dist:
                    best_dist = dist
                    best = artist
        return best

    def _on_maplibre_press(self, lon, lat, button):
        """Start a waypoint drag when the press lands on a handle."""
        if getattr(self, "_overview_map_active", False):
            return
        if int(button) != 1:
            return
        artist = self._nearest_pick_handle(float(lon), float(lat))
        if artist is None:
            return
        pick = _MapPickEvent(artist, _MapLibreEvent(getattr(self, "ax", None), lon, lat, 1))
        for name in (
            "_on_line_planning_handle_pick",
            "_on_survey_vertex_pick",
            "_on_pitch_line_handle_pick",
            "_on_roll_line_handle_pick",
            "_on_backscatter_move_handle_pick",
        ):
            handler = getattr(self, name, None)
            if handler is not None:
                handler(pick)

    def _dispatch_handle_drag(self, event, release):
        """Move or drop the handle that a press selected."""
        if getattr(self, "survey_edit_mode", False) and getattr(self, "survey_dragging_vertex", None) is not None:
            if release:
                self._on_survey_vertex_release(event)
            else:
                self._on_survey_vertex_motion(event)
            return True
        if getattr(self, "edit_line_planning_mode", False) and getattr(self, "dragging_line_planning_handle", None) is not None:
            if release:
                self._on_line_planning_handle_release(event)
            else:
                self._on_line_planning_handle_motion(event)
            return True
        if getattr(self, "edit_pitch_line_mode", False) and getattr(self, "dragging_pitch_line_handle", None):
            if release:
                self._on_pitch_line_handle_release(event)
            else:
                self._on_pitch_line_handle_motion(event)
            return True
        if getattr(self, "edit_roll_line_mode", False) and getattr(self, "dragging_roll_line_handle", None):
            if release:
                self._on_roll_line_handle_release(event)
            else:
                self._on_roll_line_handle_motion(event)
            return True
        if getattr(self, "backscatter_box_move_waypoints_mode", False) and getattr(self, "dragging_backscatter_move_handle", None):
            if release:
                self._on_backscatter_move_handle_release(event)
            else:
                self._on_backscatter_move_handle_motion(event)
            return True
        return False

    def _on_maplibre_release(self, lon, lat, button):
        if getattr(self, "_overview_map_active", False):
            return
        event = _MapLibreEvent(getattr(self, "ax", None), lon, lat, button)
        if self._dispatch_handle_drag(event, release=True) and hasattr(self, "_publish_drag_handles"):
            self._publish_drag_handles()

    def _on_maplibre_move(self, lon, lat):
        if getattr(self, "_overview_map_active", False):
            self._on_overview_map_hover(lon, lat)
            return
        try:
            event = _MapLibreEvent(getattr(self, "ax", None), lon, lat)
            if self._dispatch_handle_drag(event, release=False):
                if hasattr(self, "_publish_drag_handles"):
                    self._publish_drag_handles()
                return
            self._on_mouse_motion(event)
            if self._maplibre_motion_needs_redraw() and hasattr(self, "_sync_maplibre_plan"):
                self._sync_maplibre_plan(fit=False)
            self._push_maplibre_hover()
        except Exception:
            traceback.print_exc()

    def _on_overview_map_hover(self, lon, lat):
        """Show latitude, longitude, depth, and slope while the overview map is open."""
        try:
            lon = float(lon)
            lat = float(lat)
        except (TypeError, ValueError):
            return
        if getattr(self, "ax", None) is None:
            return
        measuring = bool(getattr(self, "measurement_tool_mode", False)) and not self._overview_map_pick_active()
        has_geotiff = getattr(self, "geotiff_data_array", None) is not None
        if not measuring and not has_geotiff and not getattr(self, "show_eez_var", False):
            if getattr(self, "mouse_hover_info_text", None) is not None:
                self.mouse_hover_info_text.set_visible(False)
                self.mouse_hover_info_text = None
            self._push_maplibre_hover()
            return
        if measuring:
            start_point = getattr(self, "measurement_start_point", None)
            end_point = getattr(self, "measurement_end_point", None)
            if start_point is not None and end_point is None:
                start_lat, start_lon = start_point
                self._draw_measurement_line_overlay(start_lat, start_lon, lat, lon, locked=False)
        self._hover_mouse_lat = lat
        self._hover_mouse_lon = lon
        self._update_default_hover_info(lat, lon, include_measurement=measuring)
        self._schedule_eez_hover_lookup(lat, lon)
        self._push_maplibre_hover()

    def _maplibre_motion_needs_redraw(self):
        return any(getattr(self, name, False) for name in (
            "measurement_tool_mode",
            "backscatter_box_draw_mode",
            "backscatter_box_edit_width_mode",
            "line_planning_mode",
            "survey_draw_mode",
            "survey_mask_draw_mode",
            "pick_pitch_line_mode",
            "pick_roll_line_mode",
            "pick_center_mode",
        ))

    def _on_maplibre_view_changed(self, west, south, east, north):
        """Keep the hidden axes on the view the user just panned or zoomed to."""
        ax = getattr(self, "ax", None)
        if ax is None or getattr(self, "_maplibre_refreshing_view", False):
            return
        xlim = ax.get_xlim()
        ylim = ax.get_ylim()
        current = (min(xlim), min(ylim), max(xlim), max(ylim))
        incoming = (float(west), float(south), float(east), float(north))
        if max(abs(a - b) for a, b in zip(current, incoming)) < 1e-7:
            if getattr(self, "_programmatic_zoom", False):
                self._recolor_bathy_for_shown_view(west, south, east, north)
            return
        if getattr(self, "_programmatic_zoom", False):
            self._recolor_bathy_for_shown_view(west, south, east, north)
            return
        self._maplibre_refreshing_view = True
        self._maplibre_hold_view = True
        self._setting_limits_programmatically = True
        try:
            ax.set_xlim(west, east)
            ax.set_ylim(south, north)
            # The map reports its startup world view before any grid is loaded.
            # Keeping that as the user's zoom makes a later GeoTIFF draw into the
            # whole world, where the grid is too small to see.
            span_lon = abs(float(east) - float(west))
            span_lat = abs(float(north) - float(south))
            local_view = span_lon < 300 and span_lat < 150
            if local_view or getattr(self, "geotiff_data_array", None) is not None:
                self._last_user_xlim = (west, east)
                self._last_user_ylim = (south, north)
            has_grid = getattr(self, "geotiff_dataset_original", None) is not None
            if has_grid and hasattr(self, "_set_geotiff_zoom_level_for_window"):
                self._set_geotiff_zoom_level_for_window((west, east), (south, north))
            # A small pan inside the loaded grid, at the same sample step, keeps
            # that grid. Contours and EEZ are baked from the axes, so they still redraw.
            covered = (
                has_grid
                and hasattr(self, "_loaded_geotiff_matches_view")
                and self._loaded_geotiff_matches_view((west, east), (south, north))
            )
            if covered:
                if hasattr(self, "_recolor_bathy_for_shown_view"):
                    self._recolor_bathy_for_shown_view(west, south, east, north)
            else:
                if has_grid and hasattr(self, "_load_geotiff_at_resolution"):
                    try:
                        self._load_geotiff_at_resolution()
                    except Exception:
                        traceback.print_exc()
                # EEZ is still drawn in Python and baked into the terrain image, so a pan has to redraw it.
                # The survey lines already on the map are left in place.
                needs_redraw = has_grid or bool(getattr(self, "show_eez_var", False))
                self._maplibre_terrain_only = True
                try:
                    if needs_redraw and hasattr(self, "_plot_survey_plan"):
                        self._plot_survey_plan(preserve_view_limits=True)
                    elif hasattr(self, "_sync_maplibre_bathymetry"):
                        self._sync_maplibre_bathymetry()
                finally:
                    self._maplibre_terrain_only = False
        finally:
            self._setting_limits_programmatically = False
            self._maplibre_hold_view = False
            self._maplibre_refreshing_view = False

    def _push_maplibre_hover(self):
        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "set_hover"):
            return
        info = getattr(self, "mouse_hover_info_text", None)
        text = ""
        if info is not None:
            try:
                if info.get_visible():
                    text = info.get_text() or ""
            except Exception:
                text = ""
        view.set_hover(text)

    def _push_maplibre_cursor(self, cursor):
        view = getattr(self, "map_view", None)
        if view is None or not hasattr(view, "set_cursor"):
            return
        import base64

        from PyQt6.QtCore import QBuffer, QIODevice

        shape = cursor.shape() if isinstance(cursor, QCursor) else cursor
        css = ""
        if shape == Qt.CursorShape.CrossCursor:
            css = "crosshair"
        elif shape == Qt.CursorShape.OpenHandCursor:
            css = "grab"
        elif shape == Qt.CursorShape.ClosedHandCursor:
            css = "grabbing"
        elif shape == Qt.CursorShape.PointingHandCursor:
            css = "pointer"
        elif shape == Qt.CursorShape.BlankCursor:
            css = "none"
        elif isinstance(cursor, QCursor) and shape == Qt.CursorShape.BitmapCursor:
            pixmap = cursor.pixmap()
            if pixmap is not None and not pixmap.isNull():
                buffer = QBuffer()
                buffer.open(QIODevice.OpenModeFlag.WriteOnly)
                pixmap.save(buffer, "PNG")
                encoded = base64.b64encode(bytes(buffer.data())).decode("ascii")
                hot = cursor.hotSpot()
                css = "url(data:image/png;base64,{encoded}) {x} {y}, crosshair".format(
                    encoded=encoded, x=hot.x(), y=hot.y()
                )
            else:
                css = "crosshair"
        view.set_cursor(css)
