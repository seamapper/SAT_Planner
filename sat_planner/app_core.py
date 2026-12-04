"""
SAT Planner application core: SurveyPlanApp main window and core setup.
UNH/CCOM-JHC Shipboard Acceptance Testing (SAT) and Quality Assurance Testing (QAT) Planner.

Copyright (c) 2025, UNH/CCOM-JHC. BSD 3-Clause License (see LICENSE in repo root).
"""
from PyQt6.QtWidgets import (QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout,
                             QGridLayout, QLabel, QLineEdit, QPushButton, QCheckBox,
                             QScrollArea, QTabWidget, QFileDialog, QMessageBox, QDialog,
                             QDialogButtonBox, QSlider, QComboBox, QFrame, QSizePolicy, QProgressBar, QGroupBox,
                             QDoubleSpinBox, QTabBar)
from PyQt6.QtCore import Qt, QThread, pyqtSignal, QTimer, QEvent, QSize, QPoint, QPointF, QRectF
from PyQt6.QtGui import (
    QTextCursor, QColor, QTextCharFormat, QPixmap, QIcon, QImage, QPainter,
    QPainterPath, QPen, QBrush,
)
import matplotlib
matplotlib.use('QtAgg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.colors import LightSource
from matplotlib.figure import Figure
import numpy as np
import os
import sys
import csv
import traceback
import json
import platform
import datetime
import re
import threading
import time

from .constants import (
    DEFAULT_DEPTH_OVERLAY_BANDS,
    DEFAULT_SHADED_RELIEF_CMAP,
    SHADED_RELIEF_CMAP_OPTIONS,
    DEFAULT_SLOPE_OVERLAY_BANDS,
    DEPTH_MODE_NONE_LABEL,
    KONGSBERG_DEPTH_MODE_DISPLAY_LABELS,
)
from . import __version__, CONFIG_FILENAME, GEOSPATIAL_LIBS_AVAILABLE
from .shading import (
    ALTITUDE_RANGE,
    DEFAULT_HILLSHADE_METHOD,
    HILLSHADE_METHODS,
    LIGHT_ALTITUDE,
    LIGHT_AZIMUTH,
    TRUE_VERT_EXAG,
    VERT_EXAG_RANGE,
)
from .utils_ui import (
    show_message as _show_message_fn,
    ask_yes_no as _ask_yes_no_fn,
    ask_ok_cancel as _ask_ok_cancel_fn,
    application_icon,
    media_path,
    get_about_program_info,
)
from .utils_geo import decimal_degrees_to_ddm
from .mixins.basemap_mixin import BasemapMixin
from .mixins.geotiff_mixin import GeoTIFFMixin
from .mixins.plotting_mixin import PlottingMixin
from .mixins.reference_mixin import ReferenceMixin
from .mixins.survey_parsers_mixin import SurveyParsersMixin
from .mixins.gmrt_download_mixin import GMRTDownloadMixin
from .mixins.calibration_mixin import CalibrationMixin
from .mixins.line_planning_mixin import LinePlanningMixin
from .mixins.performance_mixin import PerformanceMixin
from .mixins.adcp_mixin import AdcpMixin
from .mixins.profiles_mixin import ProfilesMixin
from .mixins.map_interaction_mixin import MapInteractionMixin
from .mixins.export_import_mixin import ExportImportMixin
from .mixins.config_mixin import ConfigMixin
from .mixins.deferred_params_mixin import DeferredParamsMixin
from .mixins.overview_mixin import OverviewMixin
from .mixins.survey_mapping_mixin import SurveyMappingMixin
from .bathymetry_download import DownloadBathymetryDialog
from .map_options_dialog import MapOptionsDialog
from .maplibre import MapLibreView


class SurveyPlanApp(BasemapMixin, GeoTIFFMixin, PlottingMixin, ReferenceMixin, SurveyParsersMixin, GMRTDownloadMixin, CalibrationMixin, LinePlanningMixin, PerformanceMixin, AdcpMixin, ProfilesMixin, MapInteractionMixin, ExportImportMixin, ConfigMixin, DeferredParamsMixin, OverviewMixin, SurveyMappingMixin, QMainWindow):
    CONFIG_FILENAME = CONFIG_FILENAME  # from package

    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"UNH/CCOM-JHC - SAT Planner - v{__version__} - pjohnson@ccom.unh.edu")
        icon = application_icon()
        if not icon.isNull():
            self.setWindowIcon(icon)

        # Set minimum window size
        self.setMinimumSize(1600, 1110)
        self.setWindowState(Qt.WindowState.WindowMaximized)

        # Central widget for main layout
        self.central_widget = QWidget()
        self.setCentralWidget(self.central_widget)
        self.main_layout = QVBoxLayout(self.central_widget)  # Changed to vertical for profile at bottom
        self.main_layout.setContentsMargins(5, 5, 5, 5)  # Add some margins

        # Create horizontal layout for params and plot
        self.content_layout = QHBoxLayout()
        self.content_layout.setContentsMargins(0, 0, 0, 0)

        # Initialize figure and axes with fixed size
        self.figure = Figure(figsize=(12, 10))  # Increased size for better visibility
        self.ax = self.figure.add_subplot(111)
        self.figure.subplots_adjust(left=0.085, right=0.99, top=0.95, bottom=0.08)

        # Set fixed plot window limits (global extent that will be maintained)
        # These will be the default limits when no GeoTIFF is loaded
        self.fixed_xlim = (-180, 180)  # Global longitude range
        self.fixed_ylim = (-90, 90)    # Global latitude range

        # Store the current plot limits (will be updated when GeoTIFF is loaded)
        self.current_xlim = self.fixed_xlim
        self.current_ylim = self.fixed_ylim

        self.survey_lines_data = []  # Stores [(lat1, lon1), (lat2, lon2)] for each line
        self.cross_line_data = []  # Stores [(lat1, lon1), (lat2, lon2)] for the crossline
        self.central_point_coords = (None, None)  # Stores (lat, lon) of central point
        self.accuracy_central_point_coords = (None, None)  # Accuracy tab center; do not reuse for performance-only maps

        self.geotiff_dataset_original = None  # Original rasterio dataset (keeps its CRS)
        self.current_geotiff_path = None  # Path of the currently loaded GeoTIFF (for suggested export names)
        self.topography_geotiff_path = None
        self.topography_data_array = None
        self.topography_extent = None
        self.topography_hillshade_plot = None
        self.topography_image_plot = None
        # Short tag for Download Data origin (GMRT/GEBCO/NCEI/CCOM); None for Load GeoTIFF / unknown
        self.current_geotiff_bathy_source_tag = None
        self.geotiff_data_array = None  # NumPy array of *reprojected* GeoTIFF elevation data (WGS84)
        self.geotiff_extent = None  # [left, right, bottom, top] of *reprojected* data
        self.geotiff_image_plot = None  # Matplotlib imshow object for GeoTIFF
        self.geotiff_hillshade_plot = None  # Matplotlib imshow object for hillshade
        self.slope_colorbar = None  # To store the colorbar object for slope visualization
        self.elevation_colorbar = None  # To store the colorbar object for elevation visualization

        # Dynamic resolution variables
        self.geotiff_full_resolution = None  # Store full resolution data for dynamic loading
        self.geotiff_current_resolution = None  # Current resolution being displayed
        self.geotiff_zoom_level = 1.0  # Current zoom level (1.0 = full resolution)
        self.geotiff_zoom_threshold = 0.1  # Zoom threshold for switching to higher resolution
        self.dynamic_resolution_enabled = True  # Toggle for dynamic resolution feature
        self.geotiff_nan_value = -99999.0  # Sentinel values equal to this are treated as NaN

        # Restored: Variable for controlling elevation/slope overlay
        self.geotiff_display_mode = "elevation_dyn"  # Shaded Relief (dyn V.E. curve + elevation overlay)

        self.hillshade_vs_slope_viz_mode = "hillshade"  # "hillshade" or "slope_viz" (for main underlay)
        self.show_depth_modes_var = False
        self.depth_mode_system_var = DEPTH_MODE_NONE_LABEL

        # On-screen colorbar. Off until the user turns it on; the choice is saved.
        self.show_map_colorbar_var = False
        # Survey tabs start with bathymetry, topography, and imagery on.
        # Overview starts with imagery on and the two grids off.
        # A loaded survey or overview file can replace the set for that tab.
        self._survey_layer_visibility = {"bathymetry": True, "topography": True, "imagery": True}
        self._overview_layer_visibility = {"bathymetry": False, "topography": False, "imagery": True}
        self.show_bathymetry_var = True
        self.show_topography_var = True
        # On-screen legend. Off until the user turns it on; the choice is saved.
        self.show_map_legend_var = False
        # Waypoint and endpoint names. On until the user hides them.
        self.show_point_labels_var = True
        # Names drawn along survey lines. Off until the user turns them on.
        self.show_line_labels_var = False
        # Time in the middle of each overview activity. Off until the user turns it on.
        self.show_overview_activity_time_var = False

        # Contour display variables
        self.show_contours_var = False  # Default to off
        self.contour_plot = None  # Store contour plot object for removal/update
        # On-screen contour picture size. On until the user turns it off; the choice is saved.
        self.high_res_screenshot_var = True
        # Hillshade method chosen in Map Options. Saved.
        self.hillshade_method = DEFAULT_HILLSHADE_METHOD
        # True-scale hillshade light. Saved.
        self.hillshade_vert_exag = TRUE_VERT_EXAG
        self.hillshade_azimuth = LIGHT_AZIMUTH
        self.hillshade_altitude = LIGHT_ALTITUDE

        # Slope overlay display variables
        self.show_slope_overlay_var = False  # Default to off
        self.slope_overlay_bands = [dict(band) for band in DEFAULT_SLOPE_OVERLAY_BANDS]
        self.slope_overlay_min_var = self.slope_overlay_bands[0]["min"]
        self.slope_overlay_max_var = self.slope_overlay_bands[0]["max"]
        self.slope_overlay_color_hex = self.slope_overlay_bands[0]["color_hex"]
        self.slope_overlay_opacity = 40  # percent; matches former fixed alpha 0.4
        self.slope_overlay_image_plot = None  # Store slope overlay plot object for removal/update

        # Depth overlay display variables
        self.show_depth_overlay_var = False  # Default to off
        self.depth_overlay_bands = [dict(band) for band in DEFAULT_DEPTH_OVERLAY_BANDS]
        self.depth_overlay_opacity = 40
        self.depth_overlay_image_plot = None

        # Backscatter bathymetry analysis: slope band overlay (magenta), separate from GeoTIFF "Slopes" overlay
        self.backscatter_slope_areas_show_var = False
        self.backscatter_slope_areas_color_hex = "#ff00ff"
        self.backscatter_slope_filter_enabled_var = True
        self.backscatter_slope_areas_opacity_percent = 40.0
        self.backscatter_slope_min_deg = 0.0
        self.backscatter_slope_max_deg = 2.0
        self.backscatter_slope_areas_overlay_plot = None
        self.backscatter_depth_filter_enabled_var = False
        self.backscatter_depth_min_m = 0.0
        self.backscatter_depth_max_m = 11000.0
        self.backscatter_min_area_enabled_var = False
        self.backscatter_min_area_m2 = 0.0
        self.backscatter_extent_filter_enabled_var = False
        self.backscatter_min_width_m = 0.0
        self.backscatter_min_height_m = 0.0

        # Backscatter GeoTIFF (separate grid, warped to match current bathymetry array shape/extent)
        self.backscatter_geotiff_path = None
        self.backscatter_raster_array = None
        self.backscatter_raster_bands = []
        self.backscatter_is_rgb = False
        self.backscatter_selected_band = 1  # 1=Red, 2=Green, 3=Blue
        self.backscatter_nan_value = -9999.0
        self.show_backscatter_var = True
        self.backscatter_raster_plot = None
        self.backscatter_percent_clip_enabled = True
        self.backscatter_percent_clip_min = 0.5
        self.backscatter_percent_clip_max = 0.5
        self.backscatter_box_draw_mode = False
        self.backscatter_box_edit_width_mode = False
        self.backscatter_box_move_waypoints_mode = False
        self.backscatter_box_stage = 0  # 0: first point, 1: second point, 2: width click
        self.backscatter_move_start_handle = None
        self.backscatter_move_end_handle = None
        self.dragging_backscatter_move_handle = None
        self.backscatter_move_edit_line = None
        self.backscatter_move_pick_cid = None
        self.backscatter_move_motion_cid = None
        self.backscatter_move_release_cid = None
        self.backscatter_box_centerline = None  # ((lat1, lon1), (lat2, lon2))
        self.backscatter_box_width_point = None  # (lat, lon) width-side click used for deterministic rectified axis direction
        self.backscatter_box_vertices = None  # [(lon,lat)x4]
        self.backscatter_box_half_width_m = None
        self.backscatter_box_patch = None
        self.backscatter_box_centerline_line = None
        self.backscatter_box_stats = None
        self.backscatter_lead_in_m = 2000.0
        self.backscatter_survey_speed_kn = 8.0
        self.backscatter_swath_ang_deg = 75.0
        self.backscatter_sv_mps = 1500.0
        self.backscatter_stats_dialog = None
        self.backscatter_stats_canvas = None
        self.backscatter_stats_img_ax = None
        self.backscatter_stats_ax = None
        self.backscatter_stats_text_label = None

        # Variable for the new line length multiplier slider
        self.line_length_multiplier = 8.0  # Default multiplier
        # Variable for the new distance between lines multiplier slider
        self.dist_between_lines_multiplier = 1.0  # Default multiplier
        # Depth at last picked point (from GeoTIFF click); used so separation multiplier updates distance when sliding
        self._depth_at_picked_point = None

        # Initialize the picking mode state
        self.pick_center_mode = False
        self.measurement_tool_mode = False
        self.measurement_start_point = None  # (lat, lon)
        self.measurement_end_point = None  # (lat, lon) once locked by second click
        self.measurement_line_artist = None

        # Pyproj transformers
        self.geod = None  # Geodetic object for precise distance/bearing on ellipsoid
        self.local_proj_transformer = None  # For transforming lat/lon to local projected CRS (easting, northing)
        self.wgs84_transformer = None  # For transforming local projected CRS back to WGS84
        self.geotiff_to_wgs84_transformer = None  # For transforming GeoTIFF CRS to WGS84 for display
        self.wgs84_to_geotiff_transformer = None  # For transforming WGS84 to GeoTIFF's original CRS for picking

        self.pitch_line_points = []  # Stores [(lat1, lon1), (lat2, lon2)] for pitch line
        self.pick_pitch_line_mode = False  # Flag for pitch line picking mode
        self.edit_pitch_line_mode = False  # Flag for pitch line editing mode
        self.pitch_line_start_handle = None  # Draggable handle for start point
        self.pitch_line_end_handle = None  # Draggable handle for end point
        self.dragging_pitch_line_handle = None  # Which handle is being dragged
        self.pitch_line_temp_line = None  # Temporary line during drawing
        self.pitch_line_annotation = None  # Annotation for pitch line
        self.pitch_line_tooltip = None  # Tooltip widget
        self.pitch_line_tooltip_text = None  # Tooltip text
        self.pitch_line_edit_line = None  # Temporary line during editing
        self.heading_lines = []  # Stores two heading lines as [(lat1, lon1), (lat2, lon2)]
        self.roll_line_points = []  # Stores [(lat1, lon1), (lat2, lon2)] for roll line
        self.pick_roll_line_mode = False  # Flag for roll line picking mode
        self.edit_roll_line_mode = False  # Flag for roll line editing mode
        self.roll_line_start_handle = None  # Draggable handle for start point
        self.roll_line_end_handle = None  # Draggable handle for end point
        self.dragging_roll_line_handle = None  # Which handle is being dragged
        self.roll_line_edit_line = None  # Temporary line during editing

        # --- Add state for line planning ---
        self.line_planning_mode = False
        self.line_planning_points = []
        self.line_planning_line = None
        self.edit_line_planning_mode = False
        self.line_planning_handles = []
        self.dragging_line_planning_handle = None
        self.line_planning_edit_line = None

        # Mapping survey: a line the user can reshape, then optional offset lines.
        self.survey_draw_mode = False
        self.survey_edit_mode = False
        self.survey_center_points = []
        self.survey_offset_m = 100.0
        self.survey_lead_in_m = 0.0
        self.survey_offset_count = 1
        self.survey_offset_side = "both"
        self.survey_offsets_applied = False
        self.survey_start_edge = None
        self.survey_start_vertex = None
        self.survey_pick_start_mode = False
        self.survey_mask_points = []
        self.survey_mask_draft = []
        self.survey_mask_draw_mode = False
        self.survey_temp_line = None
        self.survey_vertex_handles = []
        self.survey_dragging_vertex = None
        self.survey_tab_index = None

        # ADCP calibration circles
        self.adcp_circle1_center = None
        self.adcp_circle1_start = None
        self.adcp_circle1_segments = []
        self.adcp_circle2_center = None
        self.adcp_circle2_start = None
        self.adcp_circle2_segments = []
        self.adcp_pick_mode = None

        # Track previous tab for clearing on tab switch
        self.previous_tab_index = 0
        self._map_startup_tab_index = 0
        self.tab_switch_initialized = False  # Flag to prevent clearing on first tab change

        # Pitch/center/hover motion (line planning in LinePlanningMixin)
        def _on_pitch_line_motion(self, event):
            if not (hasattr(self, 'pick_pitch_line_mode') and self.pick_pitch_line_mode and hasattr(self, 'pitch_line_points') and len(self.pitch_line_points) == 1):
                # Remove info text if present
                if hasattr(self, 'pitch_line_info_text') and self.pitch_line_info_text is not None:
                    self.pitch_line_info_text.set_visible(False)
                    self.pitch_line_info_text = None
                    self.canvas.draw_idle()
                return
            if event.inaxes != self.ax:
                return
            start_lat, start_lon = self.pitch_line_points[0]
            cur_lat, cur_lon = event.ydata, event.xdata
            if cur_lat is None or cur_lon is None:
                # Remove info text if present
                if hasattr(self, 'pitch_line_info_text') and self.pitch_line_info_text is not None:
                    self.pitch_line_info_text.set_visible(False)
                    self.pitch_line_info_text = None
                    self.canvas.draw_idle()
                return
            # Calculate length, azimuth, and time
            try:
                import pyproj
                geod = pyproj.Geod(ellps="WGS84")
                az12, az21, dist = geod.inv(start_lon, start_lat, cur_lon, cur_lat)
                # Get speed from cal_survey_speed_entry if available, else default to 8 knots
                try:
                    speed_knots = float(self.cal_survey_speed_entry.text())
                except Exception:
                    speed_knots = 8.0
                speed_m_per_h = speed_knots * 1852
                time_hours = dist / speed_m_per_h if speed_m_per_h > 0 else 0
                time_minutes = time_hours * 60
            except Exception:
                az12 = float('nan')
                dist = float('nan')
                time_minutes = float('nan')
            lat_str = decimal_degrees_to_ddm(cur_lat, is_latitude=True)
            lon_str = decimal_degrees_to_ddm(cur_lon, is_latitude=False)
            info_str = f"Lat: {lat_str}\nLon: {lon_str}\nLength: {dist:.1f} m\nAzimuth: {az12:.1f}°\nTime: {time_minutes:.1f} min"
            if hasattr(self, 'pitch_line_info_text') and self.pitch_line_info_text is not None:
                self.pitch_line_info_text.set_text(info_str)
                self.pitch_line_info_text.set_visible(True)
            else:
                self.pitch_line_info_text = self.ax.text(0.02, 0.98, info_str, transform=self.ax.transAxes, fontsize=9, va='top', ha='left', bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.7), zorder=10)
            self.canvas.draw_idle()

        # Add mouse motion event for pick center mode
        def _on_pick_center_motion(self, event):
            if not (hasattr(self, 'pick_center_mode') and self.pick_center_mode):
                # Remove info text if present
                if hasattr(self, 'pick_center_info_text') and self.pick_center_info_text is not None:
                    self.pick_center_info_text.set_visible(False)
                    self.pick_center_info_text = None
                    self.canvas.draw_idle()
                return
            if event.inaxes != self.ax:
                return
            cur_lat, cur_lon = event.ydata, event.xdata
            if cur_lat is None or cur_lon is None:
                # Remove info text if present
                if hasattr(self, 'pick_center_info_text') and self.pick_center_info_text is not None:
                    self.pick_center_info_text.set_visible(False)
                    self.pick_center_info_text = None
                    self.canvas.draw_idle()
                return
            # Get depth and slope at this point
            elevation, slope = self._calculate_slope_at_point(cur_lat, cur_lon)
            try:
                depth_str = f"{abs(elevation):.1f} m" if elevation is not None and not np.isnan(elevation) else "-"
                slope_str = f"{slope:.1f}°" if slope is not None and not np.isnan(slope) else "-"
            except Exception:
                depth_str = "-"
                slope_str = "-"
            lat_str = decimal_degrees_to_ddm(cur_lat, is_latitude=True)
            lon_str = decimal_degrees_to_ddm(cur_lon, is_latitude=False)
            info_str = f"Lat: {lat_str}\nLon: {lon_str}\nDepth: {depth_str}\nSlope: {slope_str}"
            if hasattr(self, 'pick_center_info_text') and self.pick_center_info_text is not None:
                self.pick_center_info_text.set_text(info_str)
                self.pick_center_info_text.set_visible(True)
            else:
                self.pick_center_info_text = self.ax.text(0.02, 0.98, info_str, transform=self.ax.transAxes, fontsize=9, va='top', ha='left', bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.7), zorder=10)
            self.canvas.draw_idle()

        # Add mouse motion event for general info over GeoTIFF
        def _on_geotiff_hover_motion(self, event):
            # This method is now replaced by _on_mouse_motion
            pass

        # Patch pitch/center/hover motion methods into self
        self._on_pitch_line_motion = _on_pitch_line_motion.__get__(self)
        self._on_pick_center_motion = _on_pick_center_motion.__get__(self)
        self._on_geotiff_hover_motion = _on_geotiff_hover_motion.__get__(self)

        self._create_widgets()

        # Add info panel for profile plot (initialize before drawing profile)
        self.profile_info_text = None

        # Create the profile plot widgets BEFORE layout
        self.profile_fig = Figure(figsize=(3, 2.2))
        self.profile_ax = self.profile_fig.add_subplot(111)
        self.profile_canvas = FigureCanvas(self.profile_fig)
        self.profile_widget = self.profile_canvas
        self.profile_canvas.mpl_connect("motion_notify_event", self._on_profile_cursor_motion)
        self.profile_canvas.mpl_connect("figure_leave_event", self._hide_profile_cursor)
        self._show_profile_planning_placeholder()

        # Slope profile checkbox for profile plot
        self.show_slope_profile_var = True
        self.slope_profile_checkbox = QCheckBox("Show Slope Profile")
        self.slope_profile_checkbox.setChecked(self.show_slope_profile_var)
        self.slope_profile_checkbox.stateChanged.connect(self._on_slope_profile_checkbox_changed)

        # Imagery Basemap checkbox
        if not hasattr(self, 'imagery_basemap_checkbox'):
            self.show_imagery_basemap_var = True
            self.imagery_basemap_checkbox = QCheckBox("Imagery Basemap")
            self.imagery_basemap_checkbox.setChecked(self.show_imagery_basemap_var)
            self.imagery_basemap_checkbox.stateChanged.connect(self._toggle_imagery_basemap)
            if not hasattr(self, 'basemap_image_plot'):
                self.basemap_image_plot = None

        # NOAA ENC Charts checkbox and opacity slider
        if not hasattr(self, 'noaa_charts_checkbox'):
            self.show_noaa_charts_var = False
            self.noaa_charts_checkbox = QCheckBox("NOAA ENC Charts")
            self.noaa_charts_checkbox.setChecked(self.show_noaa_charts_var)
            self.noaa_charts_checkbox.stateChanged.connect(self._toggle_noaa_charts)
            self.noaa_charts_opacity = 50
            self.noaa_charts_opacity_slider = QSlider(Qt.Orientation.Horizontal)
            self.noaa_charts_opacity_slider.setMinimum(0)
            self.noaa_charts_opacity_slider.setMaximum(100)
            self.noaa_charts_opacity_slider.setValue(self.noaa_charts_opacity)
            self.noaa_charts_opacity_slider.setMaximumWidth(100)
            self.noaa_charts_opacity_slider.setEnabled(False)
            self.noaa_charts_opacity_slider.valueChanged.connect(self._update_noaa_charts_opacity)
            self.noaa_charts_opacity_label = QLabel(f"Opacity: {self.noaa_charts_opacity}%")
            self.noaa_charts_opacity_label.setEnabled(False)
            if not hasattr(self, 'noaa_charts_image_plot'):
                self.noaa_charts_image_plot = None
            self.show_eez_var = False
            self.eez_checkbox = QCheckBox("Show EEZs")
            self.eez_checkbox.setChecked(self.show_eez_var)
            self.eez_checkbox.stateChanged.connect(self._toggle_eez_layer)
            self.eez_opacity = 80
            self.eez_opacity_label = QLabel(f"Opacity: {self.eez_opacity}%")
            self.eez_opacity_label.setEnabled(False)
            self.eez_opacity_slider = QSlider(Qt.Orientation.Horizontal)
            self.eez_opacity_slider.setMinimum(0)
            self.eez_opacity_slider.setMaximum(100)
            self.eez_opacity_slider.setValue(self.eez_opacity)
            self.eez_opacity_slider.setMaximumWidth(100)
            self.eez_opacity_slider.setEnabled(False)
            self.eez_opacity_slider.valueChanged.connect(self._update_eez_opacity)
            if not hasattr(self, 'eez_image_plot'):
                self.eez_image_plot = None
            self.visualization_shapefile_geometries = []
            self.visualization_shapefile_paths = []
            self.add_shapefile_btn = QPushButton("Add Shapefile")
            self.add_shapefile_btn.clicked.connect(self._on_visualization_shapefile_button_clicked)
            self.add_shapefile_btn.setToolTip("Load a polygon/line shapefile for map visualization only.")

        # About button (only create once)
        if not hasattr(self, 'about_btn'):
            self.about_btn = QPushButton("About This Program")
            self.about_btn.clicked.connect(self._show_about_dialog)

        self._setup_layout()
        self._setup_map_options_overlay()

        # Connect Matplotlib click event for 'Pick Center from GeoTIFF'
        self.cid_click = self.canvas.mpl_connect('button_press_event', self._on_plot_click)
        # Connect Matplotlib scroll event for zoom
        self.cid_scroll = self.canvas.mpl_connect('scroll_event', self._on_scroll)
        # Connect Matplotlib motion event for real-time info display
        self.cid_motion = self.canvas.mpl_connect('motion_notify_event', self._on_mouse_motion)
        # Connect middle mouse button for panning
        self.cid_middle_press = self.canvas.mpl_connect('button_press_event', self._on_middle_press)
        self.cid_middle_motion = self.canvas.mpl_connect('motion_notify_event', self._on_middle_motion)
        self.cid_middle_release = self.canvas.mpl_connect('button_release_event', self._on_middle_release)
        # Connect draw event for dynamic colormap scaling
        self.cid_draw = self.canvas.mpl_connect('draw_event', self._on_draw_event_update_colormap)
        # Connect axis limit change events for dynamic resolution (toolbar zoom/pan support)
        self.cid_xlim_changed = self.ax.callbacks.connect('xlim_changed', self._on_axis_limits_changed)
        self.cid_ylim_changed = self.ax.callbacks.connect('ylim_changed', self._on_axis_limits_changed)
        if hasattr(self, "_connect_maplibre_bridge"):
            self._connect_maplibre_bridge()

        # Initialize buttons states based on library availability
        if not GEOSPATIAL_LIBS_AVAILABLE:
            self._show_message("warning","Missing Libraries",
                                   f"Some geospatial libraries are not found. "
                                   "GeoTIFF and Shapefile export features will be disabled. "
                                   "Install with: pip install rasterio pyproj fiona shapely")
            self.load_geotiff_btn.setEnabled(False)
            # Restored: Enable/disable for elevation_slope_combo
            if hasattr(self, 'elevation_slope_combo'):
                self.elevation_slope_combo.setEnabled(False)
            if hasattr(self, 'shaded_relief_cmap_combo'):
                self.shaded_relief_cmap_combo.setEnabled(False)
            if hasattr(self, 'pick_center_btn'):
                self.pick_center_btn.setEnabled(False)
            if hasattr(self, 'performance_pick_center_btn'):
                self.performance_pick_center_btn.setEnabled(False)
            if hasattr(self, 'remove_geotiff_btn'):
                self.remove_geotiff_btn.setEnabled(False)  # Disable Remove GeoTIFF button
            if hasattr(self, 'zoom_to_geotiff_btn'):
                self.zoom_to_geotiff_btn.setEnabled(False)
            if hasattr(self, 'add_shapefile_btn'):
                self.add_shapefile_btn.setEnabled(False)
            if hasattr(self, 'backscatter_slope_min_spin'):
                self.backscatter_slope_min_spin.setEnabled(False)
                self.backscatter_slope_max_spin.setEnabled(False)
                self.backscatter_show_slope_areas_checkbox.setEnabled(False)
            if hasattr(self, 'backscatter_depth_filter_checkbox'):
                self.backscatter_depth_filter_checkbox.setEnabled(False)
                self.backscatter_depth_min_m_entry.setEnabled(False)
                self.backscatter_depth_max_m_entry.setEnabled(False)
            if hasattr(self, 'backscatter_min_area_checkbox'):
                self.backscatter_min_area_checkbox.setEnabled(False)
                self.backscatter_min_area_m2_entry.setEnabled(False)
            if hasattr(self, 'backscatter_extent_checkbox'):
                self.backscatter_extent_checkbox.setEnabled(False)
                self.backscatter_min_width_m_entry.setEnabled(False)
                self.backscatter_min_height_m_entry.setEnabled(False)
            if hasattr(self, 'load_backscatter_geotiff_btn'):
                self.load_backscatter_geotiff_btn.setEnabled(False)
                self.show_backscatter_checkbox.setEnabled(False)
            if hasattr(self, 'backscatter_draw_box_btn'):
                self.backscatter_draw_box_btn.setEnabled(False)
            if hasattr(self, 'backscatter_edit_width_btn'):
                self.backscatter_edit_width_btn.setEnabled(False)
            if hasattr(self, 'backscatter_move_waypoints_btn'):
                self.backscatter_move_waypoints_btn.setEnabled(False)
            if hasattr(self, 'backscatter_show_info_btn'):
                self.backscatter_show_info_btn.setEnabled(False)
            if hasattr(self, 'shared_import_btn'):
                self.shared_import_btn.setEnabled(False)
            if hasattr(self, 'shared_export_btn'):
                self.shared_export_btn.setEnabled(False)
            if hasattr(self, 'backscatter_download_gmrt_checkbox'):
                self.backscatter_download_gmrt_checkbox.setEnabled(False)
            if hasattr(self, 'backscatter_gmrt_buffer_spin'):
                self.backscatter_gmrt_buffer_spin.setEnabled(False)
            if hasattr(self, 'backscatter_split_topo_depths_checkbox'):
                self.backscatter_split_topo_depths_checkbox.setEnabled(False)
            if hasattr(self, 'backscatter_show_stats_btn'):
                self.backscatter_show_stats_btn.setEnabled(False)
            if hasattr(self, 'backscatter_clear_box_btn'):
                self.backscatter_clear_box_btn.setEnabled(False)
            if hasattr(self, 'backscatter_zoom_to_line_btn'):
                self.backscatter_zoom_to_line_btn.setEnabled(False)
            if hasattr(self, 'backscatter_remove_line_btn'):
                self.backscatter_remove_line_btn.setEnabled(False)
            if hasattr(self, 'backscatter_lead_in_entry'):
                self.backscatter_lead_in_entry.setEnabled(False)
            if hasattr(self, 'backscatter_survey_speed_entry'):
                self.backscatter_survey_speed_entry.setEnabled(False)
            if hasattr(self, 'backscatter_swath_ang_entry'):
                self.backscatter_swath_ang_entry.setEnabled(False)
            if hasattr(self, 'backscatter_sv_entry'):
                self.backscatter_sv_entry.setEnabled(False)
            if hasattr(self, 'backscatter_box_width_entry'):
                self.backscatter_box_width_entry.setEnabled(False)

        self._updating_from_code = False  # Flag to prevent recursion

        self.last_used_dir = os.path.expanduser("~")  # Default to user's home directory
        self.last_geotiff_dir = os.path.expanduser("~")  # Default to user's home directory
        self.last_backscatter_dir = os.path.expanduser("~")
        self.last_export_dir = os.path.expanduser("~")  # Default to user's home directory
        # Separate import directories for each survey type
        self.last_cal_import_dir = os.path.expanduser("~")
        self.last_ref_import_dir = os.path.expanduser("~")
        self.last_line_import_dir = os.path.expanduser("~")
        self.last_backscatter_import_dir = os.path.expanduser("~")
        self.last_backscatter_export_dir = os.path.expanduser("~")
        self.last_perf_import_dir = os.path.expanduser("~")
        self.last_adcp_import_dir = os.path.expanduser("~")
        self.last_shapefile_dir = os.path.expanduser("~")
        self.export_type_options = self._default_export_type_options()
        self.gmrt_import_options = self._default_gmrt_import_options()
        self.vert_exag_table = self._default_vert_exag_table()
        self.shaded_relief_cmap = DEFAULT_SHADED_RELIEF_CMAP
        self._load_last_used_dir()
        self._load_last_overview_dir()
        self._load_last_geotiff_dir()
        self._load_last_backscatter_dir()
        self._load_last_backscatter_import_dir()
        self._load_last_backscatter_export_dir()
        self._load_last_export_dir()
        self._load_last_cal_import_dir()
        self._load_last_ref_import_dir()
        self._load_last_line_import_dir()
        self._load_last_perf_import_dir()
        self._load_last_adcp_import_dir()
        self._load_last_shapefile_dir()
        self._load_export_type_options()
        self._load_gmrt_import_options()
        self._load_vert_exag_table()
        self._load_shaded_relief_cmap()
        self._load_show_map_colorbar()
        self._apply_startup_layer_visibility()
        self._load_show_map_legend()
        self._load_show_point_labels()
        self._load_show_line_labels()
        self._load_show_overview_activity_time()
        self._load_high_res_display()
        self._load_hillshade_method()
        self._load_hillshade_light()
        if hasattr(self, "_update_shaded_relief_cmap_button"):
            self._update_shaded_relief_cmap_button()
        self._load_slope_overlay_bands()
        if hasattr(self, "_sync_slope_overlay_band_widgets"):
            self._sync_slope_overlay_band_widgets()
        if hasattr(self, "_sync_slope_overlay_opacity_widget"):
            self._sync_slope_overlay_opacity_widget()
        self._load_depth_overlay_bands()
        if hasattr(self, "_sync_depth_overlay_band_widgets"):
            self._sync_depth_overlay_band_widgets()
        if hasattr(self, "_sync_depth_overlay_opacity_widget"):
            self._sync_depth_overlay_opacity_widget()
        if hasattr(self, "_refresh_visualization_shapefile_button_state"):
            self._refresh_visualization_shapefile_button_state()

        # After self._setup_layout(), connect the motion event for line planning, pitch line, pick center, and geotiff hover
        # Note: These are now handled by the main _on_mouse_motion method

        # Reset pick-center button style when latitude is typed (no plan/export side effects).
        self.central_lat_entry.textChanged.connect(
            lambda: (
                self.pick_center_btn.setStyleSheet("") if hasattr(self, 'pick_center_btn') and self.central_lat_entry.text().strip() else None,
                self.performance_pick_center_btn.setStyleSheet("") if hasattr(self, 'performance_pick_center_btn') and self.central_lat_entry.text().strip() else None
            )
        )

        self._setup_deferred_parameter_bindings()

        # Show window maximized after everything is set up
        # Set window to minimum size on startup
        self.resize(1600, 1110)
        print("Initialization complete, window should be visible")

    # Helper methods for dialog conversions (delegate to utils_ui)
    def _show_message(self, msg_type, title, message):
        return _show_message_fn(self, msg_type, title, message)

    def _ask_yes_no(self, title, message):
        return _ask_yes_no_fn(self, title, message)

    def _ask_ok_cancel(self, title, message):
        return _ask_ok_cancel_fn(self, title, message)

    def _show_about_dialog(self):
        """Show About dialog with program information."""
        dialog = QDialog(self)
        dialog.setWindowTitle("About This Program")
        dialog.setMinimumWidth(500)
        dialog.setMinimumHeight(400)

        layout = QVBoxLayout(dialog)
        layout.setSpacing(15)
        layout.setContentsMargins(20, 20, 20, 20)

        about = get_about_program_info(source_path=__file__)

        program_name = QLabel(about["title"])
        program_name.setStyleSheet("font-size: 16pt; font-weight: bold;")
        program_name.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout.addWidget(program_name)

        date_label = QLabel(f"Frozen On: {about['compile_date']}")
        date_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        date_label.setStyleSheet("font-size: 10pt; color: #a0a0a0;")
        layout.addWidget(date_label)

        logo_path = about["logo_path"]
        if os.path.exists(logo_path):
            logo_label = QLabel()
            pixmap = QPixmap(logo_path)
            if pixmap.width() > 300:
                pixmap = pixmap.scaledToWidth(300, Qt.TransformationMode.SmoothTransformation)
            logo_label.setPixmap(pixmap)
            logo_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
            layout.addWidget(logo_label)

        author_label = QLabel(about["author"])
        author_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        author_label.setStyleSheet("font-size: 12pt; font-weight: bold; margin-top: 10px;")
        layout.addWidget(author_label)

        email_label = QLabel(about["email"])
        email_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        email_label.setStyleSheet("font-size: 10pt; margin-top: 3px;")
        layout.addWidget(email_label)

        institution_label = QLabel(about["institution"])
        institution_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        institution_label.setWordWrap(True)
        institution_label.setStyleSheet("font-size: 10pt; margin-top: 5px;")
        layout.addWidget(institution_label)

        grant_label = QLabel(about["grant"])
        grant_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        grant_label.setWordWrap(True)
        grant_label.setStyleSheet("font-size: 9pt; margin-top: 15px;")
        layout.addWidget(grant_label)

        license_label = QLabel(about["license"])
        license_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        license_label.setWordWrap(True)
        license_label.setStyleSheet("font-size: 9pt; margin-top: 10px;")
        layout.addWidget(license_label)

        layout.addStretch()

        ok_button = QPushButton("OK")
        ok_button.setMaximumWidth(100)
        ok_button.clicked.connect(dialog.accept)
        button_layout = QHBoxLayout()
        button_layout.addStretch()
        button_layout.addWidget(ok_button)
        button_layout.addStretch()
        layout.addLayout(button_layout)

        dialog.exec()

    def _show_export_type_dialog(self):
        """Show export type options dialog."""
        dialog = QDialog(self)
        dialog.setWindowTitle("Export Type Options")
        dialog.setMinimumWidth(420)
        layout = QVBoxLayout(dialog)

        options = getattr(self, "export_type_options", self._default_export_type_options())
        checkbox_specs = [
            ("esri_shapefile", "ESRI Shapefile (.shp)"),
            ("gpkg", "GeoPackage (.gpkg)"),
            ("sis_asciiplan", "SIS ASCIIplan"),
            ("gpx", "GPX"),
            ("text_csv", "Text (.csv)"),
            ("text_txt", "Text (.txt)"),
            ("hypack_lnw", "Hypack (.lnw)"),
            ("kml", "KML (.kml)"),
            ("map_png_high", "Map PNG — high resolution"),
            ("map_png_low", "Map PNG — low resolution (email)"),
            ("profiles_png_high", "Profiles PNG — high resolution"),
            ("profiles_png_low", "Profiles PNG — low resolution (email)"),
            ("geotiff_full", "GeoTIFF (Full)"),
            ("geotiff_view", "GeoTIFF (View)"),
        ]
        checkboxes = {}
        defaults = (
            self._default_export_type_options()
            if hasattr(self, "_default_export_type_options")
            else {}
        )
        for key, label in checkbox_specs:
            cb = QCheckBox(label)
            cb.setChecked(bool(options.get(key, defaults.get(key, False))))
            layout.addWidget(cb)
            checkboxes[key] = cb

        def _on_geotiff_full_toggled(checked):
            if checked:
                checkboxes["geotiff_view"].blockSignals(True)
                checkboxes["geotiff_view"].setChecked(False)
                checkboxes["geotiff_view"].blockSignals(False)

        def _on_geotiff_view_toggled(checked):
            if checked:
                checkboxes["geotiff_full"].blockSignals(True)
                checkboxes["geotiff_full"].setChecked(False)
                checkboxes["geotiff_full"].blockSignals(False)

        checkboxes["geotiff_full"].toggled.connect(_on_geotiff_full_toggled)
        checkboxes["geotiff_view"].toggled.connect(_on_geotiff_view_toggled)

        note_label = QLabel(
            "Always exported: .geojson, *_params.json, and *_info.txt. "
            "GeoTIFF (Full) and GeoTIFF (View) are either/or; both require a loaded GeoTIFF."
        )
        note_label.setWordWrap(True)
        layout.addWidget(note_label)

        button_box = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        button_box.accepted.connect(dialog.accept)
        button_box.rejected.connect(dialog.reject)
        layout.addWidget(button_box)

        if dialog.exec():
            self.export_type_options = self._normalize_geotiff_export_type_options(
                {key: checkboxes[key].isChecked() for key, _ in checkbox_specs}
            )
            self._save_export_type_options()

    def _media_path(self, filename):
        """Return absolute path to a file in the project media directory."""
        return media_path(filename)

    def _setup_map_options_overlay(self):
        """Map overlay icons (options, measurement) and non-modal options dialog."""
        if not hasattr(self, "plot_frame"):
            return

        self.map_options_dialog = None
        self._map_options_icon_active = False
        # Same 29px square as the MapLibre Home and zoom buttons.
        self._map_overlay_icon_size = 29
        icon_size = self._map_overlay_icon_size

        # The map is a native WebEngine window and covers ordinary child widgets.
        # A tool window is a separate window, so these buttons stay above the map and receive clicks.
        self._map_button_bar = QWidget(
            self,
            Qt.WindowType.Tool | Qt.WindowType.FramelessWindowHint | Qt.WindowType.WindowDoesNotAcceptFocus,
        )
        self._map_button_bar.setObjectName("mapButtonBar")
        self._map_button_bar.setAttribute(Qt.WidgetAttribute.WA_ShowWithoutActivating, True)
        self._map_button_bar.setStyleSheet(
            "QWidget#mapButtonBar {"
            " background: #ffffff;"
            " border: 2px solid rgba(0, 0, 0, 0.10);"
            " border-radius: 4px;"
            "}"
            "QWidget#mapButtonBar QPushButton {"
            " background: #ffffff;"
            " border: none;"
            " border-radius: 0px;"
            " padding: 0px;"
            "}"
            "QWidget#mapButtonBar QPushButton:hover {"
            " background: rgba(0, 0, 0, 0.05);"
            "}"
            "QWidget#mapButtonBar QPushButton[active=\"true\"] {"
            " background: rgba(0, 0, 0, 0.10);"
            "}"
            "QWidget#mapButtonBar QPushButton#mapOptionsBtn {"
            " border-top-left-radius: 4px;"
            " border-bottom-left-radius: 4px;"
            "}"
            "QWidget#mapButtonBar QPushButton#mapCameraBtn {"
            " border-top-right-radius: 4px;"
            " border-bottom-right-radius: 4px;"
            "}"
            "QWidget#mapButtonBar QFrame#mapButtonDivider {"
            " background: #dddddd;"
            " border: none;"
            "}"
        )
        bar_layout = QHBoxLayout(self._map_button_bar)
        bar_layout.setContentsMargins(2, 2, 2, 2)
        bar_layout.setSpacing(0)

        def add_divider():
            line = QFrame(self._map_button_bar)
            line.setObjectName("mapButtonDivider")
            line.setFixedSize(1, icon_size)
            bar_layout.addWidget(line)

        self._map_options_icon_off = self._black_figure_icon("layers")
        self.map_options_btn = QPushButton(self._map_button_bar)
        self.map_options_btn.setObjectName("mapOptionsBtn")
        self.map_options_btn.setFlat(True)
        self.map_options_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.map_options_btn.setFixedSize(icon_size, icon_size)
        self.map_options_btn.setIconSize(QSize(icon_size, icon_size))
        self.map_options_btn.setIcon(self._map_options_icon_off)
        self.map_options_btn.setToolTip("Layer Options")
        self.map_options_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.map_options_btn.clicked.connect(self._toggle_map_options_dialog)
        self._set_map_options_icon_active(False)
        bar_layout.addWidget(self.map_options_btn)
        add_divider()

        self._measurement_icon_off = self._black_figure_icon("measure")
        self.measurement_tool_btn = QPushButton(self._map_button_bar)
        self.measurement_tool_btn.setObjectName("mapMeasureBtn")
        self.measurement_tool_btn.setFlat(True)
        self.measurement_tool_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.measurement_tool_btn.setFixedSize(icon_size, icon_size)
        self.measurement_tool_btn.setIconSize(QSize(icon_size, icon_size))
        self.measurement_tool_btn.setIcon(self._measurement_icon_off)
        self.measurement_tool_btn.setToolTip("Measurement Tool")
        self.measurement_tool_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.measurement_tool_btn.clicked.connect(self._toggle_measurement_tool_mode)
        if hasattr(self, "_update_measurement_button_state"):
            self._update_measurement_button_state()
        bar_layout.addWidget(self.measurement_tool_btn)
        add_divider()

        self.map_snapshot_btn = QPushButton(self._map_button_bar)
        self.map_snapshot_btn.setObjectName("mapCameraBtn")
        self.map_snapshot_btn.setFlat(True)
        self.map_snapshot_btn.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.map_snapshot_btn.setFixedSize(icon_size, icon_size)
        self.map_snapshot_btn.setIconSize(QSize(icon_size, icon_size))
        self.map_snapshot_btn.setIcon(self._black_figure_icon("camera"))
        self.map_snapshot_btn.setToolTip("Save or copy a picture of the current map")
        self.map_snapshot_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.map_snapshot_btn.clicked.connect(self._save_map_display_snapshot)
        bar_layout.addWidget(self.map_snapshot_btn)
        self._map_button_bar.adjustSize()
        self._map_button_bar.show()

        self.plot_frame.installEventFilter(self)
        self.installEventFilter(self)
        self._position_map_overlay_buttons()
        if hasattr(self, "map_view"):
            self.map_view.loadFinished.connect(lambda _ok: self._position_map_overlay_buttons())

    def _black_figure_icon(self, kind, box=29):
        """Black figure on a transparent square, the same size as a MapLibre control."""
        screen = self.screen() or QApplication.primaryScreen()
        dpr = screen.devicePixelRatio() if screen is not None else 1.0
        canvas_px = max(box, int(round(box * dpr)))
        image = QImage(canvas_px, canvas_px, QImage.Format.Format_ARGB32_Premultiplied)
        image.fill(0)
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing, True)
        painter.scale(canvas_px / 29.0, canvas_px / 29.0)
        color = QColor(51, 51, 51)
        painter.setPen(Qt.PenStyle.NoPen)
        painter.setBrush(QBrush(color))
        if kind == "layers":
            self._paint_layers_figure(painter)
        elif kind == "measure":
            self._paint_measure_figure(painter, color)
        else:
            self._paint_camera_figure(painter)
        painter.end()
        pixmap = QPixmap.fromImage(image)
        pixmap.setDevicePixelRatio(dpr)
        return QIcon(pixmap)

    def _paint_layers_figure(self, painter):
        """Three stacked sheets, drawn in the same 29px box as the Home icon."""
        path = QPainterPath()
        path.moveTo(14.5, 5.2)
        path.lineTo(23.2, 9.6)
        path.lineTo(14.5, 14.0)
        path.lineTo(5.8, 9.6)
        path.closeSubpath()
        path.moveTo(6.0, 13.2)
        path.lineTo(14.5, 17.6)
        path.lineTo(23.0, 13.2)
        path.lineTo(23.0, 15.5)
        path.lineTo(14.5, 19.9)
        path.lineTo(6.0, 15.5)
        path.closeSubpath()
        path.moveTo(6.0, 17.4)
        path.lineTo(14.5, 21.8)
        path.lineTo(23.0, 17.4)
        path.lineTo(23.0, 19.7)
        path.lineTo(14.5, 24.1)
        path.lineTo(6.0, 19.7)
        path.closeSubpath()
        painter.drawPath(path)

    def _paint_measure_figure(self, painter, color):
        """Distance line with end points and an arrow, in the 29px control box."""
        pen = QPen(color)
        pen.setWidthF(2.1)
        pen.setCapStyle(Qt.PenCapStyle.RoundCap)
        pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
        painter.setPen(pen)
        painter.drawLine(QPointF(7.6, 21.2), QPointF(18.6, 10.2))
        painter.setPen(Qt.PenStyle.NoPen)
        painter.drawEllipse(QPointF(7.6, 21.2), 2.5, 2.5)
        painter.drawEllipse(QPointF(21.2, 7.8), 2.5, 2.5)
        arrow = QPainterPath()
        arrow.moveTo(15.0, 6.6)
        arrow.lineTo(21.4, 8.6)
        arrow.lineTo(17.6, 13.6)
        arrow.closeSubpath()
        painter.drawPath(arrow)

    def _paint_camera_figure(self, painter):
        """Camera silhouette with a clear lens and flash, in the 29px control box."""
        body = QPainterPath()
        body.addRoundedRect(QRectF(5.2, 10.4, 18.6, 12.6), 2.2, 2.2)
        bump = QPainterPath()
        bump.addRoundedRect(QRectF(10.2, 7.0, 6.4, 4.0), 1.1, 1.1)
        painter.drawPath(body)
        painter.drawPath(bump)
        painter.drawEllipse(QPointF(14.5, 16.7), 4.0, 4.0)
        painter.setCompositionMode(QPainter.CompositionMode.CompositionMode_Clear)
        painter.drawEllipse(QPointF(14.5, 16.7), 2.15, 2.15)
        painter.drawEllipse(QPointF(20.4, 14.0), 1.15, 1.15)

    def _set_map_tool_button_active(self, button, active):
        """Shade a map tool button while leaving its black figure in place."""
        if button is None:
            return
        button.setProperty("active", bool(active))
        style = button.style()
        style.unpolish(button)
        style.polish(button)
        button.update()

    def _set_map_options_icon_active(self, active):
        """Mark the Map Options button when its dialog is open."""
        self._map_options_icon_active = bool(active)
        self._set_map_tool_button_active(getattr(self, "map_options_btn", None), active)

    def _position_map_overlay_buttons(self):
        """Keep map overlay icons anchored to the lower-left of the map frame."""
        if not hasattr(self, "plot_frame"):
            return
        margin = 8
        bar = getattr(self, "_map_button_bar", None)
        if bar is not None:
            if not self.isVisible() or self.isMinimized() or not self.plot_frame.isVisible():
                bar.hide()
                return
            bar.adjustSize()
            y = max(margin, self.plot_frame.height() - bar.height() - margin)
            bar.move(self.plot_frame.mapToGlobal(QPoint(margin, y)))
            if not bar.isVisible():
                bar.show()
            bar.raise_()
            return

        gap = 4
        size = getattr(self, "_map_overlay_icon_size", 36)
        y = max(margin, self.plot_frame.height() - size - margin)

        if hasattr(self, "map_options_btn") and self.map_options_btn is not None:
            self.map_options_btn.move(margin, y)
            self.map_options_btn.raise_()

        if hasattr(self, "measurement_tool_btn") and self.measurement_tool_btn is not None:
            x = margin + size + gap
            self.measurement_tool_btn.move(x, y)
            self.measurement_tool_btn.raise_()

    def _position_map_options_button(self):
        """Backward-compatible alias for overlay button positioning."""
        self._position_map_overlay_buttons()

    def _toggle_map_options_dialog(self):
        """Open or close the non-modal Map Options dialog."""
        if self.map_options_dialog is None:
            self.map_options_dialog = MapOptionsDialog(
                self,
                self.imagery_basemap_checkbox,
                self.noaa_charts_checkbox,
                self.noaa_charts_opacity_label,
                self.noaa_charts_opacity_slider,
                self.eez_checkbox,
                self.eez_opacity_label,
                self.eez_opacity_slider,
                self.add_shapefile_btn,
                self.show_contours_checkbox,
                self.contour_interval_entry,
                self.high_res_screenshot_checkbox,
                self.show_slope_overlay_checkbox,
                list(zip(
                    self.slope_overlay_min_entries,
                    self.slope_overlay_max_entries,
                    self.slope_overlay_color_btns,
                )),
                self.slope_overlay_opacity_label,
                self.slope_overlay_opacity_slider,
                self.show_depth_overlay_checkbox,
                list(zip(
                    self.depth_overlay_min_entries,
                    self.depth_overlay_max_entries,
                    self.depth_overlay_color_btns,
                )),
                self.depth_overlay_opacity_label,
                self.depth_overlay_opacity_slider,
                self.elevation_slope_combo,
                self.shaded_relief_cmap_combo,
                self.show_map_colorbar_checkbox,
                self.show_bathymetry_checkbox,
                self.show_topography_checkbox,
                self.hillshade_method_combo,
                self.hillshade_vert_exag_spin,
                self.hillshade_azimuth_spin,
                self.hillshade_altitude_spin,
                self.show_map_legend_checkbox,
                self.show_point_labels_checkbox,
                self.show_line_labels_checkbox,
                self.show_overview_activity_time_checkbox,
                self.dyn_vert_exag_btn,
                self.dynamic_resolution_btn,
            )
            self.map_options_dialog.finished.connect(self._on_map_options_dialog_finished)

        if self.map_options_dialog.isVisible():
            self.map_options_dialog.close()
            return

        overview = hasattr(self, "_overview_tab_is_current") and self._overview_tab_is_current()
        self.map_options_dialog.set_overview_mode(overview)
        self._set_map_options_icon_active(True)
        self.map_options_dialog.show()
        self._place_map_options_dialog()
        self.map_options_dialog.raise_()
        self.map_options_dialog.activateWindow()

    def _place_map_options_dialog(self):
        """Anchor the dialog just above the map options button for its current height."""
        dialog = getattr(self, "map_options_dialog", None)
        btn = getattr(self, "map_options_btn", None)
        if dialog is None or btn is None:
            return
        dialog.adjustSize()
        anchor = btn.mapToGlobal(btn.rect().topLeft())
        height = dialog.frameGeometry().height()
        dialog.move(anchor.x(), max(0, anchor.y() - height - 4))

    def _on_map_options_dialog_finished(self, _result=None):
        """Reset Map Options icon when the dialog closes."""
        self._set_map_options_icon_active(False)

    def eventFilter(self, obj, event):
        watched = obj is getattr(self, "plot_frame", None) or obj is self
        if watched and event.type() in (
            QEvent.Type.Resize,
            QEvent.Type.Move,
            QEvent.Type.Show,
            QEvent.Type.WindowStateChange,
        ):
            self._position_map_overlay_buttons()
        return super().eventFilter(obj, event)

    def _setup_layout(self):
        try:
            # Create vertical layout for right side (map + profile)
            right_side_layout = QVBoxLayout()
            right_side_layout.setContentsMargins(0, 0, 0, 0)

            # Add map plot to right side layout
            if hasattr(self, 'plot_frame'):
                right_side_layout.addWidget(self.plot_frame, 1)  # Stretch factor 1
            else:
                print(f"ERROR: Missing widget - plot_frame: {hasattr(self, 'plot_frame')}")
                return

            # Bottom strip: profile chart and its options.
            if hasattr(self, 'profile_widget') and hasattr(self, 'slope_profile_checkbox'):
                profile_layout = QVBoxLayout()
                profile_layout.setContentsMargins(0, 0, 0, 0)
                profile_layout.addWidget(self.profile_widget)
                checkbox_button_layout = QHBoxLayout()
                checkbox_button_layout.setContentsMargins(0, 2, 0, 0)
                checkbox_button_layout.setSpacing(6)
                self.profile_select_label = QLabel("Select Profile:")
                checkbox_button_layout.addWidget(self.profile_select_label)
                if hasattr(self, "cal_profile_select_combo"):
                    checkbox_button_layout.addWidget(self.cal_profile_select_combo)
                if hasattr(self, "ref_profile_select_combo"):
                    checkbox_button_layout.addWidget(self.ref_profile_select_combo)
                if hasattr(self, "survey_profile_select_combo"):
                    checkbox_button_layout.addWidget(self.survey_profile_select_combo)
                checkbox_button_layout.addWidget(self.slope_profile_checkbox)
                self.bottom_strip_prompt_label = QLabel("")
                self.bottom_strip_prompt_label.setWordWrap(False)
                self.bottom_strip_prompt_label.setStyleSheet(
                    "QLabel { color: rgb(255, 165, 0); font-weight: bold; padding-left: 6px; }"
                )
                checkbox_button_layout.addWidget(self.bottom_strip_prompt_label, 1)
                if hasattr(self, 'about_btn'):
                    checkbox_button_layout.addWidget(self.about_btn)
                profile_layout.addLayout(checkbox_button_layout)
                self._sync_profile_select_row()
                profile_widget = QWidget()
                profile_widget.setLayout(profile_layout)
                profile_widget.setMaximumHeight(250)  # Limit profile height

                bottom_strip_layout = QHBoxLayout()
                bottom_strip_layout.setContentsMargins(0, 0, 0, 0)
                bottom_strip_layout.addWidget(profile_widget, 1)
                bottom_strip_widget = QWidget()
                bottom_strip_widget.setLayout(bottom_strip_layout)
                bottom_strip_widget.setMaximumHeight(250)
                self.bottom_strip_widget = bottom_strip_widget
                right_side_layout.addWidget(bottom_strip_widget)
            else:
                print(f"WARNING: Missing profile widgets - profile_widget: {hasattr(self, 'profile_widget')}, slope_profile_checkbox: {hasattr(self, 'slope_profile_checkbox')}")

            # Create widget to hold right side layout
            right_side_widget = QWidget()
            right_side_widget.setLayout(right_side_layout)

            # Add horizontal layout for params (left, full height) and right side (map + profile)
            if hasattr(self, 'param_scroll'):
                self.content_layout.addWidget(self.param_scroll)
                self.content_layout.addWidget(right_side_widget, 1)  # Stretch factor 1
            else:
                print(f"ERROR: Missing widget - param_scroll: {hasattr(self, 'param_scroll')}")
                return

            # Add content layout to main layout
            self.main_layout.addLayout(self.content_layout, 1)  # stretch factor 1

            # Force update and show
            self.central_widget.update()
            self.central_widget.show()
            print(f"Layout setup completed - param_scroll: {self.param_scroll is not None}, plot_frame: {self.plot_frame is not None}")
            print(f"Main layout children: {self.main_layout.count()}, Content layout children: {self.content_layout.count()}")
        except Exception as e:
            print(f"ERROR in _setup_layout: {e}")
            import traceback
            traceback.print_exc()

    def _quit_app(self):
        """Safely quit the application."""
        if self._ask_ok_cancel("Quit", "Do you want to quit the application?"):
            # Close any open GeoTIFF dataset
            if self.geotiff_dataset_original:
                self.geotiff_dataset_original.close()
            # Clean up matplotlib figure
            if hasattr(self, 'figure'):
                plt.close(self.figure)
            # Destroy the main window
            self.destroy()

    def _open_bathymetry_download_dialog(self, source_name=None):
        """Open (or raise) the unified bathymetry download dialog."""
        if source_name is True or source_name is False:
            source_name = None
        try:
            dlg = getattr(self, "_bathymetry_download_dialog", None)
            if dlg is not None:
                try:
                    if dlg.isVisible():
                        if source_name and hasattr(dlg, "data_source_combo"):
                            idx = dlg.data_source_combo.findText(source_name)
                            if idx >= 0:
                                dlg.data_source_combo.setCurrentIndex(idx)
                        if dlg.isMinimized():
                            dlg.showNormal()
                        dlg.raise_()
                        dlg.activateWindow()
                        return
                except Exception:
                    self._bathymetry_download_dialog = None

            dialog = DownloadBathymetryDialog(self, initial_source=source_name)
            dialog.geotiff_downloaded.connect(self._on_bathymetry_dialog_geotiff_downloaded)
            dialog.finished.connect(self._on_bathymetry_download_dialog_finished)
            self._bathymetry_download_dialog = dialog
            dialog.show()
            dialog.raise_()
            dialog.activateWindow()
        except Exception as e:
            self._show_message(
                "error",
                "Download Bathymetry",
                f"Could not open Download Bathymetry dialog: {e}",
            )

    def _on_bathymetry_download_dialog_finished(self, _result=None):
        self._bathymetry_download_dialog = None

    def _on_bathymetry_dialog_geotiff_downloaded(self, path, topography_path=""):
        """Load a downloaded GeoTIFF into the map and refresh the profile.

        When the download split also wrote a land GeoTIFF, load that file as
        the topography underlay before the bathymetry plot.
        """
        tag = None
        dlg = getattr(self, "_bathymetry_download_dialog", None)
        if dlg is not None:
            source_name = getattr(dlg, "current_data_source", None)
            try:
                from sat_planner.bathymetry_download.data_sources import export_source_tag_for_data_source
                tag = export_source_tag_for_data_source(source_name)
            except Exception:
                tag = None
        if (
            topography_path
            and os.path.isfile(topography_path)
            and hasattr(self, "_load_topography_geotiff_from_path")
        ):
            self._load_topography_geotiff_from_path(topography_path, replot=False)
        if path and hasattr(self, "_load_geotiff_from_path"):
            self._load_geotiff_from_path(path, bathy_source_tag=tag)
        if hasattr(self, "_draw_current_profile"):
            self._draw_current_profile()
        if hasattr(self, "profile_canvas"):
            self.profile_canvas.draw()

    def _sync_profile_select_row(self):
        """Show the profile selector for the open survey tab, on the left of the profile options line."""
        label = getattr(self, "profile_select_label", None)
        tab = self.param_notebook.currentIndex() if hasattr(self, "param_notebook") else -1
        cal = getattr(self, "cal_profile_select_combo", None)
        ref = getattr(self, "ref_profile_select_combo", None)
        survey = getattr(self, "survey_profile_select_combo", None)
        show_cal = tab == 0
        show_ref = tab == 1
        show_survey = tab == getattr(self, "survey_tab_index", None)
        if cal is not None:
            cal.setVisible(show_cal)
        if ref is not None:
            ref.setVisible(show_ref)
        if survey is not None:
            survey.setVisible(show_survey)
        if label is not None:
            label.setVisible(show_cal or show_ref or show_survey)

    def _on_tab_changed(self, event=None):
        """Handle tab change event - update profile plot for active tab."""
        if not hasattr(self, 'param_notebook'):
            return

        try:
            current_tab = self.param_notebook.currentIndex()
            if hasattr(self, "_apply_layer_visibility_for_tab"):
                self._apply_layer_visibility_for_tab(current_tab)
            if current_tab != getattr(self, "_map_startup_tab_index", 0) and hasattr(self, "_dismiss_map_startup"):
                self._dismiss_map_startup()

            if current_tab != getattr(self, "survey_tab_index", -1):
                if getattr(self, "survey_draw_mode", False) and hasattr(self, "_stop_survey_draw"):
                    self._stop_survey_draw(keep_line=len(getattr(self, "survey_center_points", []) or []) >= 2)
                if getattr(self, "survey_mask_draw_mode", False) and hasattr(self, "_stop_survey_mask_draw"):
                    self._stop_survey_mask_draw(keep=len(getattr(self, "survey_mask_draft", []) or []) >= 3)
                if getattr(self, "survey_edit_mode", False) and hasattr(self, "_stop_survey_edit"):
                    self._stop_survey_edit(replot=True)
                if getattr(self, "survey_pick_start_mode", False) and hasattr(self, "canvas_widget"):
                    self.canvas_widget.setCursor(Qt.CursorShape.ArrowCursor)
            elif (
                getattr(self, "survey_mask_draw_mode", False)
                or getattr(self, "survey_pick_start_mode", False)
            ) and hasattr(self, "canvas_widget"):
                if not getattr(self, "survey_edit_mode", False) and not getattr(self, "survey_draw_mode", False):
                    self.canvas_widget.setCursor(Qt.CursorShape.CrossCursor)
            if hasattr(self, "adcp_pick_mode") and self.adcp_pick_mode and current_tab != 5:
                if hasattr(self, "_adcp_set_pick_mode"):
                    self._adcp_set_pick_mode(None)

            # Mark as initialized and update previous tab index
            self.tab_switch_initialized = True
            self.previous_tab_index = current_tab
            if hasattr(self, "_update_shared_survey_io_ui"):
                self._update_shared_survey_io_ui()
            self._sync_profile_select_row()
        except Exception as e:
            print(f"Error in tab change handler: {e}")

        try:
            if hasattr(self, "_on_overview_tab_changed"):
                self._on_overview_tab_changed(current_tab)
        except Exception as e:
            print(f"Error restoring the overview map: {e}")

        dialog = getattr(self, "map_options_dialog", None)
        if dialog is not None:
            overview = hasattr(self, "_overview_tab_is_current") and self._overview_tab_is_current()
            changed = dialog.set_overview_mode(overview)
            if dialog.isVisible() and changed:
                self._place_map_options_dialog()

        # Always update profile plot to show the profile for the active tab
        try:
            self._draw_current_profile()
            # Force immediate canvas update
            if hasattr(self, 'profile_canvas'):
                self.profile_canvas.draw()
        except Exception as e:
            print(f"Error updating profile plot: {e}")

    def _create_widgets(self):
        print("Creating widgets...")
        # --- 1. Tabbed Parameters Section ---
        # Use QScrollArea for scrolling
        _param_col_width = 500
        self.param_scroll = QScrollArea()
        self.param_scroll.setWidgetResizable(True)
        self.param_scroll.setMaximumWidth(_param_col_width)
        self.param_scroll.setMinimumWidth(_param_col_width)  # Keep left parameter column width (px)
        self.param_scroll.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Expanding)
        self.param_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)  # Disable horizontal scrollbar

        param_widget = QWidget()
        param_widget.setMaximumWidth(_param_col_width)
        param_widget.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Preferred)
        param_layout = QVBoxLayout(param_widget)

        # --- GeoTIFF Control GroupBox (above tabs) ---
        geotiff_groupbox = QGroupBox("Bathymetry/Topography GeoTIFFs")
        geotiff_layout = QVBoxLayout(geotiff_groupbox)
        geotiff_layout.setSpacing(0)
        geotiff_layout.setContentsMargins(9, 9, 9, 9)

        # Load GeoTIFF + NaN threshold (half-width each); Zoom / Remove on row below
        geotiff_load_row = QWidget()
        geotiff_load_layout = QHBoxLayout(geotiff_load_row)
        geotiff_load_layout.setContentsMargins(0, 0, 0, 0)
        geotiff_load_layout.setSpacing(4)
        self.load_geotiff_btn = QPushButton("Load Bathymetry GeoTIFF")
        self.load_geotiff_btn.clicked.connect(self._load_geotiff)
        self.load_geotiff_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
        self.load_geotiff_btn.setMinimumWidth(0)
        self.load_geotiff_btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        geotiff_load_layout.addWidget(self.load_geotiff_btn, 1)
        geotiff_nan_frame = QWidget()
        geotiff_nan_layout = QHBoxLayout(geotiff_nan_frame)
        geotiff_nan_layout.setContentsMargins(0, 0, 0, 0)
        geotiff_nan_layout.setSpacing(4)
        geotiff_nan_layout.addWidget(QLabel("NaN Value:"))
        self.geotiff_nan_entry = QLineEdit(f"{self.geotiff_nan_value:g}")
        self.geotiff_nan_entry.setToolTip("Bathymetry values equal to this sentinel value are treated as NaN.")
        geotiff_nan_layout.addWidget(self.geotiff_nan_entry, 1)
        geotiff_load_layout.addWidget(geotiff_nan_frame, 1)
        geotiff_layout.addWidget(geotiff_load_row)
        geotiff_layout.addSpacing(3)

        geotiff_zoom_remove_row = QWidget()
        geotiff_zoom_remove_layout = QHBoxLayout(geotiff_zoom_remove_row)
        geotiff_zoom_remove_layout.setContentsMargins(0, 0, 0, 0)
        geotiff_zoom_remove_layout.setSpacing(4)
        self.zoom_to_geotiff_btn = QPushButton("Zoom to Bathymetry GeoTIFF")
        self.zoom_to_geotiff_btn.clicked.connect(self._zoom_to_geotiff)
        self.zoom_to_geotiff_btn.setEnabled(False)
        self.zoom_to_geotiff_btn.setMinimumWidth(0)
        self.zoom_to_geotiff_btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        geotiff_zoom_remove_layout.addWidget(self.zoom_to_geotiff_btn, 1)
        self.remove_geotiff_btn = QPushButton("Remove Bathymetry GeoTIFF")
        self.remove_geotiff_btn.clicked.connect(self._remove_geotiff)
        self.remove_geotiff_btn.setEnabled(False)
        self.remove_geotiff_btn.setMinimumWidth(0)
        self.remove_geotiff_btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        geotiff_zoom_remove_layout.addWidget(self.remove_geotiff_btn, 1)
        geotiff_layout.addWidget(geotiff_zoom_remove_row)
        geotiff_layout.addSpacing(3)

        download_data_row = QWidget()
        download_data_layout = QHBoxLayout(download_data_row)
        download_data_layout.setContentsMargins(0, 0, 0, 0)
        download_data_layout.setSpacing(6)
        self.download_bathymetry_btn = QPushButton("Download Online Bathymetry")
        self.download_bathymetry_btn.setStyleSheet("QPushButton { color: rgb(255, 165, 0); font-weight: bold; }")
        self.download_bathymetry_btn.setToolTip(
            "Open the interactive bathymetry download dialog (GEBCO, GMRT, NCEI, WGOM-LI-SNE)."
        )
        self.download_bathymetry_btn.clicked.connect(lambda: self._open_bathymetry_download_dialog())
        download_data_layout.addWidget(self.download_bathymetry_btn, 1)
        geotiff_layout.addWidget(download_data_row)
        geotiff_layout.addSpacing(3)

        topography_row = QWidget()
        topography_layout = QHBoxLayout(topography_row)
        topography_layout.setContentsMargins(0, 0, 0, 0)
        topography_layout.setSpacing(4)
        self.load_topography_btn = QPushButton("Load Topography GeoTIFF")
        self.load_topography_btn.clicked.connect(self._toggle_topography_geotiff)
        self.load_topography_btn.setMinimumWidth(0)
        self.load_topography_btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        topography_layout.addWidget(self.load_topography_btn, 1)
        self.remove_topography_btn = QPushButton("Remove Topography GeoTIFF")
        self.remove_topography_btn.clicked.connect(self._unload_topography_geotiff)
        self.remove_topography_btn.setEnabled(False)
        self.remove_topography_btn.setMinimumWidth(0)
        self.remove_topography_btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        topography_layout.addWidget(self.remove_topography_btn, 1)
        geotiff_layout.addWidget(topography_row)
        geotiff_layout.addSpacing(3)

        # Map display / colormap controls (hosted in Map Options dialog)
        self.elevation_slope_combo = QComboBox()
        self.elevation_slope_combo.addItems(
            ["Shaded Relief", "Shaded Slope", "Hillshade", "Slope", *KONGSBERG_DEPTH_MODE_DISPLAY_LABELS.values()]
        )
        self.elevation_slope_combo.setCurrentText("Shaded Relief")
        self.elevation_slope_combo.currentTextChanged.connect(self._on_geotiff_display_mode_changed)
        self.elevation_slope_combo.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.dyn_vert_exag_btn = QPushButton("Vertical Exaggeration")
        self.dyn_vert_exag_btn.clicked.connect(self._open_dyn_vert_exag_dialog)
        self.dyn_vert_exag_btn.setSizePolicy(QSizePolicy.Policy.Fixed, QSizePolicy.Policy.Fixed)
        self.dynamic_resolution_btn = QPushButton("Dyn Res: ON")
        self.dynamic_resolution_btn.clicked.connect(self._toggle_dynamic_resolution)
        self.dynamic_resolution_btn.setMinimumWidth(0)
        self.dynamic_resolution_btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.shaded_relief_cmap_combo = QComboBox()
        for label, cmap_name in SHADED_RELIEF_CMAP_OPTIONS:
            self.shaded_relief_cmap_combo.addItem(label, cmap_name)
        self.shaded_relief_cmap_combo.currentIndexChanged.connect(self._on_shaded_relief_cmap_changed)
        self.show_map_colorbar_checkbox = QCheckBox("Colorbar")
        self.show_map_colorbar_checkbox.setChecked(self.show_map_colorbar_var)
        self.show_map_colorbar_checkbox.stateChanged.connect(self._on_map_colorbar_checkbox_changed)
        self.show_bathymetry_checkbox = QCheckBox("Bathymetry")
        self.show_bathymetry_checkbox.setChecked(self.show_bathymetry_var)
        self.show_bathymetry_checkbox.setToolTip(
            "Show or hide the planning bathymetry. The colorbar stays hidden while this is off."
        )
        self.show_bathymetry_checkbox.stateChanged.connect(self._on_show_bathymetry_checkbox_changed)
        self.show_topography_checkbox = QCheckBox("Topography")
        self.show_topography_checkbox.setChecked(self.show_topography_var)
        self.show_topography_checkbox.stateChanged.connect(self._on_show_topography_checkbox_changed)
        self.hillshade_method_combo = QComboBox()
        for method_key, method_label in HILLSHADE_METHODS:
            self.hillshade_method_combo.addItem(method_label, method_key)
        method_index = self.hillshade_method_combo.findData(self.hillshade_method)
        self.hillshade_method_combo.setCurrentIndex(max(method_index, 0))
        self.hillshade_method_combo.setToolTip(
            "Weighted: four lights spread around the azimuth, the middle two strongest.\n"
            "Multidirectional (USGS/GDAL): lights at azimuth -90, -45, 0 and +45 degrees, "
            "each weighted by how well it lines up with the slope (as gdaldem -multidirectional).\n"
            "Classic: the original average of four opposite lights, using the Vertical Exaggeration table."
        )
        self.hillshade_method_combo.currentIndexChanged.connect(self._on_hillshade_method_changed)
        self.hillshade_vert_exag_spin = QDoubleSpinBox()
        self.hillshade_vert_exag_spin.setRange(*VERT_EXAG_RANGE)
        self.hillshade_vert_exag_spin.setDecimals(1)
        self.hillshade_vert_exag_spin.setSingleStep(0.5)
        self.hillshade_vert_exag_spin.setValue(self.hillshade_vert_exag)
        self.hillshade_vert_exag_spin.setToolTip(
            "Vertical exaggeration of the hillshade. 1 is true relief; it looks the same at every zoom."
        )
        self.hillshade_azimuth_spin = QDoubleSpinBox()
        self.hillshade_azimuth_spin.setRange(0.0, 360.0)
        self.hillshade_azimuth_spin.setDecimals(0)
        self.hillshade_azimuth_spin.setSingleStep(15.0)
        self.hillshade_azimuth_spin.setWrapping(True)
        self.hillshade_azimuth_spin.setSuffix("\u00b0")
        self.hillshade_azimuth_spin.setValue(self.hillshade_azimuth)
        self.hillshade_azimuth_spin.setToolTip(
            "Direction the light comes from, clockwise from north (315 = north-west)."
        )
        self.hillshade_altitude_spin = QDoubleSpinBox()
        self.hillshade_altitude_spin.setRange(*ALTITUDE_RANGE)
        self.hillshade_altitude_spin.setDecimals(0)
        self.hillshade_altitude_spin.setSingleStep(5.0)
        self.hillshade_altitude_spin.setSuffix("\u00b0")
        self.hillshade_altitude_spin.setValue(self.hillshade_altitude)
        self.hillshade_altitude_spin.setToolTip(
            "Height of the light above the horizon. Lower makes the relief stronger."
        )
        for spin in (self.hillshade_vert_exag_spin, self.hillshade_azimuth_spin, self.hillshade_altitude_spin):
            spin.setKeyboardTracking(False)
            spin.valueChanged.connect(self._on_hillshade_light_changed)
        self._sync_hillshade_light_controls()
        self.show_map_legend_checkbox = QCheckBox("Legend")
        self.show_map_legend_checkbox.setChecked(self.show_map_legend_var)
        self.show_map_legend_checkbox.stateChanged.connect(self._on_map_legend_checkbox_changed)
        self.show_point_labels_checkbox = QCheckBox("Point Label")
        self.show_point_labels_checkbox.setChecked(self.show_point_labels_var)
        self.show_point_labels_checkbox.setToolTip("Show or hide names on waypoints and line endpoints")
        self.show_point_labels_checkbox.stateChanged.connect(self._on_point_labels_checkbox_changed)
        self.show_line_labels_checkbox = QCheckBox("Line Label")
        self.show_line_labels_checkbox.setChecked(self.show_line_labels_var)
        self.show_line_labels_checkbox.setToolTip("Show or hide a name drawn along each survey line")
        self.show_line_labels_checkbox.stateChanged.connect(self._on_line_labels_checkbox_changed)
        self.show_overview_activity_time_checkbox = QCheckBox("Activity Time")
        self.show_overview_activity_time_checkbox.setChecked(self.show_overview_activity_time_var)
        self.show_overview_activity_time_checkbox.setToolTip(
            "Show how long each survey, point, and transit takes, in the middle of that activity"
        )
        self.show_overview_activity_time_checkbox.stateChanged.connect(
            self._on_overview_activity_time_checkbox_changed
        )
        self.shaded_relief_cmap_combo.setMinimumWidth(0)
        self.shaded_relief_cmap_combo.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        if hasattr(self, "_update_shaded_relief_cmap_button"):
            self._update_shaded_relief_cmap_button()

        # Contours / slope overlay controls (hosted in Map Options dialog)
        self.show_contours_checkbox = QCheckBox("Contours (m)")
        self.show_contours_checkbox.setChecked(self.show_contours_var)
        self.show_contours_checkbox.stateChanged.connect(self._on_contour_checkbox_changed)
        self.contour_interval_entry = QLineEdit("200")
        self.high_res_screenshot_checkbox = QCheckBox("High Res Display")
        self.high_res_screenshot_checkbox.setChecked(self.high_res_screenshot_var)
        self.high_res_screenshot_checkbox.setToolTip(
            "While contours are shown, draw the depth picture at the map's full screen resolution. Off: about 900 pixels, faster."
        )
        self.high_res_screenshot_checkbox.stateChanged.connect(self._on_high_res_screenshot_changed)
        self.show_slope_overlay_checkbox = QCheckBox("Slopes")
        self.show_slope_overlay_checkbox.setChecked(self.show_slope_overlay_var)
        self.show_slope_overlay_checkbox.stateChanged.connect(self._on_slope_overlay_checkbox_changed)
        self.slope_overlay_min_entries = []
        self.slope_overlay_max_entries = []
        self.slope_overlay_color_btns = []
        slope_range_tooltip = (
            "Enter min and max slope in degrees. "
            "Use '-' for min and/or max to leave this range undefined (it will not be shown)."
        )
        for band_idx in range(len(DEFAULT_SLOPE_OVERLAY_BANDS)):
            min_entry = QLineEdit("-")
            max_entry = QLineEdit("-")
            min_entry.setToolTip(slope_range_tooltip)
            max_entry.setToolTip(slope_range_tooltip)
            color_btn = QPushButton("")
            color_btn.setFixedSize(22, 22)
            color_btn.setToolTip(f"Slope overlay range {band_idx + 1} color")
            color_btn.clicked.connect(
                lambda _checked=False, i=band_idx: self._on_slope_overlay_color_button_clicked(i)
            )
            self.slope_overlay_min_entries.append(min_entry)
            self.slope_overlay_max_entries.append(max_entry)
            self.slope_overlay_color_btns.append(color_btn)
        # Legacy aliases for band 0 (deferred bindings / older references)
        self.slope_overlay_min_entry = self.slope_overlay_min_entries[0]
        self.slope_overlay_max_entry = self.slope_overlay_max_entries[0]
        self.slope_overlay_color_btn = self.slope_overlay_color_btns[0]
        if hasattr(self, "_sync_slope_overlay_band_widgets"):
            self._sync_slope_overlay_band_widgets()
        self.slope_overlay_opacity = int(getattr(self, "slope_overlay_opacity", 40))
        self.slope_overlay_opacity_label = QLabel(f"Opacity: {self.slope_overlay_opacity}%")
        self.slope_overlay_opacity_slider = QSlider(Qt.Orientation.Horizontal)
        self.slope_overlay_opacity_slider.setMinimum(0)
        self.slope_overlay_opacity_slider.setMaximum(100)
        self.slope_overlay_opacity_slider.setValue(self.slope_overlay_opacity)
        self.slope_overlay_opacity_slider.setToolTip("Slope overlay opacity")
        self.slope_overlay_opacity_slider.valueChanged.connect(self._on_slope_overlay_opacity_changed)

        self.show_depth_overlay_checkbox = QCheckBox("Depths")
        self.show_depth_overlay_checkbox.setChecked(self.show_depth_overlay_var)
        self.show_depth_overlay_checkbox.stateChanged.connect(self._on_depth_overlay_checkbox_changed)
        self.depth_overlay_min_entries = []
        self.depth_overlay_max_entries = []
        self.depth_overlay_color_btns = []
        depth_range_tooltip = (
            "Enter min and max depth values. Two positive values are treated as "
            "bathymetric depths and mapped to negative elevations (e.g. 100 to 200 "
            "→ -200 to -100). Use '-' for min and/or max to leave this range undefined."
        )
        for band_idx in range(len(DEFAULT_DEPTH_OVERLAY_BANDS)):
            min_entry = QLineEdit("-")
            max_entry = QLineEdit("-")
            min_entry.setToolTip(depth_range_tooltip)
            max_entry.setToolTip(depth_range_tooltip)
            color_btn = QPushButton("")
            color_btn.setFixedSize(22, 22)
            color_btn.setToolTip(f"Depth overlay range {band_idx + 1} color")
            color_btn.clicked.connect(
                lambda _checked=False, i=band_idx: self._on_depth_overlay_color_button_clicked(i)
            )
            self.depth_overlay_min_entries.append(min_entry)
            self.depth_overlay_max_entries.append(max_entry)
            self.depth_overlay_color_btns.append(color_btn)
        if hasattr(self, "_sync_depth_overlay_band_widgets"):
            self._sync_depth_overlay_band_widgets()
        self.depth_overlay_opacity = int(getattr(self, "depth_overlay_opacity", 40))
        self.depth_overlay_opacity_label = QLabel(f"Opacity: {self.depth_overlay_opacity}%")
        self.depth_overlay_opacity_slider = QSlider(Qt.Orientation.Horizontal)
        self.depth_overlay_opacity_slider.setMinimum(0)
        self.depth_overlay_opacity_slider.setMaximum(100)
        self.depth_overlay_opacity_slider.setValue(self.depth_overlay_opacity)
        self.depth_overlay_opacity_slider.setToolTip("Depth overlay opacity")
        self.depth_overlay_opacity_slider.valueChanged.connect(self._on_depth_overlay_opacity_changed)

        param_layout.addWidget(geotiff_groupbox)

        # Tab rows and the open page sit directly in the left column.
        test_planning = QWidget()
        test_planning.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        self._test_planning_layout = QVBoxLayout(test_planning)
        self._test_planning_layout.setContentsMargins(0, 0, 0, 0)
        self._test_planning_layout.setSpacing(3)

        self.param_notebook = QTabWidget()

        # Selected tab bold (theme colors from palette)
        self.param_notebook.setStyleSheet("QTabBar::tab:selected { font-weight: bold; }")

        self.reference_frame = QWidget()
        self.calibration_frame = QWidget()
        self.line_planning_frame = QWidget()
        self.backscatter_frame = QWidget()
        self.performance_frame = QWidget()
        self.adcp_frame = QWidget()
        self.param_notebook.addTab(self.calibration_frame, "Calibration")
        # Label the second tab as 'Accuracy' instead of 'Reference'
        self.param_notebook.addTab(self.reference_frame, "Accuracy")
        self.param_notebook.addTab(self.line_planning_frame, "Line")
        self.param_notebook.addTab(self.backscatter_frame, "Backscatter")
        self.param_notebook.addTab(self.performance_frame, "Performance")
        self.param_notebook.addTab(self.adcp_frame, "ADCP")
        self.survey_frame = QWidget()
        self.survey_tab_index = self.param_notebook.addTab(self.survey_frame, "Survey")
        self._build_survey_tab()
        self.overview_frame = QWidget()
        self.overview_tab_index = self.param_notebook.addTab(self.overview_frame, "Overview")
        self._build_overview_tab()

        self._test_planning_layout.addWidget(self.param_notebook)
        self._install_two_row_tabs()
        param_layout.addWidget(test_planning)

        self.param_scroll.setWidget(param_widget)

        # Connect tab change signal
        self.param_notebook.currentChanged.connect(self._on_tab_changed)

        # --- Reference Planning Tab (was input_frame) ---
        self.input_frame = self.reference_frame  # For compatibility with rest of code
        ref_layout = self._begin_tab_grid(self.input_frame)
        ref_layout.setColumnStretch(0, 1)  # Labels
        ref_layout.setColumnStretch(1, 2)  # Entries
        ref_layout.setSpacing(3)  # Reduce spacing between groupboxes

        row = 0

        # --- Accuracy Line Parameters GroupBox (formerly Reference) ---
        ref_line_params_groupbox = QGroupBox("Accuracy Line Parameters")
        ref_line_params_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        ref_line_params_layout = QGridLayout(ref_line_params_groupbox)
        ref_line_params_layout.setSpacing(3)
        ref_line_params_layout.setContentsMargins(9, 9, 9, 9)
        ref_line_params_layout.setColumnStretch(0, 1)
        ref_line_params_layout.setColumnStretch(1, 2)

        ref_line_row = 0
        self.pick_center_btn = QPushButton("Pick Center from GeoTIFF")
        self.pick_center_btn.clicked.connect(self._toggle_pick_center_mode)
        self.pick_center_btn.setEnabled(False)  # Disabled initially (no GeoTIFF loaded)
        ref_line_params_layout.addWidget(self.pick_center_btn, ref_line_row, 0, 1, 2)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Central Latitude:"), ref_line_row, 0)
        self.central_lat_entry = QLineEdit()
        ref_line_params_layout.addWidget(self.central_lat_entry, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Central Longitude:"), ref_line_row, 0)
        self.central_lon_entry = QLineEdit()
        ref_line_params_layout.addWidget(self.central_lon_entry, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Central Pt Depth (m):"), ref_line_row, 0)
        self.central_pt_depth_value_label = QLabel("-")
        ref_line_params_layout.addWidget(self.central_pt_depth_value_label, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Number of Lines:"), ref_line_row, 0)
        self.num_lines_entry = QLineEdit("5")
        ref_line_params_layout.addWidget(self.num_lines_entry, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Offset Direction:"), ref_line_row, 0)
        self.offset_direction_combo = QComboBox()
        self.offset_direction_combo.addItems(["North", "South"])
        self.offset_direction_combo.setCurrentIndex(0)
        self.offset_direction_var = "North"
        self.offset_direction_combo.currentTextChanged.connect(lambda text: setattr(self, 'offset_direction_var', text))
        ref_line_params_layout.addWidget(self.offset_direction_combo, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Line Length (m):"), ref_line_row, 0)
        self.line_length_entry = QLineEdit()
        ref_line_params_layout.addWidget(self.line_length_entry, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Heading (deg, 0-360):"), ref_line_row, 0)
        self.heading_entry = QLineEdit("0")
        ref_line_params_layout.addWidget(self.heading_entry, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Distance Between Lines (m):"), ref_line_row, 0)
        self.dist_between_lines_entry = QLineEdit()
        ref_line_params_layout.addWidget(self.dist_between_lines_entry, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Main Line Lead-In (m):"), ref_line_row, 0)
        self.main_line_lead_in_entry = QLineEdit("0")
        self.main_line_lead_in_entry.setToolTip(
            "Extra distance before the start of each main line, in the direction that line is run. 0 leaves the line unchanged."
        )
        ref_line_params_layout.addWidget(self.main_line_lead_in_entry, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Crossline Lead-in/out (m):"), ref_line_row, 0)
        self.bisect_lead_entry = QLineEdit("100")
        ref_line_params_layout.addWidget(self.bisect_lead_entry, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Line Length Multiplier:"), ref_line_row, 0)
        slider_frame_len = QWidget()
        slider_layout_len = QHBoxLayout(slider_frame_len)
        slider_layout_len.setContentsMargins(0, 0, 0, 0)
        self.multiplier_entry_len = QLineEdit(f"{self.line_length_multiplier:.1f}")
        self.multiplier_entry_len.setMaximumWidth(80)
        slider_layout_len.addWidget(self.multiplier_entry_len)
        slider_layout_len.addStretch()
        ref_line_params_layout.addWidget(slider_frame_len, ref_line_row, 1)
        ref_line_row += 1

        ref_line_params_layout.addWidget(QLabel("Separation Multiplier:"), ref_line_row, 0)
        slider_frame_dist = QWidget()
        slider_layout_dist = QHBoxLayout(slider_frame_dist)
        slider_layout_dist.setContentsMargins(0, 0, 0, 0)
        self.multiplier_entry_dist = QLineEdit(f"{self.dist_between_lines_multiplier:.1f}")
        self.multiplier_entry_dist.setMaximumWidth(80)
        slider_layout_dist.addWidget(self.multiplier_entry_dist)
        slider_layout_dist.addStretch()
        ref_line_params_layout.addWidget(slider_frame_dist, ref_line_row, 1)
        ref_line_row += 1

        self.generate_plot_btn = QPushButton("Generate Accuracy Survey Plan")
        self.generate_plot_btn.clicked.connect(self._generate_and_plot)
        ref_line_params_layout.addWidget(self.generate_plot_btn, ref_line_row, 0, 1, 2)


        ref_layout.addWidget(ref_line_params_groupbox, row, 0, 1, 2)
        ref_layout.setRowStretch(row, 0)
        row += 1

        # --- Plot Control GroupBox ---
        ref_plot_control_groupbox = QGroupBox("Accuracy Plot Control")
        ref_plot_control_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        ref_plot_control_layout = QVBoxLayout(ref_plot_control_groupbox)
        ref_plot_control_layout.setSpacing(0)
        ref_plot_control_layout.setContentsMargins(9, 9, 9, 9)

        self.zoom_to_plan_btn = QPushButton("Zoom to Accuracy Survey Plan")
        self.zoom_to_plan_btn.clicked.connect(self._zoom_to_plan)
        ref_plot_control_layout.addWidget(self.zoom_to_plan_btn)
        ref_plot_control_layout.addSpacing(3)

        self.clear_plot_btn = QPushButton("Remove Accuracy Survey Plan")
        self.clear_plot_btn.clicked.connect(self._clear_reference_plan)  # Remove only reference plan lines
        ref_plot_control_layout.addWidget(self.clear_plot_btn)

        ref_layout.addWidget(ref_plot_control_groupbox, row, 0, 1, 2)
        ref_layout.setRowStretch(row, 0)
        row += 1

        # --- Test Plan Info GroupBox ---
        ref_test_plan_info_groupbox = QGroupBox("Accuracy Info")
        ref_test_plan_info_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        ref_test_plan_info_layout = QGridLayout(ref_test_plan_info_groupbox)
        ref_test_plan_info_layout.setSpacing(3)
        ref_test_plan_info_layout.setContentsMargins(9, 9, 9, 9)
        ref_test_plan_info_layout.setColumnStretch(0, 1)
        ref_test_plan_info_layout.setColumnStretch(1, 2)

        ref_test_plan_row = 0
        ref_test_plan_info_layout.addWidget(QLabel("Survey Speed (knots):"), ref_test_plan_row, 0)
        self.survey_speed_entry = QLineEdit("8")
        ref_test_plan_info_layout.addWidget(self.survey_speed_entry, ref_test_plan_row, 1)
        ref_test_plan_row += 1

        ref_test_plan_info_layout.addWidget(QLabel("Turn Time (min):"), ref_test_plan_row, 0)
        self.ref_turn_time_entry = QLineEdit("5")
        ref_test_plan_info_layout.addWidget(self.ref_turn_time_entry, ref_test_plan_row, 1)
        ref_test_plan_row += 1

        ref_test_plan_info_layout.addWidget(QLabel("Number of Crossline Passes:"), ref_test_plan_row, 0)
        self.crossline_passes_entry = QLineEdit("2")
        ref_test_plan_info_layout.addWidget(self.crossline_passes_entry, ref_test_plan_row, 1)
        ref_test_plan_row += 1

        self.ref_profile_select_combo = QComboBox()
        self.ref_profile_select_combo.addItem("Crossline")
        self.ref_profile_select_combo.currentIndexChanged.connect(self._on_accuracy_profile_select_changed)

        self.ref_show_info_btn = QPushButton("Show Accuracy Test Info")
        self.ref_show_info_btn.clicked.connect(self._show_reference_planning_info)
        ref_test_plan_info_layout.addWidget(self.ref_show_info_btn, ref_test_plan_row, 0, 1, 2)

        ref_layout.addWidget(ref_test_plan_info_groupbox, row, 0, 1, 2)
        ref_layout.setRowStretch(row, 0)
        row += 1

        # Add stretch at the bottom to push all groupboxes to the top
        ref_layout.setRowStretch(row, 1)

        # --- Calibration Planning Tab ---
        cal_layout = self._begin_tab_grid(self.calibration_frame)
        cal_layout.setColumnStretch(0, 1)
        cal_layout.setColumnStretch(1, 2)
        cal_layout.setSpacing(3)  # Reduce spacing between groupboxes

        cal_row = 0

        # --- Calibration Line Parameters GroupBox ---
        cal_line_params_groupbox = QGroupBox("Calibration Line Parameters")
        cal_line_params_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        cal_line_params_layout = QGridLayout(cal_line_params_groupbox)
        cal_line_params_layout.setSpacing(3)
        cal_line_params_layout.setContentsMargins(9, 9, 9, 9)
        cal_line_params_layout.setColumnStretch(0, 1)
        cal_line_params_layout.setColumnStretch(1, 2)

        cal_line_row = 0
        self.pick_pitch_line_btn = QPushButton("Draw Pitch Line")
        self.pick_pitch_line_btn.clicked.connect(self._toggle_pick_pitch_line_mode)
        self.edit_pitch_line_btn = QPushButton("Edit Pitch Line")
        self.edit_pitch_line_btn.setEnabled(False)
        self.edit_pitch_line_btn.clicked.connect(self._toggle_edit_pitch_line_mode)
        # Pair Draw/Edit on a single row, each taking half the row width.
        # The grid columns above use a 1:2 stretch ratio for label/field
        # pairs, so wrap the buttons in their own QHBoxLayout (equal
        # stretch) and add that layout across both grid columns.
        pitch_buttons_layout = QHBoxLayout()
        pitch_buttons_layout.setContentsMargins(0, 0, 0, 0)
        pitch_buttons_layout.setSpacing(3)
        pitch_buttons_layout.addWidget(self.pick_pitch_line_btn, 1)
        pitch_buttons_layout.addWidget(self.edit_pitch_line_btn, 1)
        cal_line_params_layout.addLayout(pitch_buttons_layout, cal_line_row, 0, 1, 2)
        cal_line_row += 1

        self.add_heading_lines_btn = QPushButton("Add Heading Lines")
        self.add_heading_lines_btn.setEnabled(False)
        self.add_heading_lines_btn.clicked.connect(self._add_heading_lines_from_pitch_line)
        self.cal_line_offset_entry = QLineEdit()
        # Pair "Add Heading Lines" with the "Line Offset (m)" parameter
        # on a single row: button takes the left half, label + entry
        # share the right half.
        heading_row_layout = QHBoxLayout()
        heading_row_layout.setContentsMargins(0, 0, 0, 0)
        heading_row_layout.setSpacing(3)
        heading_row_layout.addWidget(self.add_heading_lines_btn, 1)
        offset_param_layout = QHBoxLayout()
        offset_param_layout.setContentsMargins(0, 0, 0, 0)
        offset_param_layout.setSpacing(3)
        offset_param_layout.addWidget(QLabel("Line Offset (m):"))
        offset_param_layout.addWidget(self.cal_line_offset_entry, 1)
        heading_row_layout.addLayout(offset_param_layout, 1)
        cal_line_params_layout.addLayout(heading_row_layout, cal_line_row, 0, 1, 2)
        cal_line_row += 1

        self.pick_roll_line_btn = QPushButton("Draw Roll Line")
        self.pick_roll_line_btn.clicked.connect(self._toggle_pick_roll_line_mode)
        self.edit_roll_line_btn = QPushButton("Edit Roll Line")
        self.edit_roll_line_btn.setEnabled(False)
        self.edit_roll_line_btn.clicked.connect(self._toggle_edit_roll_line_mode)
        # Pair Draw/Edit on a single row, each taking half the row width
        # (same convention as the Pitch line pair above).
        roll_buttons_layout = QHBoxLayout()
        roll_buttons_layout.setContentsMargins(0, 0, 0, 0)
        roll_buttons_layout.setSpacing(3)
        roll_buttons_layout.addWidget(self.pick_roll_line_btn, 1)
        roll_buttons_layout.addWidget(self.edit_roll_line_btn, 1)
        cal_line_params_layout.addLayout(roll_buttons_layout, cal_line_row, 0, 1, 2)
        cal_line_row += 1

        self.reverse_line_direction_btn = QPushButton("Reverse Line Direction")
        self.reverse_line_direction_btn.setEnabled(False)
        self.reverse_line_direction_btn.clicked.connect(self._on_reverse_line_direction_clicked)
        cal_line_params_layout.addWidget(self.reverse_line_direction_btn, cal_line_row, 0, 1, 2)
        cal_line_row += 1

        self.clear_cal_lines_btn = QPushButton("Clear Lines")
        self.clear_cal_lines_btn.clicked.connect(self._clear_calibration_lines)
        cal_line_params_layout.addWidget(self.clear_cal_lines_btn, cal_line_row, 0, 1, 2)

        cal_layout.addWidget(cal_line_params_groupbox, cal_row, 0, 1, 2)
        cal_layout.setRowStretch(cal_row, 0)
        cal_row += 1

        # --- Pitch Line Planning Info GroupBox ---
        pitch_line_info_groupbox = QGroupBox("Pitch Line Planning Info")
        pitch_line_info_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        pitch_line_info_layout = QGridLayout(pitch_line_info_groupbox)
        pitch_line_info_layout.setSpacing(3)
        pitch_line_info_layout.setContentsMargins(9, 9, 9, 9)
        pitch_line_info_layout.setColumnStretch(0, 1)
        pitch_line_info_layout.setColumnStretch(1, 2)
        pitch_line_info_layout.setColumnStretch(2, 1)
        pitch_line_info_layout.setColumnStretch(3, 2)

        pitch_info_row = 0
        pitch_line_info_layout.addWidget(QLabel("Min Depth (m):"), pitch_info_row, 0)
        self.pitch_shallowest_depth_label = QLabel("-")
        pitch_line_info_layout.addWidget(self.pitch_shallowest_depth_label, pitch_info_row, 1)

        pitch_line_info_layout.addWidget(QLabel("Max Depth (m):"), pitch_info_row, 2)
        self.pitch_max_depth_label = QLabel("-")
        pitch_line_info_layout.addWidget(self.pitch_max_depth_label, pitch_info_row, 3)
        pitch_info_row += 1

        pitch_line_info_layout.addWidget(QLabel("Mean Depth (m):"), pitch_info_row, 0)
        self.pitch_mean_depth_label = QLabel("-")
        pitch_line_info_layout.addWidget(self.pitch_mean_depth_label, pitch_info_row, 1)

        pitch_line_info_layout.addWidget(QLabel("Med Depth (m):"), pitch_info_row, 2)
        self.pitch_median_depth_label = QLabel("-")
        pitch_line_info_layout.addWidget(self.pitch_median_depth_label, pitch_info_row, 3)
        pitch_info_row += 1

        pitch_line_info_layout.addWidget(QLabel("Min Slope"), pitch_info_row, 0)
        self.pitch_min_slope_label = QLabel("-")
        pitch_line_info_layout.addWidget(self.pitch_min_slope_label, pitch_info_row, 1)

        pitch_line_info_layout.addWidget(QLabel("Max Slope"), pitch_info_row, 2)
        self.pitch_max_slope_label = QLabel("-")
        pitch_line_info_layout.addWidget(self.pitch_max_slope_label, pitch_info_row, 3)

        cal_layout.addWidget(pitch_line_info_groupbox, cal_row, 0, 1, 2)
        cal_layout.setRowStretch(cal_row, 0)
        cal_row += 1

        # --- Roll Line Info GroupBox ---
        roll_line_info_groupbox = QGroupBox("Roll Line Planning Info")
        roll_line_info_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        roll_line_info_layout = QGridLayout(roll_line_info_groupbox)
        roll_line_info_layout.setSpacing(3)
        roll_line_info_layout.setContentsMargins(9, 9, 9, 9)
        roll_line_info_layout.setColumnStretch(0, 1)
        roll_line_info_layout.setColumnStretch(1, 2)
        roll_line_info_layout.setColumnStretch(2, 1)
        roll_line_info_layout.setColumnStretch(3, 2)

        roll_info_row = 0
        roll_line_info_layout.addWidget(QLabel("Min Depth (m):"), roll_info_row, 0)
        self.roll_shallowest_depth_label = QLabel("-")
        roll_line_info_layout.addWidget(self.roll_shallowest_depth_label, roll_info_row, 1)

        roll_line_info_layout.addWidget(QLabel("Max Depth (m):"), roll_info_row, 2)
        self.roll_max_depth_label = QLabel("-")
        roll_line_info_layout.addWidget(self.roll_max_depth_label, roll_info_row, 3)
        roll_info_row += 1

        roll_line_info_layout.addWidget(QLabel("Min Slope"), roll_info_row, 0)
        self.roll_min_slope_label = QLabel("-")
        roll_line_info_layout.addWidget(self.roll_min_slope_label, roll_info_row, 1)

        roll_line_info_layout.addWidget(QLabel("Max Slope"), roll_info_row, 2)
        self.roll_max_slope_label = QLabel("-")
        roll_line_info_layout.addWidget(self.roll_max_slope_label, roll_info_row, 3)

        cal_layout.addWidget(roll_line_info_groupbox, cal_row, 0, 1, 2)
        cal_layout.setRowStretch(cal_row, 0)
        cal_row += 1

        # --- Plot Control GroupBox ---
        cal_plot_control_groupbox = QGroupBox("Calibration Plot Control")
        cal_plot_control_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        cal_plot_control_layout = QVBoxLayout(cal_plot_control_groupbox)
        cal_plot_control_layout.setSpacing(0)
        cal_plot_control_layout.setContentsMargins(9, 9, 9, 9)

        self.zoom_to_all_lines_btn = QPushButton("Zoom to Calibration Plan")
        self.zoom_to_all_lines_btn.clicked.connect(self._zoom_to_any_lines)
        cal_plot_control_layout.addWidget(self.zoom_to_all_lines_btn)
        cal_plot_control_layout.addSpacing(3)

        self.clear_plot_btn_cal = QPushButton("Remove Calibration Plan")
        self.clear_plot_btn_cal.clicked.connect(self._clear_calibration_plan)  # Remove only calibration lines
        cal_plot_control_layout.addWidget(self.clear_plot_btn_cal)

        cal_layout.addWidget(cal_plot_control_groupbox, cal_row, 0, 1, 2)
        cal_layout.setRowStretch(cal_row, 0)
        cal_row += 1

        # --- Test Plan Info GroupBox ---
        cal_test_plan_info_groupbox = QGroupBox("Calibration Survey Info")
        cal_test_plan_info_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        cal_test_plan_info_layout = QGridLayout(cal_test_plan_info_groupbox)
        cal_test_plan_info_layout.setSpacing(3)
        cal_test_plan_info_layout.setContentsMargins(9, 9, 9, 9)
        cal_test_plan_info_layout.setColumnStretch(0, 1)
        cal_test_plan_info_layout.setColumnStretch(1, 2)
        cal_test_plan_info_layout.setColumnStretch(2, 1)
        cal_test_plan_info_layout.setColumnStretch(3, 2)

        cal_test_plan_row = 0
        cal_test_plan_info_layout.addWidget(QLabel("Lead-In (m):"), cal_test_plan_row, 0)
        self.cal_lead_in_entry = QLineEdit("0")
        cal_test_plan_info_layout.addWidget(self.cal_lead_in_entry, cal_test_plan_row, 1)
        cal_test_plan_row += 1

        cal_test_plan_info_layout.addWidget(QLabel("Survey Speed (knots):"), cal_test_plan_row, 0)
        self.cal_survey_speed_entry = QLineEdit("8")
        cal_test_plan_info_layout.addWidget(self.cal_survey_speed_entry, cal_test_plan_row, 1)

        cal_test_plan_info_layout.addWidget(QLabel("Turn Time (min):"), cal_test_plan_row, 2)
        self.cal_turn_time_entry = QLineEdit("5")
        cal_test_plan_info_layout.addWidget(self.cal_turn_time_entry, cal_test_plan_row, 3)
        cal_test_plan_row += 1

        self.cal_show_stats_btn = QPushButton("Show Calibration Test Info")
        self.cal_show_stats_btn.clicked.connect(self._show_calibration_statistics)
        cal_test_plan_info_layout.addWidget(self.cal_show_stats_btn, cal_test_plan_row, 0, 1, 4)

        self.cal_profile_select_combo = QComboBox()
        self.cal_profile_select_combo.addItems(["Pitch", "Roll"])
        self.cal_profile_select_combo.setCurrentIndex(0)
        self.cal_profile_select_combo.currentIndexChanged.connect(self._on_calibration_profile_select_changed)

        cal_layout.addWidget(cal_test_plan_info_groupbox, cal_row, 0, 1, 2)
        cal_layout.setRowStretch(cal_row, 0)
        cal_row += 1

        # Add stretch at the bottom to push all groupboxes to the top
        cal_layout.setRowStretch(cal_row, 1)

        # --- Line Planning Tab ---
        line_layout = self._begin_tab_grid(self.line_planning_frame)
        line_layout.setColumnStretch(0, 1)
        line_layout.setColumnStretch(1, 2)

        line_row = 0

        # --- Line Planning GroupBox ---
        line_planning_groupbox = QGroupBox("Line Planning")
        line_planning_groupbox_layout = QVBoxLayout(line_planning_groupbox)

        self.line_start_draw_btn = QPushButton("Start Drawing Line")
        self.line_start_draw_btn.clicked.connect(self._toggle_line_planning_mode)
        line_planning_groupbox_layout.addWidget(self.line_start_draw_btn)
        line_planning_groupbox_layout.addSpacing(3)

        self.line_edit_btn = QPushButton("Edit Line Planning")
        self.line_edit_btn.clicked.connect(self._toggle_edit_line_planning_mode)
        line_planning_groupbox_layout.addWidget(self.line_edit_btn)
        line_planning_groupbox_layout.addSpacing(3)

        self.line_add_waypoint_btn = QPushButton("Add Waypoint")
        self.line_add_waypoint_btn.clicked.connect(self._toggle_add_line_waypoint_mode)
        line_planning_groupbox_layout.addWidget(self.line_add_waypoint_btn)
        line_planning_groupbox_layout.addSpacing(3)

        self.line_remove_waypoint_btn = QPushButton("Remove Waypoint")
        self.line_remove_waypoint_btn.clicked.connect(self._toggle_remove_line_waypoint_mode)
        line_planning_groupbox_layout.addWidget(self.line_remove_waypoint_btn)
        line_planning_groupbox_layout.addSpacing(3)

        self.line_reverse_direction_btn = QPushButton("Reverse Line Direction")
        self.line_reverse_direction_btn.setEnabled(False)
        self.line_reverse_direction_btn.clicked.connect(self._on_reverse_line_planning_direction_clicked)
        line_planning_groupbox_layout.addWidget(self.line_reverse_direction_btn)
        line_planning_groupbox_layout.addSpacing(3)

        self.line_clear_btn = QPushButton("Clear Line")
        self.line_clear_btn.clicked.connect(self._clear_line_planning)
        line_planning_groupbox_layout.addWidget(self.line_clear_btn)

        line_layout.addWidget(line_planning_groupbox, line_row, 0, 1, 2)
        line_layout.setRowStretch(line_row, 0)
        line_row += 1

        # --- Plot Control GroupBox ---
        line_plot_control_groupbox = QGroupBox("Line Plot Control")
        line_plot_control_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        line_plot_control_layout = QVBoxLayout(line_plot_control_groupbox)
        line_plot_control_layout.setSpacing(0)
        line_plot_control_layout.setContentsMargins(9, 9, 9, 9)

        self.zoom_to_line_btn = QPushButton("Zoom to Line Plan")
        self.zoom_to_line_btn.clicked.connect(self._zoom_to_line)
        line_plot_control_layout.addWidget(self.zoom_to_line_btn)
        line_plot_control_layout.addSpacing(3)

        self.clear_plot_btn_line = QPushButton("Remove Line Plan")
        self.clear_plot_btn_line.clicked.connect(self._clear_line_planning)  # Clear and remove the line plan
        line_plot_control_layout.addWidget(self.clear_plot_btn_line)

        line_layout.addWidget(line_plot_control_groupbox, line_row, 0, 1, 2)
        line_layout.setRowStretch(line_row, 0)
        line_row += 1

        # --- Test Plan Info GroupBox ---
        line_test_plan_info_groupbox = QGroupBox("Line Info")
        line_test_plan_info_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        line_test_plan_info_layout = QGridLayout(line_test_plan_info_groupbox)
        line_test_plan_info_layout.setSpacing(3)
        line_test_plan_info_layout.setContentsMargins(9, 9, 9, 9)
        line_test_plan_info_layout.setColumnStretch(0, 1)
        line_test_plan_info_layout.setColumnStretch(1, 2)

        line_test_plan_row = 0
        line_test_plan_info_layout.addWidget(QLabel("Shallowest Depth (m):"), line_test_plan_row, 0)
        self.line_shallowest_depth_label = QLabel("-")
        line_test_plan_info_layout.addWidget(self.line_shallowest_depth_label, line_test_plan_row, 1)
        line_test_plan_row += 1

        line_test_plan_info_layout.addWidget(QLabel("Maximum Depth (m):"), line_test_plan_row, 0)
        self.line_max_depth_label = QLabel("-")
        line_test_plan_info_layout.addWidget(self.line_max_depth_label, line_test_plan_row, 1)
        line_test_plan_row += 1

        line_test_plan_info_layout.addWidget(QLabel("Minimum Slope (deg):"), line_test_plan_row, 0)
        self.line_min_slope_label = QLabel("-")
        line_test_plan_info_layout.addWidget(self.line_min_slope_label, line_test_plan_row, 1)
        line_test_plan_row += 1

        line_test_plan_info_layout.addWidget(QLabel("Maximum Slope (deg):"), line_test_plan_row, 0)
        self.line_max_slope_label = QLabel("-")
        line_test_plan_info_layout.addWidget(self.line_max_slope_label, line_test_plan_row, 1)
        line_test_plan_row += 1

        line_test_plan_info_layout.addWidget(QLabel("Survey Speed (knots):"), line_test_plan_row, 0)
        self.line_survey_speed_entry = QLineEdit("8")
        line_test_plan_info_layout.addWidget(self.line_survey_speed_entry, line_test_plan_row, 1)
        line_test_plan_row += 1

        self.line_show_info_btn = QPushButton("Show Survey Info")
        self.line_show_info_btn.clicked.connect(self._show_line_information)
        line_test_plan_info_layout.addWidget(self.line_show_info_btn, line_test_plan_row, 0, 1, 2)

        line_layout.addWidget(line_test_plan_info_groupbox, line_row, 0, 1, 2)
        line_layout.setRowStretch(line_row, 0)
        line_row += 1

        # Add stretch at the bottom to push all groupboxes to the top
        line_layout.setRowStretch(line_row, 1)

        # --- Backscatter Tab ---
        backscatter_layout = QVBoxLayout(self.backscatter_frame)
        backscatter_layout.setContentsMargins(9, 9, 9, 9)

        backscatter_bathy_group = QGroupBox("Bathymetry Criteria")
        backscatter_bathy_layout = QVBoxLayout(backscatter_bathy_group)

        backscatter_depth_inner = QGroupBox("Depth")
        backscatter_depth_layout = QHBoxLayout(backscatter_depth_inner)
        backscatter_depth_layout.setContentsMargins(9, 9, 9, 9)
        self.backscatter_depth_filter_checkbox = QCheckBox("")
        self.backscatter_depth_filter_checkbox.setChecked(self.backscatter_depth_filter_enabled_var)
        self.backscatter_depth_filter_checkbox.setToolTip(
            "When enabled, only show magenta areas within the depth range Min..Max (meters, absolute depth)."
        )
        self.backscatter_depth_filter_checkbox.stateChanged.connect(self._on_backscatter_depth_filter_changed)
        backscatter_depth_layout.addWidget(self.backscatter_depth_filter_checkbox)
        backscatter_depth_layout.addWidget(QLabel("Min (m)"))
        self.backscatter_depth_min_m_entry = QLineEdit(f"{self.backscatter_depth_min_m:g}")
        self.backscatter_depth_min_m_entry.setMaximumWidth(100)
        self.backscatter_depth_min_m_entry.setToolTip("Minimum depth for magenta area filtering (m, absolute depth).")
        backscatter_depth_layout.addWidget(self.backscatter_depth_min_m_entry)
        backscatter_depth_layout.addWidget(QLabel("Max (m)"))
        self.backscatter_depth_max_m_entry = QLineEdit(f"{self.backscatter_depth_max_m:g}")
        self.backscatter_depth_max_m_entry.setMaximumWidth(100)
        self.backscatter_depth_max_m_entry.setToolTip("Maximum depth for magenta area filtering (m, absolute depth).")
        backscatter_depth_layout.addWidget(self.backscatter_depth_max_m_entry)
        backscatter_depth_layout.addStretch(1)

        backscatter_slope_inner = QGroupBox("Slope")
        backscatter_slope_outer = QVBoxLayout(backscatter_slope_inner)
        backscatter_slope_outer.setContentsMargins(0, 0, 0, 0)

        backscatter_slope_row = QHBoxLayout()
        backscatter_slope_row.setContentsMargins(9, 9, 9, 9)

        self.backscatter_slope_filter_checkbox = QCheckBox("")
        self.backscatter_slope_filter_checkbox.setChecked(self.backscatter_slope_filter_enabled_var)
        self.backscatter_slope_filter_checkbox.setToolTip(
            "When enabled, use slope Min/Max to determine magenta areas."
        )
        self.backscatter_slope_filter_checkbox.stateChanged.connect(
            self._on_backscatter_slope_filter_checkbox_changed
        )
        backscatter_slope_row.addWidget(self.backscatter_slope_filter_checkbox)
        backscatter_slope_row.addWidget(QLabel("Min (°):"))
        self.backscatter_slope_min_spin = QDoubleSpinBox()
        self.backscatter_slope_min_spin.setRange(0.0, 90.0)
        self.backscatter_slope_min_spin.setSingleStep(0.1)
        self.backscatter_slope_min_spin.setDecimals(2)
        self.backscatter_slope_min_spin.setValue(self.backscatter_slope_min_deg)
        self.backscatter_slope_min_spin.setToolTip("Minimum seafloor slope (degrees) for backscatter analysis band.")
        self.backscatter_slope_min_spin.valueChanged.connect(self._on_backscatter_slope_min_max_changed)
        backscatter_slope_row.addWidget(self.backscatter_slope_min_spin)

        backscatter_slope_row.addWidget(QLabel("Max (°):"))
        self.backscatter_slope_max_spin = QDoubleSpinBox()
        self.backscatter_slope_max_spin.setRange(0.0, 90.0)
        self.backscatter_slope_max_spin.setSingleStep(0.1)
        self.backscatter_slope_max_spin.setDecimals(2)
        self.backscatter_slope_max_spin.setValue(self.backscatter_slope_max_deg)
        self.backscatter_slope_max_spin.setToolTip("Maximum seafloor slope (degrees) for backscatter analysis band.")
        self.backscatter_slope_max_spin.valueChanged.connect(self._on_backscatter_slope_min_max_changed)
        backscatter_slope_row.addWidget(self.backscatter_slope_max_spin)
        backscatter_slope_row.addStretch(1)
        backscatter_slope_outer.addLayout(backscatter_slope_row)

        backscatter_area_control_inner = QGroupBox("Bathymetry Area Control")
        backscatter_area_control_outer = QVBoxLayout(backscatter_area_control_inner)
        backscatter_area_control_outer.setContentsMargins(0, 0, 0, 0)

        backscatter_min_area_row = QHBoxLayout()
        backscatter_min_area_row.setContentsMargins(9, 0, 9, 9)
        self.backscatter_min_area_checkbox = QCheckBox("Min Area")
        self.backscatter_min_area_checkbox.setChecked(self.backscatter_min_area_enabled_var)
        self.backscatter_min_area_checkbox.setToolTip(
            "When enabled, remove magenta regions smaller than the minimum area (8-connected components, m²)."
        )
        self.backscatter_min_area_checkbox.stateChanged.connect(self._on_backscatter_min_area_checkbox_changed)
        backscatter_min_area_row.addWidget(self.backscatter_min_area_checkbox)
        self.backscatter_min_area_m2_entry = QLineEdit()
        self.backscatter_min_area_m2_entry.setText(f"{self.backscatter_min_area_m2:g}")
        self.backscatter_min_area_m2_entry.setMaximumWidth(140)
        self.backscatter_min_area_m2_entry.setToolTip(
            "Minimum contiguous area (m²). Type a number; map updates shortly after you stop typing."
        )
        backscatter_min_area_row.addWidget(self.backscatter_min_area_m2_entry)
        backscatter_min_area_row.addWidget(QLabel("m²"))
        backscatter_min_area_row.addStretch(1)
        backscatter_area_control_outer.addLayout(backscatter_min_area_row)

        backscatter_extent_row = QHBoxLayout()
        backscatter_extent_row.setContentsMargins(9, 0, 9, 9)
        self.backscatter_extent_checkbox = QCheckBox("Min width / height")
        self.backscatter_extent_checkbox.setChecked(self.backscatter_extent_filter_enabled_var)
        self.backscatter_extent_checkbox.setToolTip(
            "When enabled, remove magenta regions whose axis-aligned bounding box is narrower "
            "than Min W (lon span, m) or shorter than Min H (lat span, m). Set a value to 0 to skip that axis."
        )
        self.backscatter_extent_checkbox.stateChanged.connect(self._on_backscatter_extent_checkbox_changed)
        backscatter_extent_row.addWidget(self.backscatter_extent_checkbox)
        backscatter_extent_row.addWidget(QLabel("W"))
        self.backscatter_min_width_m_entry = QLineEdit()
        self.backscatter_min_width_m_entry.setText(f"{self.backscatter_min_width_m:g}")
        self.backscatter_min_width_m_entry.setMaximumWidth(100)
        self.backscatter_min_width_m_entry.setToolTip(
            "Minimum bounding width, east–west (m). Type a number; map updates shortly after you stop typing."
        )
        backscatter_extent_row.addWidget(self.backscatter_min_width_m_entry)
        backscatter_extent_row.addWidget(QLabel("m"))
        backscatter_extent_row.addSpacing(8)
        backscatter_extent_row.addWidget(QLabel("H"))
        self.backscatter_min_height_m_entry = QLineEdit()
        self.backscatter_min_height_m_entry.setText(f"{self.backscatter_min_height_m:g}")
        self.backscatter_min_height_m_entry.setMaximumWidth(100)
        self.backscatter_min_height_m_entry.setToolTip(
            "Minimum bounding height, north–south (m). Type a number; map updates shortly after you stop typing."
        )
        backscatter_extent_row.addWidget(self.backscatter_min_height_m_entry)
        backscatter_extent_row.addWidget(QLabel("m"))
        backscatter_extent_row.addStretch(1)
        backscatter_area_control_outer.addLayout(backscatter_extent_row)

        backscatter_show_areas_row = QHBoxLayout()
        backscatter_show_areas_row.setContentsMargins(9, 0, 9, 9)
        self.backscatter_show_slope_areas_checkbox = QCheckBox("Show Normalization Areas")
        self.backscatter_show_slope_areas_checkbox.setChecked(self.backscatter_slope_areas_show_var)
        self.backscatter_show_slope_areas_checkbox.setToolTip(
            "When enabled, highlights areas where slope is between Min and Max (magenta overlay)."
        )
        self.backscatter_show_slope_areas_checkbox.stateChanged.connect(
            self._on_backscatter_slope_areas_checkbox_changed
        )
        backscatter_show_areas_row.addWidget(self.backscatter_show_slope_areas_checkbox)
        self.backscatter_slope_areas_color_btn = QPushButton("")
        self.backscatter_slope_areas_color_btn.setFixedSize(18, 18)
        self.backscatter_slope_areas_color_btn.setToolTip(
            "Normalization area color. Click to choose a different overlay color."
        )
        self.backscatter_slope_areas_color_btn.clicked.connect(self._on_backscatter_slope_color_button_clicked)
        if hasattr(self, "_update_backscatter_slope_color_button"):
            self._update_backscatter_slope_color_button()
        backscatter_show_areas_row.addWidget(self.backscatter_slope_areas_color_btn)
        backscatter_show_areas_row.addSpacing(8)
        backscatter_show_areas_row.addWidget(QLabel("Opacity"))
        self.backscatter_slope_areas_opacity_spin = QDoubleSpinBox()
        self.backscatter_slope_areas_opacity_spin.setRange(0.0, 100.0)
        self.backscatter_slope_areas_opacity_spin.setDecimals(0)
        self.backscatter_slope_areas_opacity_spin.setSingleStep(5.0)
        self.backscatter_slope_areas_opacity_spin.setSuffix("%")
        self.backscatter_slope_areas_opacity_spin.setValue(float(getattr(self, "backscatter_slope_areas_opacity_percent", 40.0)))
        self.backscatter_slope_areas_opacity_spin.setToolTip(
            "Opacity of the magenta normalization areas overlay."
        )
        self.backscatter_slope_areas_opacity_spin.valueChanged.connect(self._on_backscatter_slope_area_opacity_changed)
        backscatter_show_areas_row.addWidget(self.backscatter_slope_areas_opacity_spin)
        backscatter_show_areas_row.addStretch(1)

        backscatter_bs_criteria_group = QGroupBox("Backscatter Criteria")
        backscatter_bs_criteria_layout = QVBoxLayout(backscatter_bs_criteria_group)
        backscatter_bs_criteria_layout.setContentsMargins(9, 9, 9, 9)
        backscatter_bs_criteria_layout.setSpacing(4)
        backscatter_bs_top_row = QHBoxLayout()
        self.load_backscatter_geotiff_btn = QPushButton("Load Backscatter GeoTIFF")
        self.load_backscatter_geotiff_btn.setToolTip(
            "Select a backscatter GeoTIFF. It is resampled to the current bathymetry grid (same size and extent, not larger)."
        )
        self.load_backscatter_geotiff_btn.clicked.connect(self._load_backscatter_geotiff)
        backscatter_bs_top_row.addWidget(self.load_backscatter_geotiff_btn)
        backscatter_nan_frame = QWidget()
        backscatter_nan_layout = QHBoxLayout(backscatter_nan_frame)
        backscatter_nan_layout.setContentsMargins(0, 0, 0, 0)
        backscatter_nan_layout.setSpacing(4)
        backscatter_nan_layout.addWidget(QLabel("NaN Value:"))
        self.backscatter_nan_entry = QLineEdit(f"{self.backscatter_nan_value:g}")
        self.backscatter_nan_entry.setToolTip(
            "Backscatter values equal to this sentinel value are treated as NaN."
        )
        backscatter_nan_layout.addWidget(self.backscatter_nan_entry, 1)
        backscatter_bs_top_row.addWidget(backscatter_nan_frame)
        self.show_backscatter_checkbox = QCheckBox("Show Backscatter Grid")
        self.show_backscatter_checkbox.setChecked(self.show_backscatter_var)
        self.show_backscatter_checkbox.setToolTip(
            "When enabled, draw the loaded backscatter grid on the map (grey scale: dark = low, bright = high)."
        )
        self.show_backscatter_checkbox.stateChanged.connect(self._on_show_backscatter_checkbox_changed)
        self.backscatter_band_combo = QComboBox()
        self.backscatter_band_combo.addItems(["Red", "Green", "Blue"])
        self.backscatter_band_combo.setCurrentIndex(0)
        self.backscatter_band_combo.setVisible(False)
        self.backscatter_band_combo.setEnabled(False)
        self.backscatter_band_combo.setToolTip("Select which RGB band to display from a 3-band backscatter GeoTIFF.")
        self.backscatter_band_combo.currentIndexChanged.connect(self._on_backscatter_band_changed)
        backscatter_bs_top_row.addStretch(1)
        backscatter_bs_criteria_layout.addLayout(backscatter_bs_top_row)

        backscatter_bs_clip_row = QHBoxLayout()
        self.backscatter_percent_clip_checkbox = QCheckBox("Percent Clip")
        self.backscatter_percent_clip_checkbox.setChecked(self.backscatter_percent_clip_enabled)
        self.backscatter_percent_clip_checkbox.setToolTip(
            "Clip low/high tails by percent and linearly stretch remaining values."
        )
        self.backscatter_percent_clip_checkbox.stateChanged.connect(self._on_backscatter_percent_clip_changed)
        backscatter_bs_clip_row.addWidget(self.backscatter_percent_clip_checkbox)
        backscatter_bs_clip_row.addWidget(QLabel("Min (%)"))
        self.backscatter_percent_clip_min_entry = QLineEdit(f"{self.backscatter_percent_clip_min:g}")
        self.backscatter_percent_clip_min_entry.setMaximumWidth(80)
        backscatter_bs_clip_row.addWidget(self.backscatter_percent_clip_min_entry)
        backscatter_bs_clip_row.addWidget(QLabel("Max (%)"))
        self.backscatter_percent_clip_max_entry = QLineEdit(f"{self.backscatter_percent_clip_max:g}")
        self.backscatter_percent_clip_max_entry.setMaximumWidth(80)
        backscatter_bs_clip_row.addWidget(self.backscatter_percent_clip_max_entry)
        backscatter_bs_clip_row.addStretch(1)
        backscatter_bs_criteria_layout.addLayout(backscatter_bs_clip_row)

        backscatter_bs_show_row = QHBoxLayout()
        backscatter_bs_show_row.addWidget(self.show_backscatter_checkbox)
        backscatter_bs_show_row.addWidget(self.backscatter_band_combo)
        backscatter_bs_show_row.addStretch(1)
        backscatter_bs_criteria_layout.addLayout(backscatter_bs_show_row)
        backscatter_layout.addWidget(backscatter_bs_criteria_group)

        backscatter_bathy_layout.addWidget(backscatter_depth_inner)
        backscatter_bathy_layout.addWidget(backscatter_slope_inner)
        backscatter_bathy_layout.addWidget(backscatter_area_control_inner)
        backscatter_bathy_layout.addLayout(backscatter_show_areas_row)
        backscatter_layout.addWidget(backscatter_bathy_group)

        backscatter_line_planning_group = QGroupBox("Backscatter Line Planning")
        backscatter_line_planning_layout = QVBoxLayout(backscatter_line_planning_group)
        backscatter_line_planning_layout.setContentsMargins(9, 9, 9, 9)
        backscatter_line_planning_layout.setSpacing(6)

        backscatter_area_planning_group = QGroupBox("Area/Line Planning")
        backscatter_area_planning_layout = QVBoxLayout(backscatter_area_planning_group)
        backscatter_area_planning_layout.setContentsMargins(9, 9, 9, 9)
        backscatter_area_planning_layout.setSpacing(6)

        backscatter_area_row_top = QHBoxLayout()
        self.backscatter_draw_box_btn = QPushButton("Select Area/Line")
        self.backscatter_draw_box_btn.setCheckable(True)
        self.backscatter_draw_box_btn.setToolTip("Select an area on the map to compute backscatter statistics.")
        self.backscatter_draw_box_btn.toggled.connect(self._on_backscatter_draw_box_toggled)
        backscatter_area_row_top.addWidget(self.backscatter_draw_box_btn, 1)
        self.backscatter_move_waypoints_btn = QPushButton("Move Waypoints")
        self.backscatter_move_waypoints_btn.setCheckable(True)
        self.backscatter_move_waypoints_btn.setToolTip(
            "Drag the centerline start (BS1S) and end (BS1E) points. Area width is preserved; lead-in/out update on release."
        )
        self.backscatter_move_waypoints_btn.toggled.connect(self._on_backscatter_move_waypoints_toggled)
        backscatter_area_row_top.addWidget(self.backscatter_move_waypoints_btn, 1)
        backscatter_area_planning_layout.addLayout(backscatter_area_row_top)

        backscatter_area_row_middle = QHBoxLayout()
        self.backscatter_clear_box_btn = QPushButton("Clear Area/Line")
        self.backscatter_clear_box_btn.setToolTip("Clear the selected area and reset backscatter statistics.")
        self.backscatter_clear_box_btn.clicked.connect(self._on_backscatter_clear_box_clicked)
        backscatter_area_row_middle.addWidget(self.backscatter_clear_box_btn, 1)
        self.backscatter_edit_width_btn = QPushButton("Edit Area Width")
        self.backscatter_edit_width_btn.setCheckable(True)
        self.backscatter_edit_width_btn.setToolTip("Redefine the area width from the existing centerline.")
        self.backscatter_edit_width_btn.toggled.connect(self._on_backscatter_edit_width_toggled)
        backscatter_area_row_middle.addWidget(self.backscatter_edit_width_btn, 1)
        backscatter_area_planning_layout.addLayout(backscatter_area_row_middle)

        backscatter_area_row_stats = QHBoxLayout()
        self.backscatter_show_stats_btn = QPushButton("Show Area Stats")
        self.backscatter_show_stats_btn.setToolTip("Open the Backscatter Statistics window for the current box.")
        self.backscatter_show_stats_btn.clicked.connect(self._on_backscatter_show_stats_clicked)
        backscatter_area_row_stats.addWidget(self.backscatter_show_stats_btn, 1)
        backscatter_area_planning_layout.addLayout(backscatter_area_row_stats)

        backscatter_line_planning_layout.addWidget(backscatter_area_planning_group)

        backscatter_line_info_group = QGroupBox("Line/Area Info")
        backscatter_line_info_layout = QGridLayout(backscatter_line_info_group)
        backscatter_line_info_layout.setContentsMargins(9, 9, 9, 9)
        backscatter_line_info_layout.setSpacing(6)
        backscatter_line_info_layout.addWidget(QLabel("Lead-in (m)"), 0, 0)
        self.backscatter_lead_in_entry = QLineEdit(f"{self.backscatter_lead_in_m:g}")
        self.backscatter_lead_in_entry.setToolTip(
            "Extend the saved backscatter normalization centerline by this distance at both ends."
        )
        backscatter_line_info_layout.addWidget(self.backscatter_lead_in_entry, 0, 1)
        backscatter_line_info_layout.addWidget(QLabel("Survey Speed (kn)"), 0, 2)
        self.backscatter_survey_speed_entry = QLineEdit(f"{self.backscatter_survey_speed_kn:g}")
        self.backscatter_survey_speed_entry.setToolTip("Survey speed used for backscatter line planning calculations.")
        backscatter_line_info_layout.addWidget(self.backscatter_survey_speed_entry, 0, 3)
        backscatter_line_info_layout.addWidget(QLabel("Swath Ang (deg)"), 1, 0)
        self.backscatter_swath_ang_entry = QLineEdit(f"{self.backscatter_swath_ang_deg:g}")
        self.backscatter_swath_ang_entry.setToolTip("Backscatter swath angle in degrees.")
        backscatter_line_info_layout.addWidget(self.backscatter_swath_ang_entry, 1, 1)
        backscatter_line_info_layout.addWidget(QLabel("SV (m/sec)"), 1, 2)
        self.backscatter_sv_entry = QLineEdit(f"{self.backscatter_sv_mps:g}")
        self.backscatter_sv_entry.setToolTip("Sound velocity in meters per second.")
        backscatter_line_info_layout.addWidget(self.backscatter_sv_entry, 1, 3)
        backscatter_line_info_layout.addWidget(QLabel("Box Width (m)"), 2, 0)
        self.backscatter_box_width_entry = QLineEdit()
        self.backscatter_box_width_entry.setToolTip(
            "Full width of the normalization area (perpendicular to the centerline). "
            "Updated when you draw the area; edit to resize the box on the map."
        )
        backscatter_line_info_layout.addWidget(self.backscatter_box_width_entry, 2, 1)
        self.backscatter_show_info_btn = QPushButton("Show Survey Info")
        self.backscatter_show_info_btn.clicked.connect(self._show_backscatter_line_information)
        backscatter_line_info_layout.addWidget(self.backscatter_show_info_btn, 3, 0, 1, 4)
        backscatter_line_planning_layout.addWidget(backscatter_line_info_group)

        backscatter_line_plot_control_group = QGroupBox("Line Plot Control")
        backscatter_line_plot_control_layout = QVBoxLayout(backscatter_line_plot_control_group)
        backscatter_line_plot_control_layout.setContentsMargins(9, 9, 9, 9)
        backscatter_line_plot_control_layout.setSpacing(6)
        self.backscatter_zoom_to_line_btn = QPushButton("Zoom To Line")
        self.backscatter_zoom_to_line_btn.setToolTip(
            "Zoom the map to the bounds of the selected backscatter area."
        )
        self.backscatter_zoom_to_line_btn.clicked.connect(self._on_backscatter_zoom_to_line_clicked)
        backscatter_line_plot_controls_row = QHBoxLayout()
        backscatter_line_plot_controls_row.addWidget(self.backscatter_zoom_to_line_btn)
        self.backscatter_remove_line_btn = QPushButton("Remove Line")
        self.backscatter_remove_line_btn.setToolTip(
            "Remove the backscatter normalization line and selected area."
        )
        self.backscatter_remove_line_btn.clicked.connect(self._on_backscatter_remove_line_clicked)
        backscatter_line_plot_controls_row.addWidget(self.backscatter_remove_line_btn)
        backscatter_line_plot_control_layout.addLayout(backscatter_line_plot_controls_row)
        backscatter_line_planning_layout.addWidget(backscatter_line_plot_control_group)
        backscatter_layout.addWidget(backscatter_line_planning_group)

        backscatter_layout.addStretch(1)

        # --- Performance Tab ---
        performance_layout = self._begin_tab_grid(self.performance_frame)
        performance_layout.setColumnStretch(0, 1)
        performance_layout.setColumnStretch(1, 2)
        performance_row = 0

        swath_perf_groupbox = QGroupBox("Swath Performance Parameters")
        swath_perf_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        swath_perf_layout = QGridLayout(swath_perf_groupbox)
        swath_perf_layout.setSpacing(3)
        swath_perf_layout.setContentsMargins(9, 9, 9, 9)
        swath_perf_layout.setColumnStretch(0, 1)
        swath_perf_layout.setColumnStretch(1, 2)

        swath_perf_row = 0
        location_depth_groupbox = QGroupBox("Location && Depth")
        location_depth_layout = QGridLayout(location_depth_groupbox)
        location_depth_layout.setSpacing(3)
        location_depth_layout.setContentsMargins(9, 9, 9, 9)
        location_depth_layout.setColumnStretch(0, 0)
        location_depth_layout.setColumnStretch(1, 1)

        location_depth_row = 0
        self.performance_pick_center_btn = QPushButton("Pick Center from GeoTIFF")
        self.performance_pick_center_btn.clicked.connect(self._toggle_pick_center_mode)
        self.performance_pick_center_btn.setEnabled(False)
        location_depth_layout.addWidget(self.performance_pick_center_btn, location_depth_row, 0, 1, 2)
        location_depth_row += 1

        # Lat/Lon on their own row (HBox) so column widths are not tied to Test Depth label width
        lat_lon_row = QWidget()
        lat_lon_layout = QHBoxLayout(lat_lon_row)
        lat_lon_layout.setContentsMargins(0, 0, 0, 0)
        lat_lon_layout.setSpacing(6)
        lat_lon_layout.addWidget(QLabel("Lat"))
        self.performance_central_lat_entry = QLineEdit()
        lat_lon_layout.addWidget(self.performance_central_lat_entry)
        lat_lon_layout.addSpacing(12)
        lat_lon_layout.addWidget(QLabel("Lon"))
        self.performance_central_lon_entry = QLineEdit()
        lat_lon_layout.addWidget(self.performance_central_lon_entry)
        lat_lon_layout.addStretch()
        location_depth_layout.addWidget(lat_lon_row, location_depth_row, 0, 1, 2)
        location_depth_row += 1

        location_depth_layout.addWidget(QLabel("Test Depth (m)"), location_depth_row, 0, 1, 1)
        self.performance_test_depth_entry = QLineEdit()
        location_depth_layout.addWidget(self.performance_test_depth_entry, location_depth_row, 1)
        location_depth_row += 1

        swath_perf_layout.addWidget(location_depth_groupbox, swath_perf_row, 0, 1, 2)
        swath_perf_row += 1

        sonar_environment_groupbox = QGroupBox("Sonar && Environment")
        sonar_environment_layout = QGridLayout(sonar_environment_groupbox)
        sonar_environment_layout.setSpacing(3)
        sonar_environment_layout.setContentsMargins(9, 9, 9, 9)
        sonar_environment_layout.setColumnStretch(0, 1)
        sonar_environment_layout.setColumnStretch(1, 2)

        sonar_environment_row = 0
        sonar_environment_layout.addWidget(QLabel("Swath Angle (deg)"), sonar_environment_row, 0)
        self.performance_swath_angle_entry = QLineEdit("75")
        sonar_environment_layout.addWidget(self.performance_swath_angle_entry, sonar_environment_row, 1)
        sonar_environment_row += 1

        sonar_environment_layout.addWidget(QLabel("Sound Velocity (m/sec)"), sonar_environment_row, 0)
        self.performance_sound_velocity_entry = QLineEdit("1500")
        sonar_environment_layout.addWidget(self.performance_sound_velocity_entry, sonar_environment_row, 1)
        sonar_environment_row += 1

        sonar_environment_layout.addWidget(QLabel("Swell Direction (deg, to):"), sonar_environment_row, 0)
        self.performance_swell_direction_entry = QLineEdit("0")
        sonar_environment_layout.addWidget(self.performance_swell_direction_entry, sonar_environment_row, 1)
        sonar_environment_row += 1

        swath_perf_layout.addWidget(sonar_environment_groupbox, swath_perf_row, 0, 1, 2)
        swath_perf_row += 1

        test_parameters_groupbox = QGroupBox("Test Parameters")
        test_parameters_layout = QGridLayout(test_parameters_groupbox)
        test_parameters_layout.setSpacing(3)
        test_parameters_layout.setContentsMargins(9, 9, 9, 9)
        test_parameters_layout.setColumnStretch(0, 0)
        test_parameters_layout.setColumnStretch(1, 1)
        test_parameters_layout.setColumnStretch(2, 0)
        test_parameters_layout.setColumnStretch(3, 1)

        test_parameters_row = 0
        test_parameters_layout.addWidget(QLabel("# Pings for Test"), test_parameters_row, 0)
        self.performance_num_pings_entry = QLineEdit("200")
        test_parameters_layout.addWidget(self.performance_num_pings_entry, test_parameters_row, 1)
        test_parameters_layout.addWidget(QLabel("BIST Time (min)"), test_parameters_row, 2)
        self.performance_bist_time_entry = QLineEdit("15")
        test_parameters_layout.addWidget(self.performance_bist_time_entry, test_parameters_row, 3)
        test_parameters_row += 1

        test_parameters_layout.addWidget(QLabel("Test Speed (kts):"), test_parameters_row, 0)
        self.performance_test_speed_entry = QLineEdit("8")
        test_parameters_layout.addWidget(self.performance_test_speed_entry, test_parameters_row, 1)
        test_parameters_layout.addWidget(QLabel("Turn Time (min)"), test_parameters_row, 2)
        self.performance_turn_time_entry = QLineEdit("10")
        test_parameters_layout.addWidget(self.performance_turn_time_entry, test_parameters_row, 3)
        test_parameters_row += 1

        swath_perf_layout.addWidget(test_parameters_groupbox, swath_perf_row, 0, 1, 2)
        swath_perf_row += 1

        calculated_time_distance_groupbox = QGroupBox("Calculated Time && Distance")
        calculated_time_distance_layout = QGridLayout(calculated_time_distance_groupbox)
        calculated_time_distance_layout.setSpacing(3)
        calculated_time_distance_layout.setContentsMargins(9, 9, 9, 9)
        calculated_time_distance_layout.setColumnStretch(0, 1)
        calculated_time_distance_layout.setColumnStretch(1, 2)

        calculated_row = 0
        self.performance_ping_time_entry = QLabel("-")
        calculated_time_distance_layout.addWidget(QLabel("Ping Time (sec)"), calculated_row, 0)
        calculated_time_distance_layout.addWidget(self.performance_ping_time_entry, calculated_row, 1)
        calculated_row += 1

        calculated_time_distance_layout.addWidget(QLabel("Total Test Time:"), calculated_row, 0)
        self.performance_total_test_time_entry = QLabel("-")
        calculated_time_distance_layout.addWidget(self.performance_total_test_time_entry, calculated_row, 1)
        calculated_row += 1

        calculated_time_distance_layout.addWidget(QLabel("Line Length:"), calculated_row, 0)
        self.performance_line_length_m_entry = QLabel("-")
        calculated_time_distance_layout.addWidget(self.performance_line_length_m_entry, calculated_row, 1)
        calculated_row += 1

        self.performance_plot_test_lines_btn = QPushButton("Plot Performance Lines")
        self.performance_plot_test_lines_btn.clicked.connect(self._plot_performance_test_lines)
        calculated_time_distance_layout.addWidget(self.performance_plot_test_lines_btn, calculated_row, 0, 1, 2)
        calculated_row += 1

        self.performance_show_test_info_btn = QPushButton("Show Performance Test Info")
        self.performance_show_test_info_btn.clicked.connect(self._show_performance_test_info)
        calculated_time_distance_layout.addWidget(self.performance_show_test_info_btn, calculated_row, 0, 1, 2)
        calculated_row += 1

        swath_perf_layout.addWidget(calculated_time_distance_groupbox, swath_perf_row, 0, 1, 2)
        swath_perf_row += 1

        performance_plot_control_groupbox = QGroupBox("Performance Plot Control")
        performance_plot_control_layout = QGridLayout(performance_plot_control_groupbox)
        performance_plot_control_layout.setSpacing(3)
        performance_plot_control_layout.setContentsMargins(9, 9, 9, 9)
        performance_plot_control_layout.setColumnStretch(0, 1)
        self.performance_zoom_to_lines_btn = QPushButton("Zoom to Performance Lines")
        self.performance_zoom_to_lines_btn.clicked.connect(self._zoom_to_performance_lines)
        performance_plot_control_layout.addWidget(self.performance_zoom_to_lines_btn, 0, 0, 1, 1)
        self.performance_remove_lines_btn = QPushButton("Remove Performance Lines")
        self.performance_remove_lines_btn.clicked.connect(self._clear_performance_lines)
        performance_plot_control_layout.addWidget(self.performance_remove_lines_btn, 1, 0, 1, 1)
        swath_perf_layout.addWidget(performance_plot_control_groupbox, swath_perf_row, 0, 1, 2)
        swath_perf_row += 1

        self._update_performance_ping_time()

        performance_layout.addWidget(swath_perf_groupbox, performance_row, 0, 1, 2)
        performance_layout.setRowStretch(performance_row, 0)
        performance_row += 1
        performance_layout.setRowStretch(performance_row, 1)

        # --- ADCP Tab ---
        adcp_layout = self._begin_tab_grid(self.adcp_frame)
        adcp_layout.setColumnStretch(0, 1)
        adcp_layout.setColumnStretch(1, 2)
        adcp_row = 0

        adcp_params_groupbox = QGroupBox("ADCP Calibration Parameters")
        adcp_params_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        adcp_params_layout = QGridLayout(adcp_params_groupbox)
        adcp_params_layout.setSpacing(3)
        adcp_params_layout.setContentsMargins(9, 9, 9, 9)
        adcp_params_layout.setColumnStretch(0, 1)
        adcp_params_layout.setColumnStretch(1, 2)

        adcp_params_layout.addWidget(QLabel("Circle Diameter (m):"), 0, 0)
        self.adcp_circle_diameter_entry = QLineEdit("300")
        self.adcp_circle_diameter_entry.setToolTip("Diameter of each calibration circle (default 300 m).")
        adcp_params_layout.addWidget(self.adcp_circle_diameter_entry, 0, 1)

        adcp_params_layout.addWidget(QLabel("Survey Speed (kts):"), 1, 0)
        self.adcp_survey_speed_entry = QLineEdit("6")
        adcp_params_layout.addWidget(self.adcp_survey_speed_entry, 1, 1)

        adcp_params_layout.addWidget(QLabel("Turn Time (min):"), 2, 0)
        self.adcp_turn_time_entry = QLineEdit("5")
        adcp_params_layout.addWidget(self.adcp_turn_time_entry, 2, 1)

        adcp_layout.addWidget(adcp_params_groupbox, adcp_row, 0, 1, 2)
        adcp_row += 1

        adcp_pick_groupbox = QGroupBox("Plan Circles on GeoTIFF")
        adcp_pick_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        adcp_pick_layout = QGridLayout(adcp_pick_groupbox)
        adcp_pick_layout.setSpacing(3)
        adcp_pick_layout.setContentsMargins(9, 9, 9, 9)
        adcp_pick_layout.setColumnStretch(0, 1)
        adcp_pick_layout.setColumnStretch(1, 1)

        self.adcp_pick_circle1_center_btn = QPushButton("Pick Circle 1 Center")
        self.adcp_pick_circle1_center_btn.clicked.connect(self._toggle_adcp_pick_circle1_center)
        self.adcp_pick_circle1_center_btn.setEnabled(False)
        adcp_pick_layout.addWidget(self.adcp_pick_circle1_center_btn, 0, 0)

        self.adcp_pick_circle1_start_btn = QPushButton("Pick Circle 1 Start")
        self.adcp_pick_circle1_start_btn.clicked.connect(self._toggle_adcp_pick_circle1_start)
        self.adcp_pick_circle1_start_btn.setEnabled(False)
        adcp_pick_layout.addWidget(self.adcp_pick_circle1_start_btn, 0, 1)

        self.adcp_pick_circle2_center_btn = QPushButton("Pick Circle 2 Center")
        self.adcp_pick_circle2_center_btn.clicked.connect(self._toggle_adcp_pick_circle2_center)
        self.adcp_pick_circle2_center_btn.setEnabled(False)
        adcp_pick_layout.addWidget(self.adcp_pick_circle2_center_btn, 1, 0)

        self.adcp_pick_circle2_start_btn = QPushButton("Pick Circle 2 Start")
        self.adcp_pick_circle2_start_btn.clicked.connect(self._toggle_adcp_pick_circle2_start)
        self.adcp_pick_circle2_start_btn.setEnabled(False)
        adcp_pick_layout.addWidget(self.adcp_pick_circle2_start_btn, 1, 1)

        adcp_pick_hint_label = QLabel(
            "Circle 1: clockwise; Circle 2: counter-clockwise. "
            "Re-picking a center clears that circle's start until you pick a new one."
        )
        adcp_pick_hint_label.setWordWrap(True)
        adcp_pick_layout.addWidget(adcp_pick_hint_label, 2, 0, 1, 2)

        adcp_layout.addWidget(adcp_pick_groupbox, adcp_row, 0, 1, 2)
        adcp_row += 1

        adcp_plot_control_groupbox = QGroupBox("ADCP Plot Control")
        adcp_plot_control_groupbox.setSizePolicy(QSizePolicy.Policy.Preferred, QSizePolicy.Policy.Maximum)
        adcp_plot_control_layout = QGridLayout(adcp_plot_control_groupbox)
        adcp_plot_control_layout.setSpacing(3)
        adcp_plot_control_layout.setContentsMargins(9, 9, 9, 9)
        adcp_plot_control_layout.setColumnStretch(0, 1)
        adcp_plot_control_layout.setColumnStretch(1, 1)

        self.adcp_zoom_btn = QPushButton("Zoom to ADCP Cal")
        self.adcp_zoom_btn.clicked.connect(self._zoom_to_adcp_cal)
        self.adcp_zoom_btn.setEnabled(False)
        self.adcp_zoom_btn.setMinimumWidth(0)
        self.adcp_zoom_btn.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        adcp_plot_control_layout.addWidget(self.adcp_zoom_btn, 0, 0)

        self.adcp_show_direction_checkbox = QCheckBox("Show Direction of Travel")
        self.adcp_show_direction_checkbox.setChecked(False)
        self.adcp_show_direction_checkbox.setToolTip(
            "Show small red arrowheads on each ADCP circle segment indicating travel direction."
        )
        self.adcp_show_direction_checkbox.setEnabled(False)
        self.adcp_show_direction_checkbox.stateChanged.connect(self._on_adcp_show_direction_changed)
        self.adcp_show_direction_checkbox.setMinimumWidth(0)
        self.adcp_show_direction_checkbox.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        adcp_plot_control_layout.addWidget(self.adcp_show_direction_checkbox, 0, 1)

        self.adcp_clear_btn = QPushButton("Clear ADCP Cal Plan")
        self.adcp_clear_btn.clicked.connect(self._clear_adcp_plan)
        self.adcp_clear_btn.setEnabled(False)
        adcp_plot_control_layout.addWidget(self.adcp_clear_btn, 1, 0, 1, 2)

        self.adcp_show_info_btn = QPushButton("Show ADCP Cal Info")
        self.adcp_show_info_btn.clicked.connect(self._show_adcp_cal_info)
        self.adcp_show_info_btn.setEnabled(False)
        adcp_plot_control_layout.addWidget(self.adcp_show_info_btn, 2, 0, 1, 2)

        adcp_layout.addWidget(adcp_plot_control_groupbox, adcp_row, 0, 1, 2)
        adcp_row += 1
        adcp_layout.setRowStretch(adcp_row, 1)

        self._install_shared_survey_io(self._test_planning_layout)

        # --- 2. Main Plot Area (right side) ---
        self.plot_frame = QWidget()
        self.plot_frame.setMinimumSize(400, 300)  # Ensure minimum size
        plot_layout = QVBoxLayout(self.plot_frame)
        plot_layout.setContentsMargins(0, 0, 0, 0)
        # Matplotlib stays alive for plotting, export, and the profile chart.
        # It is not shown: the visible map is MapLibre.
        self.canvas = FigureCanvas(self.figure)
        self.canvas_widget = self.canvas
        self._mpl_canvas_host = QWidget(self)
        self._mpl_canvas_host.hide()
        mpl_host_layout = QVBoxLayout(self._mpl_canvas_host)
        mpl_host_layout.setContentsMargins(0, 0, 0, 0)
        mpl_host_layout.addWidget(self.canvas)
        self._show_map_planning_placeholder()
        self.map_view = MapLibreView(self.plot_frame)
        self.map_view.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        plot_layout.addWidget(self.map_view)

        print(f"Widgets created - param_scroll: {self.param_scroll is not None}, plot_frame: {self.plot_frame is not None}, canvas: {self.canvas is not None}")

        # Add stub for _on_parameter_change if missing
        if not hasattr(self, '_on_parameter_change'):
            def _on_parameter_change(event=None):
                pass
            self._on_parameter_change = _on_parameter_change

    def _install_two_row_tabs(self):
        """Show the test tabs on two rows so every name stays visible."""
        notebook = self.param_notebook
        bar = notebook.tabBar()
        bar.hide()
        bar.setMaximumHeight(0)
        rows = (
            (0, 1, 2, 5),
            (3, 4, self.survey_tab_index, self.overview_tab_index),
        )
        header = QWidget()
        header_layout = QVBoxLayout(header)
        header_layout.setContentsMargins(0, 0, 0, 0)
        header_layout.setSpacing(0)
        header.setStyleSheet(
            "QTabBar::tab {"
            " padding: 6px 10px;"
            " color: rgb(240, 240, 240);"
            " background: rgb(53, 53, 53);"
            " border: none;"
            " border-bottom: 3px solid transparent;"
            "}"
            "QTabBar::tab:selected {"
            " font-weight: bold;"
            " color: rgb(255, 165, 0);"
            " background: rgb(70, 70, 70);"
            " border-bottom: 3px solid rgb(255, 165, 0);"
            "}"
            "QTabBar[rowActive=\"false\"]::tab:selected {"
            " font-weight: normal;"
            " color: rgb(240, 240, 240);"
            " background: rgb(53, 53, 53);"
            " border-bottom: 3px solid transparent;"
            "}"
        )
        self._param_tab_bars = []
        self._param_tab_bar_indexes = []
        for row_indexes in rows:
            tab_bar = QTabBar(header)
            tab_bar.setExpanding(True)
            tab_bar.setUsesScrollButtons(False)
            tab_bar.setDrawBase(True)
            mapping = []
            for index in row_indexes:
                if index is None or index < 0:
                    continue
                mapping.append(index)
                tab_bar.addTab(notebook.tabText(index))
            tab_bar.tabBarClicked.connect(
                lambda clicked, mapping=mapping: self._on_two_row_tab_clicked(mapping, clicked)
            )
            header_layout.addWidget(tab_bar)
            self._param_tab_bars.append(tab_bar)
            self._param_tab_bar_indexes.append(mapping)
        self._test_planning_layout.insertWidget(0, header)
        notebook_index = self._test_planning_layout.indexOf(notebook)
        if notebook_index >= 0:
            self._test_planning_layout.setStretch(notebook_index, 1)
        notebook.currentChanged.connect(self._sync_two_row_tabs)
        self._sync_two_row_tabs(notebook.currentIndex())

    def _on_two_row_tab_clicked(self, mapping, clicked):
        if clicked < 0 or clicked >= len(mapping):
            return
        self.param_notebook.setCurrentIndex(mapping[clicked])

    def _sync_two_row_tabs(self, current):
        bars = getattr(self, "_param_tab_bars", None) or []
        mappings = getattr(self, "_param_tab_bar_indexes", None) or []
        for tab_bar, mapping in zip(bars, mappings):
            active = current in mapping
            tab_bar.blockSignals(True)
            tab_bar.setCurrentIndex(mapping.index(current) if active else -1)
            tab_bar.blockSignals(False)
            tab_bar.setProperty("rowActive", active)
            style = tab_bar.style()
            style.unpolish(tab_bar)
            style.polish(tab_bar)
            tab_bar.update()
