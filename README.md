# SAT/QAT Planner

![Example Plot](media/SAT_Planner.jpg)

A comprehensive Shipboard Acceptance Testing (SAT) and Quality Assurance Testing (QAT) planning tool with GeoTIFF support, built with PyQt6.

## Overview

The SAT/QAT Planner is a desktop application designed for planning and visualizing multibeam testing and calibration operations. It supports seven planning modes plus an **Overview** of the whole operation:
- **Calibration Survey Planning**: Plan pitch, roll, and heading calibration lines
- **Accuracy Survey Planning**: Generate parallel survey lines with customizable parameters
- **Line Planning**: Interactive line drawing with real-time elevation profiles
- **Backscatter Normalization Planning**: Interactive line and area selection for backscatter calibration
- **Performance (Swath) Survey Planning**: Plan a four-heading swath performance test with optional RX-noise BIST legs relative to swell direction
- **ADCP Calibration Planning**: Plan dual-circle ADCP calibration tracks with segment-based profiles and import/export
- **Survey Planning**: Draw a line, add parallel offset lines, choose the starting point, and optionally clip the pattern to a mask polygon
- **Overview**: Order finished test plans and points, steam between them, and build a dated schedule on the imagery map

## Key features

- **Map**: local MapLibre map with an imagery basemap, NOAA ENC charts, EEZs, and shapefile overlays; a measurement tool and a camera to save or copy the map
- **Bathymetry**: load a GeoTIFF, or use **Download Online Bathymetry** (GEBCO 2026, GMRT, NCEI multibeam mosaics, WGOM-LI-SNE). A topography GeoTIFF can be added as a land underlay. When an imported plan has no grid, GMRT download is offered for the survey area
- **Display**: Shaded Relief, Shaded Slope, Hillshade, Slope, and Kongsberg EM712 / EM304 / EM124 depth modes, with contours and slope and depth range overlays. The hillshade can be Weighted (true scale), Multidirectional (USGS/GDAL) or Classic, with adjustable vertical exaggeration, light azimuth and light elevation. The map picture is drawn at the map's screen resolution
- **Profiles**: elevation and slope profiles along planned lines; moving the pointer along a profile marks that point on the map
- **Survey info**: times, distances, transits, depth and slope extremes, and waypoints in DMM and DDD for each planned test; Overview builds a dated schedule of the whole operation
- **Import**: DDD, DMS, DMM, LNW, CSV, GeoJSON, GPX, shapefile, and GeoPackage
- **Export**: GeoJSON and `*_params.json` (always), plus shapefile, GeoPackage, SIS ASCIIplan, Hypack LNW, KML, GPX, CSV/TXT waypoints, map and profile PNGs, and GeoTIFF, chosen with **Export Types**. Reopening a plan restores its settings and grid

The [User Guide](docs/USER_GUIDE.md) describes every tab, control, export file, and setting.

## Requirements

`environment.yml` lists every package with the versions the planner is tested with. It is the easiest way to set up (see **Installation**).

### Python Version
- Python 3.12 or higher (tested with 3.13). Current numpy and rasterio releases need 3.12

### Required (the planner does not start without these)
- PyQt6
- PyQt6 WebEngine (the map view; pip package `PyQt6-WebEngine`, conda package `pyqt6-webengine`)
- matplotlib (profile chart and export figures)
- numpy
- rasterio (GeoTIFF reading and writing)
- pyproj (projections and distances)
- Pillow (PIL) (imagery, charts, and `*_low.png` email copies)
- requests (Download Online Bathymetry and GMRT download after import)

### Required for GeoTIFF and shapefile features
- shapely
- fiona

Without shapely or fiona the planner still starts, shows a **Missing Libraries** warning, and turns off GeoTIFF loading and shapefile import and export.

### Optional
- **colormaps** – Extra Shaded Relief colormaps (ice, arctic, sapphire, torch); without it those options are omitted from the Color Map cycle

## Installation

### Option 1: Using Pre-built Executable

Download the latest executable from the [Releases](https://github.com/seamapper/SAT_Planner/releases) page:
- `SAT_Planner_v2026.52.exe` (Windows) or newer — version is in the filename (see `sat_planner/constants.py`).
- `SAT_Planner_v<version>.app` (macOS) — if available

No installation required - just run the executable or app bundle.

### Option 2: From Source

1. Clone the repository:
```bash
git clone https://github.com/seamapper/SAT_Planner.git
cd SAT_Planner
```

2. Install dependencies:

**Using conda (recommended for Windows and macOS):**
```bash
conda env create -f environment.yml
conda activate sat-planner
```
This uses conda-forge only. Qt WebEngine (the map view) is not on the Anaconda defaults channel, and mixing channels can leave Qt and GDAL libraries that do not match.

**Using pip:**
```bash
pip install PyQt6 PyQt6-WebEngine matplotlib numpy rasterio pyproj shapely fiona Pillow requests colormaps
```
(`colormaps` is optional, for the ice/arctic/sapphire/torch color maps.)

3. Run the application:
```bash
python SAT_Planner_PyQt.py
```

## Getting started

1. Start the planner: `python SAT_Planner_PyQt.py` (or run the built app).
2. Load bathymetry with **Load Bathymetry GeoTIFF** or **Download Online Bathymetry**, or use **Import** to open an existing plan.
3. Choose a planning tab, plan the lines, check them with the tab's survey-info dialog, and use **Export**.

See [Basic workflow](docs/USER_GUIDE.md#basic-workflow) and the [Planning tabs](docs/USER_GUIDE.md#planning-tabs) in the User Guide for each tab's steps.

## Building from Source

### Building for Windows

1. Install PyInstaller (already included if you set up with `environment.yml`):
```bash
pip install pyinstaller
```

2. Run the build script (edit `build_exe.bat` to set `PYTHON_PATH` if needed):
```bash
build_exe.bat
```

Or build manually: `pyinstaller SAT_Planner.spec`. The executable is created in `dist` as `SAT_Planner_v<version>.exe` (version from `sat_planner/constants.py`). `pyi_rth_geospatial_dll.py` runs at startup in the frozen app: it sets GDAL/PROJ paths and points Qt WebEngine at the packaged map helper so the window can open.

### Building for macOS

Run the build script (set `PYTHON_PATH` to the Python that has the planner's dependencies, if it is not the default in the script):

```bash
PYTHON_PATH=/path/to/env/bin/python ./build_app.sh
```

The script builds `media/CCOM.icns` from `media/CCOM.png`, runs PyInstaller with `SAT_Planner_macOS.spec`, and ad-hoc signs the bundle with `macos/entitlements.plist` so Qt WebEngine's map helper can start. The app is created in `dist` as `SAT_Planner_v<version>.app` (version from `sat_planner/constants.py`). Developer ID signing, notarization, and DMG packaging are not done by the script.

## Project structure

The application is organized as a package plus a launcher:

- **`SAT_Planner_PyQt.py`** – Entry point; creates the main window and runs the app (`python SAT_Planner_PyQt.py`).
- **`sat_planner/`** – Core package:
  - **`constants.py`** – Version, config path, geospatial library availability, Shaded Relief colormap options, default slope-overlay bands, and the smallest and largest elevation grid size for the map.
  - **`shading.py`** – True-scale hillshade from the real cell size in meters: the Weighted and Multidirectional (USGS/GDAL) methods.
  - **`config_store.py`** – Safe reading and writing of the settings file: writes replace the file in one step, and an unreadable file is set aside as `.corrupt-<date-time>`.
  - **`deferred_params.py`** – Parameter fields that apply their value on Enter or when focus leaves, shown in amber while a change is pending.
  - **`export_utils.py`** – Shared export writers: DDD/DMM/DMS CSV and TXT, SIS asciiplan, Hypack LNW, GPX, and KML; UTM zone from points; PNG helpers (`save_export_png`, `*_low.png` email copies).
  - **`performance_import_dialog.py`** – Assignment dialog for mapping imported segments to Performance swath lines 1–4 and optional BIST 1–4.
  - **`import_survey_dialog.py`** – Post-import GMRT bathymetry prompt when a survey has no planning GeoTIFF.
  - **`dyn_vert_exag_dialog.py`** – Dialog for editing dynamic vertical exaggeration breakpoint tables (Map Options → Vertical Exaggeration).
  - **`map_options_dialog.py`** – Non-modal Map Options dialog. Survey tabs show Map Overlay Options and GeoTIFF Overlay Options, with legend and labels under Add Shapefile. Overview keeps the GeoTIFF controls and hides the survey point and line labels.
  - **`overview_planner.py`** – Overview stops, transits, schedule clocks, GeoJSON/KML for the overview map, and the overview JSON document.
  - **`maplibre/`** – Local MapLibre page (`index.html`, `maplibre-gl.js`, `maplibre-gl.css`) and the Qt web view that hosts it (`map_view.py`), plus the map preview in the import assignment dialogs (`assignment_preview.py`). MapLibre is loaded from these files, not from a network CDN.
  - **`utils_geo.py`** – Coordinate helpers (e.g. decimal degrees to DDM).
  - **`utils_ui.py`** – UI helpers (message boxes, confirmations).
  - **`bathymetry_download/`** – Interactive **Download Online Bathymetry** dialog (map preview, AOI, multi-source download workers; vendored from Bathymetry Downloader).
  - **`gmrt_split.py`** – Split combined GMRT GeoTIFF into topo/bathy grids (used by import GMRT and download flows).
  - **`mixins/`** – Feature mixins used by the main window:
    - **BasemapMixin** – Imagery basemap and NOAA ENC Charts overlays.
    - **GeoTIFFMixin** – Load/remove GeoTIFF, display mode, dynamic resolution, contours, slope-overlay bands/opacity.
    - **PlottingMixin** – Survey plan plot, limits, colorbars, DDM axis labels.
    - **SurveyParsersMixin** – DDD/DMS/DMM/LNW parsers (lines and polylines), UTM zone dialog.
    - **GMRTDownloadMixin** – GMRT GridServer download and load GeoTIFF (post-import prompt and download flows).
    - **ReferenceMixin** – Accuracy tab (reference/survey line planning), export/import.
    - **CalibrationMixin** – Calibration tab, pitch/roll/heading lines, export/import.
    - **LinePlanningMixin** – Line planning tab, draw/edit, profile, statistics.
    - **PerformanceMixin** – Performance tab: ping/line-length math, pick center/depth, plot/info, import/export hooks, debounced auto-plot.
    - **AdcpMixin** – ADCP tab: dual-circle calibration, import/export, profiles.
    - **ProfilesMixin** – Crossline, pitch, line-planning, backscatter, performance, and ADCP elevation profiles.
    - **MapInteractionMixin** – Click, scroll, pan, zoom, pick center/pitch/roll, measurement tool.
    - **ExportImportMixin** – Shared Import/Export UI, save/load parameters, export survey files, **Select Export Directory** dialog with **Export Types** button, post-import GMRT prompt.
    - **OverviewMixin** – Overview tab: load plans and points, order, clocks, map, and the shared overview import/export.
    - **SurveyMappingMixin** – Survey tab: drawn line, vertex edit, offset lines, start selection, mask polygon, and survey import/export.
    - **DeferredParamsMixin** – Hooks parameter fields up to `deferred_params.py` so edits apply on Enter or focus loss.
    - **ConfigMixin** – Last-used directories (including the overview folder), config load/save, persisted **Export Types** options, **`vert_exag_table`**, **`shaded_relief_cmap`**, **`slope_overlay_bands`**, and **`slope_overlay_opacity`** (with migration from legacy `map_png` / `profiles_png` keys).
- **`tests/`** – Automated tests; see [Running the tests](#running-the-tests).

## Running the tests

The tests cover the parts of the planner that do not need the window: coordinate conversion, the survey file writers and readers (including export-then-import round trips), the settings file, grid masking, Kongsberg depth modes, and the Overview schedule. From the repository root, in the `sat-planner` environment:

```bash
python -m pytest
```

They take a few seconds and use only temporary folders, so your settings file and exports are not touched. Tests marked `xfail` describe known bugs that are not fixed yet; pytest lists them at the end with the reason.

## Troubleshooting

### GeoTIFF Loading Issues

- Ensure the GeoTIFF file is valid and not corrupted
- Check that the file uses a supported CRS
- Large files may take time to load - be patient
- Try enabling **Dyn Res** for better performance
- If `rasterio` fails to load a DLL and a QPS Fledermaus install is on `PATH`, the launcher drops Fledermaus folders from this process only (the Windows system `PATH` is not changed)

### Import Errors

If the planner stops at startup with `ModuleNotFoundError`:

1. **Check Python environment**: Make sure you are running the Python that has the dependencies (for example, `conda activate sat-planner` first)
2. **Install dependencies**: Create the environment with `conda env create -f environment.yml`, or install the missing package. Every package under **Required** must be present for the planner to start
3. **Windows users**: conda (conda-forge) is the easiest way to get rasterio, pyproj, and Qt WebEngine with matching libraries

### Application Runs Without GeoTIFF Support

If **shapely** or **fiona** is missing, or a geospatial library fails to load, the planner still starts with limited functionality:
- A **Missing Libraries** warning is displayed
- Basic survey planning still works
- GeoTIFF loading and shapefile import and export are turned off
- In the built app, the error is also written to `~/sat_planner_geospatial_error.log`

### Performance Issues

- Large GeoTIFF files may cause slow loading
- Enable **Dyn Res** to improve performance
- On large or scaled screens the map picture is drawn at full screen resolution; turning off **High Res Display** makes views with contours faster
- Consider using smaller tiles or downsampled data
- Close other applications to free up memory

## Recent changes

- **v2026.55**: **Map Options** has a **Hillshade** method. **Weighted (true scale)** (the default) lights the ground from four directions around the chosen azimuth. **Multidirectional (USGS/GDAL)** is the USGS method used by `gdaldem -multidirectional`, with lights at 225, 270, 315 and 360 degrees weighted by how each slope faces. **Classic** is the earlier average of four opposite lights. The first two work out the slope from the real cell size in meters, so the shading looks the same at every zoom, slopes facing the light are bright and slopes facing away are dark; they use the new **V.E.**, **Azimuth** and **Elevation** boxes (defaults 3, 315° and 45°), while Classic keeps the **Vertical Exaggeration** table. The method and light settings are saved. The hillshade is drawn several times faster, and a hillshade is no longer reused for a different grid after zooming. The bathymetry grid and map picture now follow the map's size in screen pixels (1800 to 4096 pixels) instead of a 900-pixel picture, so the map stays sharp on large and scaled screens; with **High Res Display** on, the contour picture uses the same size. Elevation profiles redraw without reading the GeoTIFF again. The unused survey-parameter save and load code is removed.
- **v2026.54**: DMM and DMS exports keep the minus sign for points between 0 and -1 degree (just west of Greenwich or just south of the equator); earlier files with such points need to be exported again. **NOAA ENC Charts** tiles that fail to load are retried after 3, 10 and 30 seconds instead of staying blank. Depth images and imagery or chart layer changes sent while map tiles are still loading are no longer dropped, so the hillshade stays on the map. The **ADCP Cal** circles and elevation profile appear much faster after the last start point is picked. Saving or copying the map picture no longer holds up the window. Errors the planner recovers from are written to `~/.sat_planner.log`. Automated tests run with `python -m pytest` from the repository root.

Earlier versions are listed in the [Changelog](CHANGELOG.md).

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## License

This project is licensed under the BSD 3-Clause License - see the [LICENSE](LICENSE) file for details.

Copyright (c) 2025, University of New Hampshire Center for Coastal and Ocean Mapping / Joint Hydrographic Center (UNH/CCOM-JHC)

## Contact

For questions or issues, please contact:
- Email: pjohnson@ccom.unh.edu
- Organization: UNH/CCOM-JHC

## GMRT

Bathymetry/topography data available through **Download Online Bathymetry**, post-import GMRT prompts, and related download flows includes GMRT and other sources as documented in the dialog. GMRT synthesis citation:

Ryan, W. B. F., S.M. Carbotte, J. Coplan, S. O'Hara, A. Melkonian, R. Arko, R.A. Weissel, V. Ferrini, A. Goodwillie, F. Nitsche, J. Bonczkowski, and R. Zemsky (2009), Global Multi-Resolution Topography (GMRT) synthesis data set, *Geochem. Geophys. Geosyst.*, 10, Q03014, doi:[10.1029/2008GC002332](https://doi.org/10.1029/2008GC002332).

Data doi: [10.1594/IEDA.100001](https://doi.org/10.1594/IEDA.100001).

## Acknowledgments

Developed at the University of New Hampshire, Center for Coastal and Ocean Mapping - Joint Hydrographic Center (UNH/CCOM-JHC) under grant NA25NOSX400C0001-T1-01 from the National Oceanic and Atmospheric Administration (NOAA).
