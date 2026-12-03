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

## Features

### Core Functionality
- **Multi-tab Interface**: Calibration, Accuracy, Line, and ADCP on the first row; Backscatter, Performance, Survey, and Overview on the second. The rows sit directly under **Bathymetry/Topography GeoTIFFs** (there is no Test Planning frame). The selected tab name is orange and bold, with an orange bar under it
- **Shared Import/Export**: One **Import/Export** group at the top of the open tab. Changing tabs moves that same group. The button text and the **Export Name** field follow the tab: **Import/Export Calibration Plan**, **Accuracy Plan**, **Line Plan**, **Backscatter Line**, **Performance Plan**, **ADCP Cal**, **Survey**, and **Overview**. When that tab’s plan is complete, the **Export** label and the tab’s **Show … Info** label turn **orange and bold** (the button face does not change). A plan is complete when every part of that test exists: Calibration = pitch, roll, and both heading lines; Accuracy = survey lines, plus the crossline when crossline passes is greater than 0; Line = a line with at least two points; Backscatter = a centerline; Performance = four swath lines; ADCP = both circles; Survey = a drawn line with at least two vertices; Overview = at least one stop
- **Dark Theme**: Qt GUI always uses a dark theme. The map is a local MapLibre view (bathymetry image, survey lines, imagery, and charts). The profile chart stays matplotlib
- **Startup Guidance**: The map and profile plots show *Load a Test Plan or Bathymetry to begin planning* until bathymetry or survey geometry is loaded. At startup, **Load Bathymetry GeoTIFF**, **Download Online Bathymetry**, and the shared **Import** button are orange and bold until a grid is loaded or a survey plan exists
- **GeoTIFF Support**: Load and visualize elevation data from GeoTIFF files
- **Download Online Bathymetry**: **Download Online Bathymetry** in the **Bathymetry/Topography GeoTIFFs** panel opens an interactive dialog (GEBCO 2026, GMRT Topo-Bathy / Observed Only, NCEI multibeam mosaics, WGOM-LI-SNE) with map preview, AOI selection, and GeoTIFF download into the planner
- **GMRT on Import**: After you **select a survey file**, if the import has **no planning bathymetry** (no `geotiff_path` in metadata, or the saved file is missing), a dialog offers **GMRT download** for the survey area (**Cell Size** 60/120/240/480/960 m matching Download Bathymetry, default **60 m**; buffer; optional Split Topo/Depths). If bathymetry was loaded from the survey, the dialog is skipped. While a download is in flight, the **Import** button turns orange as **Downloading GMRT - Click to Cancel**; clicking again cancels the worker, removes any partial file, and restores the button
- **Map Options** (icon, lower-left of the map): Non-modal dialog. **Map Overlay Options** holds Imagery Basemap, NOAA ENC + opacity, EEZs + opacity, Add/Remove Shapefile, then **Legend**, **Point Label** (on by default), and **Line Label** (off by default; names are drawn along each line). **GeoTIFF Overlay Options** holds **Map Display**, **Color Map**, **Bathymetry** (on by default; the colorbar is hidden while it is off), **Topography**, **Colorbar**, Vertical Exaggeration, Dyn Res, Contours, **High Res Display** (on by default; sharper on-screen contours), and multi-range Slopes. On the **Overview** tab the same GeoTIFF controls stay available and the planning grid is drawn under the overview. Point Label and Line Label are hidden there. Switching tabs while the dialog is open places it above the map button again. The icon is orange while the dialog is open and white when it is closed. Qt overlay icons are not included in exported map PNGs
- **Home** (house icon above the map **+** / **−** buttons): Zooms to the current tab’s survey, or to every stop and transit when Overview is current
- **Measurement Tool** (icon to the right of Map Options): Toggle distance/heading measure mode; orange thick `+` cursor while active; bottom-strip prompt explains how to deactivate. The icon is orange while measuring and white when idle
- **Camera** (icon to the right of Measurement): Captures the current map (bathymetry, lines, labels, and the on-screen colorbar and legend when those are on) and asks whether to **Save PNG** or **Copy to clipboard**
- **Interactive Plotting**: Drag to pan and scroll to zoom with the map’s own gestures. Draw, pick, and drag survey plans on the map (no matplotlib toolbar)
- **Real-time Statistics**: Calculate survey distances, times, and comprehensive statistics
- **Elevation Profiles**: View elevation and slope profiles for drawn lines. **Select Profile**, **Show Slope Profile**, and **About This Program** share the line under the profile. **Select Profile** is on the left (Calibration: Pitch or Roll; Accuracy: crossline or a main line; Survey: the drawn line, then the numbered survey lines). **Show Slope Profile** is immediately to its right. **About This Program** stays at the right. The selector is hidden on the other tabs. Moving the pointer across the profile places a marker at that distance on the map and on the elevation curve, and on the slope curve when **Show Slope Profile** is on. The map tooltip shows latitude, longitude, elevation, and slope for that point
- **Export Capabilities**: Export survey plans in CSV, Shapefile, GeoJSON, GeoPackage, asciiplan, LNW, KML, GPX, PNG (high and/or low resolution), and companion text/statistics formats (varies by tab)
- **Export Name**: Suggested basenames update automatically when blank or still matching the auto-generated pattern; **custom Export Names are preserved** and are not overwritten on Enter/blur or when plan parameters regenerate (Accuracy, Performance, Calibration, ADCP, Backscatter)
- **Export Types**: Opened from the **Select Export Directory** dialog (Action button); toggle optional export products by format; choices are saved in `~/.cal_ref_planner_config.json` under `export_type_options`
- **Survey Import**: Use the **Import** button at the top of the open tab (its label follows that tab). Import calibration, accuracy, performance, line, backscatter, ADCP, and mapping-survey plans from DDD, DMS, DMM, LNW, CSV, GeoJSON, GPX, shapefile (`.shp`), or GeoPackage (`.gpkg`) (calibration, accuracy, and performance imports use an assignment dialog when geometry is ambiguous; shapefile/GPKG geometry is reprojected from its source CRS to WGS84 automatically). **Import Overview** reads an overview `{name}.json`. **GMRT bathymetry** is offered **after** file selection when no planning GeoTIFF is available (if a grid is already loaded, choose **Keep existing grid** or **Download new GMRT grid**). The prompt lets you choose **Cell Size (m)** (same GMRT presets as Download Bathymetry: 60/120/240/480/960, default **60**), a **Degrees** buffer (fixed box around survey center) or **Percent of survey** buffer (expand the visible map-frame bounds; default **20%**); cell size, buffer mode, and amounts are remembered in `gmrt_import_options`
- **EEZ Overlay**: EEZ layer with opacity control (default 80%) and hover `GEONAME` tooltip lookup (controls in Map Options)
- **Visualization Shapefile Toggle**: `Add Shapefile` / `Remove Shapefile` in Map Options after loading, allowing quick removal of visualization overlays

### Calibration Survey Planning
- Draw pitch and roll calibration lines interactively
- Generate heading calibration lines from pitch line
- **Reverse Line Direction**: Flip start/end of any calibration line(s) (Pitch, Roll, Heading1, Heading2) via checkboxes
- **Lead-In (m)** parameter (default `0`) adds calibration run extensions:
  - Pitch: `PLLI` (lead-in), `PLLO` (lead-out)
  - Roll: `RLLI` (lead-in), `RLLO` (lead-out)
  - Heading 1: `H1LI` (lead-in only), Heading 2: `H2LI` (lead-in only)
- Lead-in/out segments are plotted in calibration colors with **dashed** style; main calibration lines remain **solid**; lead segments are excluded from legend entries
- If a calibration line is reversed, lead-in stays with line start and lead-out (Pitch/Roll) stays with line end
- **Line Offset (m)** (the perpendicular distance between the pitch line and each heading line): When drawing, the field is filled with the median GeoTIFF depth along the pitch line (recommendation mode). When importing a plan that already contains heading lines, the field is filled with the actual perpendicular distance from the pitch line to the imported heading lines (computed with `pyproj.Geod`) and **locked** so a subsequent GeoTIFF / GMRT load doesn't overwrite it. Sidecar `line_offset` in a `*_params.json` still wins over both. The lock releases when the user picks a new pitch line, edits the existing pitch line, or starts a fresh calibration survey, at which point depth-driven recommendation resumes.
- Display pitch line depth statistics (shallowest, maximum, mean, median)
- Configure turn time for accurate time estimates
- Import calibration surveys (DDD/DMS/DMM/LNW, CSV, GeoJSON, Shapefile `.shp`, GeoPackage `.gpkg`); **suggested line assignment** from file labels or geometry (Pitch = middle parallel line, Roll = non-parallel, Heading1/2 by file order); **GMRT download offered after import** when no planning GeoTIFF is present
- GeoJSON import loads geometry from **`{name}.geojson`**; **`{name}_params.json`** in the same folder (if present) supplies **survey speed**, **turn time (min)**, **lead-in (m)**, **heading line offset**, and **export name** so you can edit those fields without changing the geometry file
- Import auto-zooms to the extents of all loaded calibration geometry, including lead-in/out when present
- **Calibration Survey Info** dialog and *_info.txt with **Calibration Waypoints (DMM)** and **Calibration Waypoints (DDD)** sections (including core start/end waypoints and lead waypoints when lead-in is nonzero)
- **Calibration Survey Info** / `*_info.txt` timing includes lead distance; for Pitch/Roll reciprocal runs, per-pass timing is `lead-in + main line` (far-end lead-out is treated as the reciprocal lead-in)
- Comprehensive statistics with survey time, transit time, and turn time breakdowns
- Validation warning when heading line offset exceeds 2x shallowest depth
- Export calibration survey plans with detailed statistics (shared DDD/DMM/DMS CSV and TXT, asciiplan, LNW via `sat_planner.export_utils`)
- Default **Export Name** format: `cal_depth<m>m_pitch<deg>deg`; custom names are preserved when the pitch line / offset updates

### Accuracy Survey Planning
- Generate parallel survey lines with customizable parameters
- Auto-regenerate plans when parameters change (with debounce)
- Configure line length, spacing, heading, speed, and turn time
- **Main Line Lead-In (m)** (default `0`) adds that distance before the start of each main line, in the direction the line is run. `0` leaves the lines unchanged. A larger value is drawn dashed, in the same blue as the main line, and labeled `L1LI`, `L2LI`, …. The main lines stay **solid blue**. The crossline stays **solid navy**. Line time, transits, **Accuracy Survey Info**, `*_info.txt`, and the exported plan include the lead-in. The value is saved as **`main_line_lead_in_m`** and restored on import. The elevation profile stays on the main line itself
- Import accuracy surveys (DDD/DMS/DMM/LNW, CSV, GeoJSON, Shapefile `.shp`, GeoPackage `.gpkg`); **suggested crossline and reference line order** (crossline by orientation, reference lines in file order); **GMRT download offered after import** when no planning GeoTIFF is present
- **Accuracy Survey Info** dialog and *_info.txt with **Survey Plan** and **Export Date**, **Main Line Lead-In**, crossline depth/slope extrema (minimum/maximum depth and slope from the full crossline profile), and **Accuracy Waypoints (DMM)** / **Accuracy Waypoints (DDD)** sections (`L1LI` when lead-in is set, then L1S/L1E, L2S/L2E, …, CLS/CLE)
- `*_info.txt` for Accuracy now uses the same base text content as **Accuracy Survey Info** (with export-only degree-symbol normalization)
- Calculate comprehensive survey statistics with time breakdowns
- Survey time breakdown showing main lines, crossline, transit, and turn times
- Export accuracy survey plans with detailed statistics (shared DDD/DMM/DMS CSV and TXT, asciiplan, LNW via `sat_planner.export_utils`)
- Default **Export Name** format: `acc_depth<m>m_cross<deg>deg`; a typed custom name is kept unless Reset clears the plan

### Performance (Swath) Survey Planning
- **Purpose**: Support **swath performance** evaluation with **four legs** on headings **0°, 45°, 90°, and 135° relative to swell direction** (different aspects into/across/with/oblique to the seas). Each leg combines **swath collection** along the main segment (P1S–P4E) with **RX noise BIST** on the map extension from each line end when BIST time is non-zero.
- **Parameters**: Central lat/lon (**Pick Center from GeoTIFF** on Performance), **Swell Direction** (default **0°**), swath angle, sound velocity, test depth, pings, test speed, BIST time, turn time; **Line Length (m)** from speed and along-track collection time.
- **Plot Performance Lines** plus a dedicated **Performance Plot Control** group (`Zoom to Performance Lines`, `Remove Performance Lines`); **Show Performance Test Info** (pattern, legs, transits, times, waypoints DMM/DDD). Exported performance `*_info.txt` uses the same detailed content and includes **Performance Survey** and **Export Date** at the top.
- In **Calculated Time & Distance**, total test time is shown on one line (`min` + `hr`) and line length is shown on one line (`m`, `km`, `nm`)
- **Auto-plot** (debounced) after editing test parameters or after performance pick-center when inputs are valid.
- **Profile** (Performance tab): line 1 swath + first BIST segment; **sienna** / **gold** to match the map.
- **Performance Import/Export**: same product family as Accuracy exports plus `{name}_performance_params.json`; **GMRT download offered after import** when no planning GeoTIFF is present; assignment dialog when import geometry is ambiguous. Default export basename: `perf_swell<deg>_depth<m>m` (custom Export Names are preserved)
- **Map markers**: **Perf Central Pt** vs **Acc Central Pt** (green accuracy center only when an accuracy plan is loaded).

### Line Planning
- Interactive line drawing with waypoint support. With **Line Label** on, each segment is named **LS1**, **LS2**, …; waypoint labels stay **WP1**, **WP2**, …
- **Reverse Line Direction**: Flip start and end of the line (one click)
- Real-time elevation profiles as you draw
- Edit existing lines by dragging waypoints
- Import/export line plans (DDD, DMS, DMM, LNW, CSV, GeoJSON, Shapefile `.shp`, GeoPackage `.gpkg`; single polyline, no assignment dialog)
- **GMRT download offered after import** when no planning GeoTIFF is present
- **Survey Info** dialog and *_info.txt with **Line Plan Waypoints (DMM)** and **Line Plan Waypoints (DDD)** sections (WP1, WP2, …). The run time is written as **Total Time** (same label as the other surveys). Older line plans that say **Estimated Time** still load
- Calculate survey statistics for drawn lines
- Export uses shared DDD/DMM/DMS CSV and TXT, asciiplan, LNW via `sat_planner.export_utils`
- Line export writes `*_params.json` including line survey speed, GeoTIFF path, visualization shapefile path list, and optional **`vert_exag_table`** / **`shaded_relief_cmap`** / **`slope_overlay_bands`** / **`slope_overlay_opacity`**

### Backscatter Normalization Planning
- Dedicated **Backscatter** tab with criteria controls and a line/area planning workflow
- Optional **Load Backscatter GeoTIFF** and **Show Backscatter Grid** overlay (resampled to current bathymetry grid/extent)
- **Show Normalization Areas** overlay based on slope-band filtering with configurable color/opacity
- Optional filters for depth range, minimum connected area, minimum feature width/height, and percentile clipping
- **Backscatter Line Planning** (group **Line/Area Info**): **Select Area/Line**, **Move Waypoints** (drag centerline endpoints `BS1S`/`BS1E` while preserving area half-width), **Clear Area/Line**, **Edit Area Width**, **Show Area Stats**; **Box Width (m)** field (debounced) syncs with geometry and can set normalization width (`half_width = width / 2`)
- Centerline with lead-in/lead-out and area width planning; map labels include `BS1LI`, `BS1S`, `BS1E`, `BS1LO`
- **Show Area Stats** and **Survey Info** / `*_info.txt` include line/area metrics, **Normalization Area Width** (full width = `2 × half_width_m`), and waypoint sections in DMM/DDD
- Import/export backscatter line products (respects **Export Types** toggles, including map/profile PNG high and low); exports include `{name}_backscatter_stats.png` (+ optional `*_low` copy) when map PNG export is enabled
- Default **Export Name** format: `BS_YYYYMMDD_<mean depth>`; custom names are preserved when geometry regenerates the suggested name
- Optional GMRT download offered after import when no planning GeoTIFF is present

### ADCP Calibration Planning
- **ADCP** tab: dual-circle calibration tracks (36 segments per circle), diameter/speed/turn-time parameters, and map markers for circle centers and travel direction. After each pick, the next button’s label turns **orange and bold** (**Pick Circle 1 Start**, then **Pick Circle 2 Center**, then **Pick Circle 2 Start**) and returns to normal once that point is chosen
- **ADCP Plot Control**: Zoom to plan, show direction of travel, clear plan, **Show ADCP Cal Info**
- Import/export ADCP calibration (same survey file families as other tabs where applicable); `{name}_adcp_params.json` sidecar; **GMRT download offered after import** when no planning GeoTIFF is present
- Elevation profile follows circle segments when bathymetry is loaded

### Survey Planning
- **Survey** tab (**Mapping Survey**): draw a line, reshape it, then add parallel offset lines. **Draw Line** uses left-click to add vertices and right-click to finish. **Move Vertices** drags the drawn line (red start, green middle, blue end). **Reverse Direction** swaps the start and end, and port and starboard swap with them
- **Spacing**, **Lines**, **Lead-In**, and **Side** (Port, Starboard, or Both; default Both, 100 m, one line per side, lead-in `0`) control the offsets. **Add Offset Lines** builds them from the drawn line. Port is green, to the left of the line direction. Starboard is red, to the right. The drawn line, the port lines, and the starboard lines are all **solid**. **Lead-In (m)** adds that distance before the start of every survey line, in the direction that line is run. The added part is **dashed**, in the line’s color, and labeled `L1LI`, `L2LI`, …. A mask cuts off any lead-in that would fall outside it. Line time, transits, **Show Survey Info**, `*_info.txt`, and the exported plan include the lead-in that remains. The value is saved as **`lead_in_m`**. The elevation profile stays on the line vertices. Changing the spacing, count, or side rebuilds offsets that have already been added. **Clear Offset Lines** removes them and keeps the drawn line. The map legend lists **Port** once and **Starboard** once; the drawn line keeps its own name. Opening the Survey tab leaves the current map zoom alone
- **Select Beginning** asks for a click on an end of an outside line. That point becomes line 1, point 1. Lines are then numbered in a sinuous order (L1, L2, …). Points are `L` + line number + `P` + point number, as in **L1P1**. Until a beginning is chosen, offset lines are drawn without those names. Export and **Show Survey Info** wait for that choice when offset lines exist. The drawn line is kept as the source of the pattern; later edits rebuild the offsets from it
- **Survey Info** on the tab shows the shallowest depth, maximum depth, minimum slope, and maximum slope across every survey line, plus **Survey Speed** (default 8 knots). **Show Survey Info** and `{name}_info.txt` report the full survey: lead-in, each line, the transits between lines, the total time, and every point in run order (`L1LI` before `L1P1` when lead-in is set). With a mask, those figures follow the clipped lines
- **Draw Mask** draws a polygon on the map (left-click corners, right-click to close, at least three corners). Survey lines that extend outside the polygon are clipped. The drawn line is not replaced, so **Remove Mask** shows the original lines again. **Clear Survey** clears the line, the offsets, and the mask. Leaving the Survey tab closes a draft that already has three corners
- When a line crosses the polygon more than once, the longest piece keeps the line number. Shorter pieces stay on the map in the same color and are written to the GeoJSON, shapefile, and GeoPackage under that same name. They are left out of the text files, the SIS ASCIIplan, the Hypack plan, and the info report
- The mask is stored as **`mask_latlon`** on the GeoJSON collection and in `{name}_params.json`, and as a polygon feature (`name` **mask**, `role` **mask**). Import restores it and clips the lines again. The original drawn line is **`centerline_latlon`**. Export also writes `{name}_mask.shp` when the shapefile type is on, and a GeoPackage layer named **mask**. The polygon is not written to the SIS ASCIIplan or the Hypack plan, and it is not described in **Show Survey Info** or `{name}_info.txt`
- Default **Export Name**: `Survey_YYYYMMDD_HHMMSS`. Import, export, and the post-import GMRT prompt use the shared **Import/Export** group

### Overview
- **Overview** tab: load finished test plans (**Load Test Plans** reads their info files for time) and add map points. **Load Test Plans** and **Add Point** share one row, and each takes half of it. The imagery map draws each plan, the steam between stops, and the points. Survey files are not rewritten
- While Overview is current, the profile and its options are hidden so the map fills the right side. The bathymetry and topography grids already loaded for survey planning stay on the map, and pan and zoom refresh them. **Home** fits every stop and transit. **Map Options** keeps the imagery, chart, shapefile, legend, and GeoTIFF controls
- Table columns: **#**, **Type**, **Name**, **Time**, **Extra**, **Speed**, **Total**, **Start**, **End**, **Note**. **Extra** (minutes at a stop), a transit **Speed**, **Start**, and **End** are editable. A point **Name** is editable in the table (a blank name becomes **Point**). Plan names stay as loaded
- **Start** at the top of the tab is the first activity. Editing a row **Start** keeps that activity’s length and shifts it and every later activity (the first row also moves the top Start). Editing an **End** changes that activity’s length and later activities follow. With Start off, typing a time turns the clock on and places the sequence so that boundary lands on the typed time
- Custom gaps and length changes are stored as minute offsets from the overview start (`lead_min`, `adjust_min`, and transit lead/duration pairs), so changing the beginning Start shifts every custom start and end by the same amount. A transit **End** edit holds until that row’s **Speed** is edited, which then uses distance and speed again
- **Up** / **Down** reorder stops. **Swap ends** flips a survey’s overview start and end. **Set start** / **Set end** pick a line end on the map; **Use plan ends** restores the file. **Add Point** / **Edit Point** take a name, coordinate (typed or clicked on the map), and time at the point
- **Import Overview** and **Export Overview** use the shared **Import/Export** group and the same **Export Types** dialog as the other tabs. The default name is `Overview_YYYYMMDD_HHMMSS`. An empty name at export time is filled with a fresh timestamp. Opening an overview sets the export name to that file’s stem. The last folder and name are remembered (`last_overview_dir`, `last_overview_name`). `{name}.json` is always written and records the loaded bathymetry and topography grids (`geotiff_path`, `topography_geotiff_path`). A grid in the overview folder is stored by filename; otherwise the full path is stored. Opening the overview loads those grids when the files are still there. `{name}_info.txt` (the schedule) is always written. Optional products follow **Export Types**: shapefile, GeoPackage, SIS ASCIIplan, GPX, text CSV (the activity table plus DDD/DMM/DMS coordinate files), text TXT, Hypack LNW, KML (survey lines, transits, and stops), map PNG high/low, and GeoTIFF Full or View. The profile PNG is not written

### Bathymetry and topography grids
- The **Bathymetry/Topography GeoTIFFs** panel holds **Load Bathymetry GeoTIFF**, **NaN Value**, **Zoom to Bathymetry GeoTIFF**, **Remove Bathymetry GeoTIFF**, **Download Online Bathymetry**, **Load Topography GeoTIFF**, and **Remove Topography GeoTIFF**
- **Load Topography GeoTIFF** adds a land underlay beneath the imagery basemap and the bathymetry. The same underlay is loaded automatically when **Download Online Bathymetry** or a post-import GMRT download splits the grid and writes a topography GeoTIFF. It uses the same four-direction hillshade as Shaded Relief, plus a gray overlay at half opacity stretched to the land elevations in the current map window (the stretch updates on pan and zoom). Bathymetry covers the land where the bathymetry grid has data; land shows through where bathymetry is empty. **Remove Topography GeoTIFF** is enabled only while a land grid is loaded and does not remove the bathymetry
- When a land file is loaded, survey GeoJSON and `*_params.json` store **`topography_geotiff_path`** the same way as **`geotiff_path`** (basename when the file is in the export folder). Import reloads it when the path still exists

### GeoTIFF Visualization
- **Map Display** (in **Map Options**): **Shaded Relief** (default), **Shaded Slope**, **Hillshade**, **Slope**, plus **EM712 Depth Modes**, **EM304 Depth Modes**, and **EM124 Depth Modes**
- **Shaded Relief**: Multidirectional hillshade underlay plus semi-transparent elevation color overlay (default colormap **rainbow**); uses the **dynamic vertical exaggeration** curve (`shaded_relief_dyn` column)
- **Kongsberg depth modes**: Choosing **EM712 Depth Modes**, **EM304 Depth Modes**, or **EM124 Depth Modes** keeps the Shaded Relief hillshade and colors bathymetry by that system’s depth modes (same mode name uses the same color on every system). Depths shallower than the first mode keep the normal elevation colors. The depth-mode color bar lists the shallowest mode at the top and the deepest at the bottom. The map hover tooltip adds **Depth Mode** while a depth-mode display is selected. Choosing any other Map Display entry turns the depth-mode colors off. Mode ranges (positive-down meters; a boundary belongs to the deeper mode):
  - **EM712**: Very Shallow 2–100, Shallow 100–200, Medium 200–300, Deep 300–500, Very Deep 500–1000, Extra Deep ≥1000
  - **EM304**: Shallow 10–250, Medium 250–750, Deep 750–1000, Deeper 1000–3300, Very Deep 3300–5000, Extra Deep 5000–7000, Extreme Deep ≥7000
  - **EM124**: Shallow 10–450, Medium 450–1000, Deep 1000–2600, Deeper 2600–9000, Very Deep ≥9000
- **Shaded Slope** / **Hillshade**: Same dynamic vertical exaggeration curve as Shaded Relief for hillshade rendering; Shaded Slope adds a slope-degree overlay
- **Color Map** (in **Map Options**, under **GeoTIFF Overlay Options**): Cycles the Shaded Relief elevation overlay colormap through rainbow, viridis, cividis, turbo, CnBu (inverted), Greys (inverted), ice / arctic / sapphire / torch (when the optional `colormaps` package is installed), RdYlBu (inverted), Spectral (inverted), hsv (inverted), jet, and winter; choice is saved between sessions and in survey `*_params.json`
- **Map Options** dialog (map icon):
  - **Vertical Exaggeration**: Opens the breakpoint table (**Shaded Relief** values; **Shaded Relief Dyn** auto-derived); **Reset to Defaults** restores built-in breakpoints; saved in config and `*_params.json`
  - **Dyn Res: ON/OFF**: Toggle dynamic resolution loading for performance
  - **Contours (m)** and interval
  - **Slopes**: Up to **three slope ranges**, each with min/max (degrees), color swatch, and a shared opacity slider (default 40%). Use **`-`** for min and/or max to leave a range undefined (it is not drawn); tooltip on the fields explains this. Defaults: Range 1 = 10–20° green; Ranges 2–3 = undefined with dodgerblue / orangered. Bands, colors, and opacity persist between sessions and in `*_params.json` (import overrides session values)
  - **Depths**: Turn on the **Depths** checkbox to shade up to **three depth ranges**, each with min/max (meters), color swatch, and a shared opacity slider (default 40%). Use **`-`** to leave a range undefined. Two positive values are read as depths (100 to 200 shades depths of 100–200 m). Defaults: all three ranges undefined, with salmon / mediumseagreen / slateblue. Ranges, colors, and opacity persist between sessions and in `*_params.json` (`depth_overlay_bands`, `depth_overlay_opacity`; import overrides session values)
- Hillshade rendering for better terrain visualization
- Support for various coordinate reference systems (CRS)
- Survey plan axis labels in degrees–decimal minutes (DDM)
- Contour interval and slope min/max entry updates are debounced while typing
- Survey legend is drawn above map overlays/layers
- EEZ overlay reloads on pan/zoom and supports paused-hover name lookup

### GeoJSON metadata (and sidecar JSON)
- **All survey `*_params.json` sidecars** (Calibration, Accuracy, Line, Backscatter, Performance, ADCP as applicable) may include **`vert_exag_table`**, **`shaded_relief_cmap`**, **`slope_overlay_bands`**, and **`slope_overlay_opacity`** so hillshade V.E., Shaded Relief colormap, and slope-overlay settings travel with the survey on export/import. When a topography GeoTIFF is loaded, they also include **`topography_geotiff_path`**.
- **Calibration**: GeoJSON holds line geometry and `line_num` / `line_name` only. The FeatureCollection **`properties`** may include **`geotiff_path`** so a saved raster can be reopened on import. **Survey speed**, **turn time (min)**, **lead-in (m)**, **heading line offset**, and **export name** live in **`{export_name}_params.json`** next to the GeoJSON (not in the `.geojson`). On import, that sidecar is optional; if it is absent, the app uses defaults and may repopulate the heading offset from the pitch line after load.
- **Accuracy**: GeoJSON exports include **`survey_speed`**; saved raster path is stored in **`{export_name}_params.json`** as **`geotiff_path`**. **`main_line_lead_in_m`** is the main-line lead-in (default 0). Exported main-line geometry starts at the lead-in point when that value is greater than 0.
- **Line** GeoJSON exports can include **`survey_speed`** and **`geotiff_path`** (collection and/or feature properties as applicable).
- **Backscatter** exports include line GeoJSON and optional normalization area polygon GeoJSON (`{name}_area.geojson`) plus `{name}_params.json` with backscatter planning and filter settings; import restores these when present.
- **Performance** GeoJSON uses feature properties such as **`line_num`** (1–4 for swath legs, 11–14 for BIST extensions where applicable) and may include speed-related keys; full test parameters are also in **`{name}_performance_params.json`** (including **`swell_direction_deg`**, restored on import when the sidecar is present).
- **Survey** GeoJSON and `{name}_params.json` store the original drawn line as **`centerline_latlon`**, the offset spacing, count, side, whether offsets were added, **`lead_in_m`**, and the chosen start (`start_edge`, `start_vertex`). A mask is **`mask_latlon`** plus a polygon feature with `role` **mask**. Import prefers `centerline_latlon` over the clipped line geometry, then applies the mask and the lead-in again. Exported line geometry starts at the lead-in point when **`lead_in_m`** is greater than 0.
- Whenever a saved **GeoTIFF** path is present in the imported files, SAT Planner tries to open it; if the file is missing, import continues with a warning.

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

## Project structure

The application is organized as a package plus a launcher:

- **`SAT_Planner_PyQt.py`** – Entry point; creates the main window and runs the app (`python SAT_Planner_PyQt.py`).
- **`sat_planner/`** – Core package:
  - **`constants.py`** – Version, config path, geospatial library availability, Shaded Relief colormap options, default slope-overlay bands.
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
    - **ConfigMixin** – Last-used directories (including the overview folder), config load/save, persisted **Export Types** and **overview export** options, **`vert_exag_table`**, **`shaded_relief_cmap`**, **`slope_overlay_bands`**, and **`slope_overlay_opacity`** (with migration from legacy `map_png` / `profiles_png` keys).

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

## Usage

### Basic Workflow

1. **Load bathymetry** (optional): Click **Load Bathymetry GeoTIFF**, or **Download Online Bathymetry** to fetch a grid (GEBCO, GMRT, NCEI, WGOM, etc.) and load it into the planner. Optionally click **Load Topography GeoTIFF** for a land underlay. Until bathymetry, topography, or a survey plan is loaded, the map and profile show a short *Load a Test Plan or Bathymetry to begin planning* message.
2. **GeoTIFF display** (optional): Open **Map Options** (map icon) for **Map Display** (Shaded Relief, Shaded Slope, Hillshade, Slope, or a Kongsberg depth-mode entry), **Color Map**, Vertical Exaggeration, Dyn Res, Contours, and Slopes. **Legend**, **Point Label**, and **Line Label** are in the same dialog, under **Add Shapefile**
3. **Map overlays / measure / picture** (optional): Use **Map Options** for Imagery Basemap, NOAA ENC, EEZs, and shapefiles; use the **Measurement** icon for distance/heading; use the **Camera** icon to save or copy the current map
4. **Select Planning Mode**: Choose Calibration, Accuracy, Line, Backscatter, Performance, ADCP, Survey, or Overview
5. **Configure Parameters**: Set survey parameters in the appropriate tab
6. **Generate/Plan** or **Import**: Create survey lines from parameters, draw interactively, or use the **Import** button at the top of the open tab. If the imported survey has no planning GeoTIFF, you will be prompted to download GMRT for the survey area.
7. **View Statistics / test info**: Open the tab’s survey-info dialog (Calibration, Accuracy, Performance, Line, Backscatter, ADCP, or Survey)
8. **Export**: Use the **Export** button at the top of the open tab; in **Select Export Directory**, use **Export Types** if you want to limit optional formats (shapefile, GeoPackage, text, Hypack, KML, GPX, PNG resolutions, etc.)

### Calibration Survey Planning

1. Load a GeoTIFF (recommended)
2. Click "Draw Pitch Line" and click start/end points on the map
3. Configure `Lead-In (m)` in Calibration Survey Info (default: `0`) and Turn Time (min) (default: `5`)
4. Click "Add Heading Lines" to generate heading calibration lines (warning shown if offset > 2x shallowest depth)
5. Click "Draw Roll Line" and click start/end points
6. Use "Show Calibration Test Info" to review comprehensive statistics including lead-adjusted timing
7. Export as needed (statistics file includes all details from dialog)

### Accuracy Survey Planning

1. Optionally load a GeoTIFF and pick a center point (view stays at current zoom)
2. Enter survey parameters:
   - Central Latitude/Longitude
   - Number of Lines
   - Line Length
   - Heading
   - Distance Between Lines
   - Main Line Lead-In (m) — default `0`
   - Survey Speed
   - Turn Time (min) - default: 5 minutes
3. The plan auto-regenerates as you change parameters
4. View comprehensive statistics with survey time, transit time, and turn time breakdowns
5. Export the plan

### Performance (Swath) Survey Planning

1. Load a GeoTIFF (needed for plotting and for depth at pick).
2. Open the **Performance** tab; set **Swell Direction** (default 0°) and other test parameters (speed, pings, BIST time, etc.).
3. Use **Pick Center from GeoTIFF** and click the map, or enter central latitude/longitude manually. With valid depth/speed/pings, the plan may **auto-plot**; otherwise click **Plot Performance Lines**.
4. Use **Show Performance Test Info** for a written pattern, distances, and times; use **Import Performance Plan** / **Export Performance Plan** to share plans in the same family of formats as Accuracy.

### Line Planning

1. Load a GeoTIFF (recommended)
2. Click "Start Drawing Line"
3. Left-click to add waypoints
4. Right-click to finish the line
5. Edit by clicking "Edit Line Planning" and dragging waypoints
6. View elevation profile and statistics
7. Export the line plan

### Backscatter Normalization Planning

1. (Optional) Load bathymetry GeoTIFF and then load a backscatter GeoTIFF.
2. Enable/adjust **Show Normalization Areas** criteria (slope band and optional depth/area/extent filters).
3. In **Backscatter Line Planning**, define the normalization centerline/area and line settings (lead-in, speed, swath angle, sound velocity).
4. Use **Show Area Stats** and **Survey Info** to review calculated metrics and waypoints (`BS1LI`, `BS1S`, `BS1E`, `BS1LO`).
5. Adjust **Box Width (m)** or use **Edit Area Width** / **Move Waypoints** as needed.
6. Use **Import Backscatter Line** / **Export Backscatter Line** to share geometry, settings, and reports (optional products follow **Export Types**).

### ADCP Calibration Planning

1. Load bathymetry (recommended).
2. Open the **ADCP** tab; set circle diameter, survey speed, turn time, and related parameters.
3. Pick **Circle 1 Center**, then follow the orange bold label: **Pick Circle 1 Start**, **Pick Circle 2 Center**, then **Pick Circle 2 Start**. Use **Zoom to ADCP Cal** and **Show ADCP Cal Info** as needed.
4. Use **Import ADCP Cal** / **Export ADCP Cal** to share geometry and `{name}_adcp_params.json` metadata.

### Survey Planning

1. Open the **Survey** tab and load bathymetry (recommended).
2. Click **Draw Line**. Left-click vertices and right-click to finish. Use **Move Vertices** or **Reverse Direction** until the line is where you want it.
3. Set **Spacing**, **Lines**, **Lead-In** (default `0`), and **Side**, then click **Add Offset Lines**.
4. Click **Select Beginning**, then click an end of an outside line. That point becomes L1P1, and the other lines are numbered in a sinuous order.
5. Optional: click **Draw Mask**, left-click the polygon corners, and right-click to close it. Lines outside the polygon are clipped. **Remove Mask** restores the original lines.
6. Use **Show Survey Info** for the full run, including line time, transit time, and every point. The tab’s **Survey Info** group shows depth and slope extremes across those lines.
7. Use **Import Survey** / **Export Survey**. The default name is `Survey_YYYYMMDD_HHMMSS`. A mask is stored in the GeoJSON and, when those types are on, in `{name}_mask.shp` and a GeoPackage layer named `mask`.

### Overview

1. Open the **Overview** tab. The map fills the right side.
2. **Load Test Plans** (info files supply the times) and **Add Point** for stops that are not a survey.
3. Order the rows with **Up** and **Down**. Turn on **Start** and set the first date and time, or type a **Start** or **End** in the table.
4. Use **Home** to fit the whole operation. Map Options still has the GeoTIFF controls, so the planning grid can be shown under the lines, and **Legend** draws the line key.
5. **Export Overview** uses the shared folder picker and **Export Types**. The default name is `Overview_YYYYMMDD_HHMMSS`. **Import Overview** reads the `{name}.json` from that save.

### Download Online Bathymetry

Click **Download Online Bathymetry** in the **Bathymetry/Topography GeoTIFFs** panel to open the interactive download dialog. Sources include:

- **GMRT Topo-Bathy** (default) and **GMRT Topo-Bathy (Observed Only)**
- **GEBCO 2026**
- **NCEI Multibeam Mosaic** (Raw and Proc)
- **WGOM-LI-SNE** (Hi Resolution and Regional)

In the dialog you can:

- Preview the selected source on the map (including optional GMRT hi-res mask)
- Set the area of interest (coordinates or map draw)
- Choose cell size / resolution where the source supports it (meter presets for GMRT and WGOM)
- Download a GeoTIFF; on success the grid is loaded into SAT Planner

GMRT and GEBCO sources support optional **Split Topo/Depths**. When the split writes a topography GeoTIFF, that file is loaded as the land underlay and the bathymetry file is loaded as the planning grid. Large GMRT requests may warn when estimated pixels exceed limits.

### Map Options and Measurement

Map controls sit as **Qt icons on the lower-left of the map** (not drawn into export PNGs):

1. **Map Options** (orange while the dialog is open, white when it is closed): Non-modal dialog with:
   - **Map Overlay Options**: **Imagery Basemap**, **NOAA ENC Charts** (+ opacity), **Show EEZs** (+ opacity), **Add/Remove Shapefile**, then **Legend**, **Point Label**, and **Line Label**
   - **GeoTIFF Overlay Options**: **Map Display**, **Color Map**, **Bathymetry**, **Topography**, **Colorbar**, **Vertical Exaggeration**, **Dyn Res**, **Contours (m)**, **High Res Display**, **Slopes** (three ranges + shared opacity), and **Depths** (three ranges + shared opacity)
   - Basemap, chart, and EEZ layers update as you pan and zoom

2. **Measurement Tool** (orange while active, white while idle): Click two points for distance and heading; orange thick `+` cursor while measuring. Click the icon again to deactivate (prompt on the bottom strip while active).

3. **Camera** (`camera_t.png`): Capture the current map, then choose **Save PNG** or **Copy to clipboard**. Closing the choice does neither.

4. **Home** (above the map **+** / **−** buttons): Fit the current survey, or the whole overview when that tab is open.

On a survey tab, **Legend**, **Point Label**, and **Line Label** are in **Map Overlay Options**, under **Add Shapefile**. On Overview, **Point Label** and **Line Label** are hidden and the GeoTIFF controls stay with the overlay options. Switching tabs while the dialog is open places it above the map button.

Bottom strip (under the profile): **Select Profile**, then **Show Slope Profile**, then the prompt, then **About This Program** at the right. **Select Profile** is shown on Calibration, Accuracy, and Survey.

## Configuration

The application saves configuration in:
- `~/.cal_ref_planner_config.json` (user preferences), including:
  - Last used directories
  - **`export_type_options`**: per-format export toggles (`esri_shapefile`, `gpkg`, `sis_asciiplan`, `gpx`, `text_csv`, `text_txt`, `hypack_lnw`, `kml`, `map_png_high`, `map_png_low`, `profiles_png_high`, `profiles_png_low`, `geotiff_full`, `geotiff_view`; most default **on**, including **`gpkg`** and **`kml`**; `geotiff_full` / `geotiff_view` default **off**; Full and View are mutually exclusive). Overview uses these same toggles
  - **`last_overview_dir`** / **`last_overview_name`**: last folder and name used for an overview
  - **`gmrt_import_options`**: post-import GMRT prompt settings (`download`, `cell_size_m` = 60|120|240|480|960 default **60**, `buffer_mode` = `degrees`|`percent` default **percent**, `buffer_deg` default **0.5**, `buffer_percent` default **20** applied to the visible map-frame extent, `split_topo_depths`)
  - **`vert_exag_table`**: Shaded Relief dynamic vertical exaggeration breakpoints (elevation range minima and **Shaded Relief** / **Shaded Relief Dyn** values); default breakpoints 0, 20, 50, 200, 1000 m
  - **`shaded_relief_cmap`**: Last selected Shaded Relief elevation overlay colormap (default **rainbow**)
  - **`slope_overlay_bands`**: Three slope-overlay ranges (min/max degrees or null, color hex)
  - **`slope_overlay_opacity`**: Slope overlay opacity percent (default **40**)
  - **`depth_overlay_bands`** / **`depth_overlay_opacity`**: The three **Depths** ranges (min/max meters or null, color hex) and their opacity percent (default **40**)
  - **`show_bathymetry`**: Planning bathymetry layer (default **on**). While it is off, the on-screen colorbar stays hidden
  - **`show_map_colorbar`** / **`show_map_legend`**: On-screen colorbar and legend (default **off** when the key is missing)
  - **`show_point_labels`**: Waypoint labels on the map (default **on**)
  - **`show_line_labels`**: Names drawn along survey lines (default **off**)
  - **`show_overview_activity_time`**: Time drawn in the middle of each overview activity (default **off**)
  - **`high_res_display`**: Sharper on-screen contour picture, about 2700 pixels (default **on**)
  - Other saved UI/planning preferences as applicable

Survey **`{name}_params.json`** sidecars (and tab-specific variants such as `{name}_performance_params.json`, `{name}_adcp_params.json`) also store **`vert_exag_table`**, **`shaded_relief_cmap`**, **`slope_overlay_bands`**, and **`slope_overlay_opacity`** when exported, and restore them on import when present (params values override the session config).

## Export Formats

### Always exported
Regardless of **Export Types** settings (Accuracy, Calibration, Performance, Line, Backscatter, ADCP, and Survey):
- **GeoJSON** (and backscatter `{name}_area.geojson` when a normalization polygon exists)
- **`{name}_params.json`** sidecars (tab-specific fields; Performance uses `{name}_performance_params.json`)
- **`*_info.txt`** statistics / survey-info reports

### Optional (controlled by Export Types)
In the **Select Export Directory** dialog, click **Export Types** to enable or disable:

| Toggle | Product |
|--------|---------|
| ESRI Shapefile | `.shp` (+ sidecars) |
| GeoPackage | `.gpkg` (default on) |
| SIS ASCIIplan | asciiplan file |
| GPX | `.gpx` (and per-test GPX where applicable) |
| Text (.csv) | DDD, DMM, DMS CSV |
| Text (.txt) | DDD, DMM, DMS TXT |
| Hypack (.lnw) | LNW (UTM zone from survey points) |
| KML | `{name}.kml`, listed under Hypack. One line placemark per survey line. Overview KML also includes transits and stops. Default on |
| Map PNG — high resolution | `{name}_map.png` at 300 dpi (11 × 8.5 in). Imagery and NOAA charts that are on in the map are drawn into this file |
| Map PNG — low resolution (email) | `{name}_map_low.png`, the same map page at 100 dpi |
| Profiles PNG — high resolution | Profile PNG(s) at 300 dpi (naming varies by tab, e.g. `{name}_profile.png`, `{name}_profiles.png`, `{name}_pitch_profile.png`, crossline/main-line profiles on Accuracy) |
| Profiles PNG — low resolution (email) | Matching `*_low.png` copies |
| GeoTIFF (Full) | Copy of the loaded planning GeoTIFF (`{name}_{cell}m_Full[_SOURCE].tif`); either/or with View; default off |
| GeoTIFF (View) | Crop of the loaded GeoTIFF to the current map view plus a 10% wider/taller buffer, clipped to the source grid (`{name}_{cell}m_View[_SOURCE].tif`); either/or with Full; default off |

Backscatter **map** PNG toggles also control `{name}_backscatter_stats.png` (+ optional `*_backscatter_stats_low.png`). Legacy configs that only stored `map_png` / `profiles_png` are migrated to set both high and low to the former value.

When **GeoTIFF (Full)** or **GeoTIFF (View)** writes a file, `geotiff_path` in `*_params.json` (and GeoJSON collection properties where present) points at that exported file; otherwise it points at the loaded planning GeoTIFF, or `null` if none is in use. If the GeoTIFF is in the same directory as the export package, `geotiff_path` is stored as a **relative filename** (basename only) so the folder can be moved as a unit; otherwise an absolute path is stored. On import, relative paths resolve against the survey/`*_params.json` directory; absolute paths that no longer exist also fall back to the same-directory basename. `cell` is the larger of X/Y pixel size as integer meters. Optional `_SOURCE` is `_GMRT`, `_GEBCO`, `_NCEI`, or `_CCOM` when the grid came from **Download Online Bathymetry** / post-import GMRT; omitted for **Load Bathymetry GeoTIFF** and other unknown origins. A loaded land grid is recorded the same way as **`topography_geotiff_path`** (the land file itself is not copied).

### Other export notes
- **Export Name preservation**: Auto-suggested names update only when the field is blank or still matches a known auto pattern (e.g. `acc_depth…`, `perf_swell…`, `cal_depth…`, `ADCP_Cal_Circle…`, `BS_YYYYMMDD_…`). User-edited custom names are not reset on Enter/blur or when related plan parameters regenerate.
- **CSV (DDD/DMM/DMS)**: Row format: line number, line name, point label, lat, lon (decimal degrees in file; DMM/DMS writers convert as needed)
- **Calibration `{name}_params.json`**: **`survey_speed`**, **`turn_time`**, **`lead_in_m`**, **`line_offset`**, **`export_name`**, plus optional **`vert_exag_table`**, **`shaded_relief_cmap`**, **`slope_overlay_bands`**, **`slope_overlay_opacity`**
- **Accuracy `{name}_params.json`**: Includes **`geotiff_path`**, survey parameters, and optional viz keys above
- **Backscatter `{name}_params.json`**: Centerline, half-width, lead-in, line settings, filter/overlay settings, related paths, and optional viz keys above
- **Survey mask**: With a mask polygon, the shapefile toggle also writes `{name}_mask.shp`, and the survey GeoPackage includes a layer named `mask`. The polygon is left out of the SIS ASCIIplan and the Hypack file
- **Map PNG**: The high-resolution file is the planning figure at 300 dpi and includes imagery and NOAA charts when those layers are on. The low-resolution map file is that same page at 100 dpi. Profile `*_low.png` files are still resized so the longest side is at most 1280 px

## Navigation

### Mouse Controls (no toolbar)
- **Left Click**: Add waypoint (in drawing mode); pick points in calibration/accuracy/line modes
- **Right Click**: Finish drawing line
- **Drag**: Pan the map
- **Scroll Wheel**: Zoom in/out
- **Profile pointer**: While the pointer is on the profile, a marker follows that distance along the line on the map and on the elevation and slope curves. The map tooltip shows lat, lon, elevation, and slope. The marker and tooltip clear when the pointer leaves the profile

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
- Consider using smaller tiles or downsampled data
- Close other applications to free up memory

## Version History

- **v2026.53**: Settings in `~/.cal_ref_planner_config.json` are saved safely. A crash during a save can no longer leave a half-written file. A settings file that cannot be read is renamed to `.corrupt-<date-time>` and the planner starts with fresh settings, instead of silently never saving again. **NOAA ENC Charts** tiles that fail to download are no longer kept, so a brief network problem no longer leaves a chart tile blank; the tile is downloaded again the next time the map asks for it. The unused legacy **Download GMRT Grid** dialog (`sat_planner/gmrt_dialog/`) is removed; GMRT downloads use **Download Online Bathymetry**. New `environment.yml` lists the conda-forge packages needed to run and build the planner (`conda env create -f environment.yml`).
- **v2026.52**: **Import/Export** sits at the top of the open tab and moves with the tab. Button labels are **Calibration Plan**, **Accuracy Plan**, **Line Plan**, **Backscatter Line**, **Performance Plan**, **ADCP Cal**, **Survey**, and **Overview**. The Test Planning frame is removed, so the tab rows sit directly under the GeoTIFF panel; the selected tab name is orange with an orange bar. Accuracy **Main Line Lead-In (m)** defaults to 0 (`main_line_lead_in_m`); the extra segment is dashed blue (`L1LI`, …) and is included in time and export. Accuracy main lines are solid blue and the crossline is solid navy. Survey **Lead-In** defaults to 0 (`lead_in_m`); the extra segment is dashed in the line color (`L1LI`, …), is clipped by a mask, and is included in time and export. Port and starboard survey lines are solid, and the legend lists **Port** once and **Starboard** once. Opening Survey no longer changes the map zoom.
- **v2026.50**: **Overview** tab for ordering finished test plans and points, with transits, an editable activity table (extra time, transit speed, point name, start and end clocks), and a schedule. Clocks are saved as minute offsets from the overview start. **Import Overview** / **Export Overview** use the shared Import/Export group and **Export Types**; the default name is `Overview_YYYYMMDD_HHMMSS`. `{name}.json` and `{name}_info.txt` are always written. The overview map fills the right side and draws the planning bathymetry and topography under the operation; pan and zoom refresh that grid, and Map Options keeps the GeoTIFF controls. **Home** sits above the zoom buttons and fits the current survey or the overview. Map Options puts **Legend**, **Point Label**, and **Line Label** under Add Shapefile; on Overview the point and line labels are hidden. Switching tabs while the dialog is open places it again. Survey **GeoPackage** export defaults on. New line plans write **Total Time**; older **Estimated Time** files still load. **Survey** tab draws a line, adds port and starboard offsets, numbers lines from a clicked start (L1P1, …), and can clip that pattern with **Draw Mask** / **Remove Mask**. The original line and `mask_latlon` are stored in the GeoJSON; export adds `{name}_mask.shp` and a GeoPackage `mask` layer. **KML** is an Export Types option under Hypack and defaults on. Map PNG export draws the on-screen imagery and NOAA charts; the low-resolution map PNG is the same page at 100 dpi. **Select Profile**, **Show Slope Profile**, and **About This Program** share one line. The main-window activity log is removed.
- **v2026.46**: The main map is a local **MapLibre** view (drag to pan, scroll to zoom). Bathymetry, contours, and slope bands are one image from Python; survey lines stay vectors. **Map Options**, **Measurement**, and **Camera** icons sit at the lower left (orange when active, white when idle). The camera saves a PNG or copies the picture. **Select Profile** is under the profile on the left. Moving across the profile tracks that distance on the map and on the elevation and slope curves, and fills the map tooltip. Line-survey segments can be labeled **LS1**, **LS2**, …. **High Res Display**, **Point Label**, and **Line Label** are in Map Options and are remembered. The one-file Windows exe starts Qt WebEngine from `pyi_rth_geospatial_dll.py` so the window opens.
- **v2026.45**: **Bathymetry/Topography GeoTIFFs** panel (**Load / Zoom to / Remove Bathymetry GeoTIFF**, **Load Topography GeoTIFF**, **Remove Topography GeoTIFF**). Land is a gray hillshade underlay under imagery and bathymetry; its path is stored as **`topography_geotiff_path`** and reloaded on import. **Map Display** (in Map Options) adds **EM712 / EM304 / EM124 Depth Modes** (hillshade plus named mode colors; color bar runs shallow-to-deep from top to bottom; hover shows **Depth Mode**). When a test plan is complete, the **Export** label and that tab’s **Show … Info** label turn orange and bold. ADCP pick buttons highlight the next step’s label (Circle 1 Start, Circle 2 Center, Circle 2 Start) in orange bold text.
- **v2026.43**: Portable `geotiff_path` in survey packages. When an exported GeoTIFF (or other planning raster) lives in the same directory as `*_params.json` / GeoJSON, the path is stored as a relative filename so the package can be moved; import resolves relative paths (and missing absolute paths) against the survey directory. Same treatment for `backscatter_geotiff_path` when applicable. Post-import GMRT prompt **Cell Size (m)** pulldown (60/120/240/480/960, default **60**) matching Download Bathymetry presets; selection persists in `gmrt_import_options`.
- **v2026.39**: **Shared Import/Export** group above the tab notebook (import/export labels and Export Name follow the active tab). **Download Online Bathymetry** replaces the GeoTIFF **Download Data** source dropdown (GEBCO, GMRT, NCEI, WGOM interactive dialog with map preview). **GMRT on import** runs **after** survey file selection and prompts only when no planning GeoTIFF is available (missing path or absent metadata). Map and profile **startup placeholders** (*Load a Test Plan or Bathymetry to begin planning*). Added `import_survey_dialog.py`, `bathymetry_download/` package, and ADCP tab documentation in README.
- **v2026.37**: Map chrome declutter. **Map Options** icon (lower-left of map) opens a non-modal dialog for basemap/ENC/EEZ/shapefile, **Vertical Exaggeration**, **Dyn Res**, Contours, and **Slopes** (three ranges with colors, shared opacity, `-` = undefined/off). **Measurement Tool** is a map icon with orange thick `+` cursor and bottom-strip deactivate prompt. Bathymetry panel keeps **Map Display** and **Color Map** (extra ice/arctic/sapphire/torch when `colormaps` is installed; RdYlBu inverted). **Export Types** moved into the **Select Export Directory** dialog. Slope overlay bands/opacity and colormap persist in config and `*_params.json`.
- **v2026.36**: Export Name fields no longer snap back to the default suggested basename after editing. **Accuracy** and **Performance** no longer regenerate the name on Enter/blur; **Calibration**, **ADCP**, and **Backscatter** keep custom names when pitch/offset, diameter, or geometry updates would previously overwrite them. Blank names and names that still match the auto-generated pattern continue to refresh as parameters change.
- **v2026.35**: GeoTIFF display and visualization controls. **Shaded Relief** is now the single elevation-overlay mode (former **Shaded Relief Dyn** behavior): dynamic V.E. curve with multidirectional hillshade and semi-transparent elevation colors. Display dropdown: Shaded Relief, Shaded Slope, Hillshade, Slope. New **V.E.** button opens an editable breakpoint table (elevation range minima and Shaded Relief values; Shaded Relief Dyn auto-derived); defaults and user edits persist in `~/.cal_ref_planner_config.json` and survey `*_params.json`. New **CMap** button cycles Shaded Relief elevation colormaps (rainbow default; viridis, cividis, turbo, inverted CnBu/Greys/Spectral/hsv, RdYlBu, jet, winter); colormap persists between sessions and in params sidecars. **Hillshade** and **Shaded Slope** hillshade layers use the same dynamic V.E. curve as Shaded Relief. **Dynamic Resolution** button label shortened to **Dyn Res:** ON/OFF; **V.E.** button uses compact fixed width.
- **v2026.31**: Calibration tab layout cleanup and post-import zoom fix. The pitch-line, heading-line, and roll-line controls in the Calibration parameter panel are now paired on three compact rows: **Draw Pitch Line** + **Edit Pitch Line** share a row at 50/50 width, **Add Heading Lines** + **Line Offset (m)** share the next row at 50/50, and **Draw Roll Line** + **Edit Roll Line** share the row below at 50/50. The `Heading Line Offset (m)` label was shortened to **`Line Offset (m)`** to match the more compact column. Button text in active modes was simplified: `Draw a Pitch Line` -> `Draw Pitch Line`, `Draw a Roll Line` -> `Draw Roll Line`, `Drawing Pitch Line: Click Start Point` -> `Left Click Pitch Start Point`, `Drawing Pitch Line: Click End Point` -> `Click Pitch End Point`, `Drawing Roll Line: Click Start Point` -> `Click Roll Line Start Point`, `Drawing Roll Line: Click End Point` -> `Click Roll Line End Point`, and the in-edit labels `Click to Stop Editing Pitch Line` / `Click to Stop Editing Roll Line` were both shortened to `Click to Stop Editing`. The Draw Pitch Line, Draw Roll Line, Edit Pitch Line, and Edit Roll Line buttons now share a single visual convention while their mode is active: orange + bold text (`rgb(255, 165, 0)`, `font-weight: bold`), reverting to the default stylesheet when the action completes or is cancelled. While Edit mode is active for either pitch or roll, the other "next logical action" buttons (e.g. Add Heading Lines / Draw Roll Line) have their orange + bold highlighting snapshotted and reset to neutral; on exit those snapshots are restored so the highlighting comes back exactly as it was. The post-import GMRT zoom now lands on the bounds of the imported plan instead of the bounds of the downloaded GMRT grid: `_load_geotiff_from_path` accepts `auto_zoom_to_geotiff=False`, the GMRT post-download callback uses it, and a new `_zoom_to_tab_plan(tab_index=...)` dispatcher routes to the per-tab zoom helper (Calibration -> `_zoom_to_any_lines`, Accuracy -> `_zoom_to_plan`, Line -> `_zoom_to_line`, Backscatter -> a new `_zoom_to_backscatter_line_or_area`, Performance -> `_zoom_to_performance_lines`). The tab that started the import is recorded when the download begins, so the right zoom still fires even if the user switches tabs while the download is running.
- **v2026.30**: GMRT-download UX and Calibration-import polish. When **Download GMRT** is enabled and an import-survey button kicks off a download, the per-tab import button now repaints in orange and changes its label to **"Downloading GMRT - Click to Cancel"** for the duration of the transfer; the button stays enabled, so a second click cancels the in-flight worker, deletes any partial GeoTIFF, and restores the button to its normal state. The same cancel/restore path runs on transport failures, with the user notified via popup. Calibration import now also sources the **Heading Line Offset** from the imported geometry: if the imported file contains a pitch line plus heading line(s) and no `line_offset` is supplied in a `*_params.json` sidecar, SAT Planner computes the perpendicular distance from the pitch line to the heading-line midpoints (via `pyproj.Geod`) and uses that value, "locking" the offset entry so a subsequent GeoTIFF or GMRT load does not overwrite it with the depth-driven recommendation. The export-name composer reads the locked value, so the suggested name becomes `Calibration_<actual_offset>m_<heading>deg` instead of `Calibration_0m_<heading>deg`. The lock releases automatically as soon as the user picks a new pitch line, edits an existing pitch line, or starts a fresh calibration, at which point the field returns to depth-based recommendation behavior; the Pitch Line Info depth labels are still refreshed from the GeoTIFF either way.
- **v2026.29**: Added **Shapefile (`.shp`) and GeoPackage (`.gpkg`)** as importable survey-plan formats on every tab (Calibration, Accuracy, Line, Backscatter, Performance). Calibration and Performance imports still require exactly 4 LineString features and route them through the existing line-assignment dialogs; Accuracy treats every LineString as an unassigned line and uses the existing Accuracy assignment dialog (crossline vs Accuracy Line *n*); Line Planning uses the first LineString as a polyline; Backscatter takes the first LineString or, if none is present, the outer ring of the first Polygon/MultiPolygon. Features are read through `fiona` and reprojected from the source CRS (`.prj`) to WGS84; a missing-sidecar shapefile (no `.shx`/`.dbf`) produces a clear error before opening. Sidecar `*_params.json` next to the imported file is still honored for parameter restore. Also added **GeoPackage (`.gpkg`)** as a new toggle in the **Export Type Options** dialog (off by default). When enabled, every export path that already writes an ESRI Shapefile (`*.shp`) also writes a `*.gpkg` companion using the same features, schema, and `EPSG:4326` CRS; the Backscatter normalization area polygon, when present, is written as `*_area.gpkg` alongside `*_area.shp`. Either format can be toggled on independently — turning the Shapefile option off and the GeoPackage option on yields a GeoPackage-only export.
- **v2026.28**: Added **Split Topo/Depths** checkbox next to **Download GMRT** + buffer on every tab (Calibration, Accuracy, Line, Backscatter, Performance), default on, greyed out when Download GMRT is unchecked. When on, the per-tab GMRT auto-download on import splits the GeoTIFF at 0 m into `<name>_topo.tif` (values >= 0) and `<name>_bathy.tif` (values < 0); SAT Planner loads only the bathymetry file and the combined file is removed. If the downloaded extent contains no bathymetry the user is warned and the downloaded GeoTIFF(s) are deleted. Splitter extracted to `sat_planner/gmrt_split.py` (shared with the standalone Download GMRT Grid dialog). LNW import now auto-detects the UTM zone from the filename (`*_UTM<zone><N|S>*` pattern); the UTM Zone dialog still appears pre-filled so users can confirm or override. The shared LNW parser no longer emits a calibration-specific "Expected 4 lines" warning when called from the Accuracy / Line / Backscatter / Performance imports; the 4-line check now lives in the calibration import path only. After importing a survey plan, the map auto-zooms to the bounds of the imported plan (Accuracy, Line, Performance; Calibration and Backscatter were already doing this). Accuracy default export basename changed from `Accuracy_<dist_between_lines>m_<heading>deg` to `Accuracy_<center_depth>m_<heading>deg`, where the depth is taken from **Pick Center from GeoTIFF** or from `central_point_depth_m` in an imported `*_params.json` (falls back to 0 m when unavailable).
- **v2026.27**: **Export Types** PNG options split into map/profile **high** and **low (email)** toggles (all default on). Exported PNGs write `*_low.png` companions (1280 px max dimension; Pillow preferred). **Calibration lead-in (m)** end-to-end (UI, map dashed segments, waypoints, timing, `{name}_params.json`, import/export). **Backscatter** UI: **Move Waypoints**, **Box Width (m)**, **Line/Area Info** layout, normalization area width in Survey Info / `*_info.txt`; backscatter export respects Export Types.
- **v2026.23**: Added persistent **Export Types** controls and applied format gating across Accuracy, Calibration, Performance, and Line exports. `Add Shapefile` now toggles to `Remove Shapefile` after load. Accuracy `*_info.txt` now reuses Accuracy Survey Info content (with export-specific degree-symbol cleanup). Performance tab UI updates: new **Performance Plot Control** groupbox, consolidated **Total Test Time** display (`min` + `hr`), and consolidated **Line Length** display (`m`, `km`, `nm`). Line export now writes `*_params.json` (line survey speed, GeoTIFF path, visualization shapefile paths).
- **v2026.22**: Accuracy Survey Info now shows **Survey Plan** and **Export Date** at the top and reports crossline full-profile extrema (minimum/maximum depth and slope). Accuracy export/import stores GeoTIFF path in **`{name}_params.json`** (not Accuracy GeoJSON) and restores it from sidecar metadata on import (with GeoJSON fallback for older files). Performance export default basename now uses **swell direction** (`Performance_<swell_direction>deg_<speed>_kts`). Performance `*_info.txt` now mirrors **Show Performance Test Info** content and includes **Performance Survey** + **Export Date** headers.
- **v2026.20**: README: document **calibration** export/import split—**`{name}_params.json`** holds survey speed, turn time, heading line offset, and export name; **calibration GeoJSON** is geometry plus line labels (and optional **`geotiff_path`** on the FeatureCollection). Clarified GeoJSON metadata behavior for Accuracy, Line, and Performance.
- **v2026.15**: **Performance (swath) survey planning** tab: four headings relative to swell, swath lines plus optional **RX noise BIST** extensions; **Plot Performance Lines**, zoom/remove, **Show Performance Test Info**; debounced **auto-plot** after parameter edits and after performance pick-center; profile for **line 1 + BIST** with map-matched colors; **Performance Import/Export** (same export family as Accuracy, assignment dialog on ambiguous import, optional GMRT on import); default swell direction **0°**; accuracy vs performance **central point** markers fixed so accuracy center shows only when an accuracy plan is present; UI labels (**Plot Performance Lines**, button layout). Added `performance_import_dialog.py` and **PerformanceMixin**; README updated for Performance workflow.
- **v2026.14**: Added GeoTIFF Controls **Download Data** source dropdown (`Select Source`, `GMRT`) that opens the source flow immediately and keeps selection after successful download. Added GMRT dialog download progress bar (`x of y` for tiled downloads, indeterminate for single download). Added EEZ pan/zoom-driven refresh, paused-hover EEZ `GEONAME` tooltip lookups (including without a loaded GeoTIFF), and default EEZ opacity 80%. Improved large-area/world-scale alignment for EEZ and Imagery Basemap overlays. Updated GMRT dialog so **Split Grid Into Bathymetry and Topography** is enabled by default. Fixed line-plan zoom GeoTIFF coverage refresh, line-plan profile refresh after import, and calibration Pitch Line Info refresh after survey import.
- **v2026.11**: UI and workflow updates. Accuracy tab naming in UI/docs (formerly Reference). Import/Export button labels updated (Import/Export Accuracy Survey, Import/Export Calibration Survey, Import/Export Line Survey) and reordered on tabs. "Download GMRT" defaults to unchecked and placement updated in import/export groups. Activity Log changed to collapsible side panel. GeoJSON export/import now includes `survey_speed` and saved `geotiff_path` for Calibration/Accuracy/Line; missing GeoTIFF path does not block import (warning + continue). Contour interval and slope min/max redraws are debounced while typing. Survey legend now draws above all overlays.
- **v2026.10**: Shared export utilities (`sat_planner/export_utils.py`): DDD/DMM/DMS CSV and TXT, SIS asciiplan, Hypack LNW; UTM zone from points. Calibration/Reference/Line planning use these writers. Calibration: **Reverse Line Direction** (Pitch/Roll/Heading1/Heading2); **import suggestion** from metadata (PLS/PLE, RLS/RLE, H1S/H1E, H2S/H2E) or geometry (Pitch = middle parallel, Roll = fourth line, Heading1/2 = outer two). Reference: **import suggestion** (crossline + reference lines). Line planning: **Reverse Line Direction**. Survey info dialogs: **Calibration Survey Info**, **Reference Survey Info**, **Survey Info** (Line); *_info.txt waypoints as **Calibration Waypoints (DMM/DDD)**, **Reference Waypoints (DMM/DDD)**, **Line Plan Waypoints (DMM/DDD)**. Exe build uses version from `sat_planner/constants.py`; output `dist/SAT_Planner_v2026.10.exe`.
- **v2026.09** (or later): Integrated GMRT Download dialog: "Download GMRT GeoTIFF" button opens a separate "Download GMRT Grid" window. Dialog is GeoTIFF-only (no output format selector); cell resolution 100/200/400 m or Custom (default 50 m), default preset 100 m. Large-area warning when estimated pixels > 16,000,000 (orange). When split (topo/bathy) is used, SAT Planner loads the bathy grid. "Close GMRT Downloader" button at bottom of dialog. Activity Log width 320 px.
- **v2026.08**: Dark theme for Qt GUI (Fusion + dark palette). Activity Log moved to right side below map (380 px wide). GMRT download option on Calibration, Reference, and Line import (checkbox + buffer). Line plan import from DDD/DMS/DMM/LNW/CSV/GeoJSON. Navigation toolbar removed; zoom (scroll) and pan (middle mouse) only. Survey parsers and GMRT download in dedicated mixins.
- **v2026.04**: Updated hover text to display coordinates in degrees and decimal minutes (DDM) format instead of decimal degrees. Changed default window height to 1110 pixels.
- **v2026.02**: Added Turn Time parameter to Calibration and Reference Info tabs. Enhanced statistics displays with Total Survey Time and Total Transit Time breakdowns. Fixed autozoom issue when picking center from GeoTIFF. Added validation warning when heading line offset exceeds 2x shallowest depth. Updated export functions to include comprehensive statistics matching dialog displays.
- **v2026.01**: Refactored into `sat_planner` package with mixins (Basemap, GeoTIFF, Plotting, Reference, Calibration, Line Planning, Profiles, Map Interaction, Export/Import, Config). Survey plan axes show DDM (degrees–decimal minutes) tick labels. Moved basemap/NOAA and geotiff/plotting helpers into mixins.
- **v2025.11**: Fixed Dynamic Resolution for toolbar zoom/pan operations, updated About this Program dialog
- **v2025.10**: Added Imagery Basemap and NOAA ENC Charts overlays with opacity controls, navigation toolbar at bottom of map, fixed Dynamic Resolution for toolbar zoom/pan, improved map visualization
- **v2025.09**: Made profile colors coordinate with survey plot
- **v2025.08**: Added About button to profile plot
- **v2025.07**: Added ability to plan all tests simultaneously, fixed profile plot updates
- **v2025.06**: Fixed labeling of waypoints in line planning tab, fixed preservation of lines when changing tabs
- **v2025.05**: Added ability to plan all tests simultaneously, fixed profile plot updates, improved dynamic resolution
- **v2025.04**: Converted to PyQt6
- **v2025.03**: Added line planning, import/export of lines
- **v2025.02**: Added metadata file saving/loading, contour interval synchronization
- **v2025.01**: Initial release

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

