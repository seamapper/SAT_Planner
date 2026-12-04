"""Hillshade worked out from the real cell size of a lat/lon grid."""
import numpy as np

METERS_PER_DEGREE = 111320.0

# Four lights spread around the chosen azimuth, the middle two weighted most,
# so slopes facing the light are bright and slopes facing away are dark.
LIGHT_AZIMUTH = 315.0
LIGHT_SPREAD = (-67.5, -22.5, 22.5, 67.5)
LIGHT_WEIGHTS = (1.0, 2.0, 2.0, 1.0)
LIGHT_ALTITUDE = 45.0

# True vertical exaggeration: the cells are measured in metres, so this means
# the same at every zoom.
TRUE_VERT_EXAG = 3.0

# USGS multidirectional (Mark, 1992; the same as GDAL and QGIS): lights at
# 225, 270, 315 and 360 degrees with the default azimuth of 315, each weighted
# per cell by how closely it lines up with the slope direction. Checked against
# gdaldem -multidirectional.
USGS_SPREAD = (-90.0, -45.0, 0.0, 45.0)

# Hillshade methods offered in Map Options: saved value, label.
HILLSHADE_METHODS = (
    ("weighted", "Weighted (true scale)"),
    ("usgs", "Multidirectional (USGS/GDAL)"),
    ("classic", "Classic"),
)
DEFAULT_HILLSHADE_METHOD = "weighted"

# Limits for the Map Options controls.
VERT_EXAG_RANGE = (0.1, 50.0)
ALTITUDE_RANGE = (5.0, 85.0)


def cell_size_m(shape, extent):
    """East-west size of each row's cells and the north-south size, in metres.

    extent is (west, east, south, north) in degrees, row 0 at the north edge.
    """
    rows, cols = shape
    west, east, south, north = (float(v) for v in extent)
    dlon = abs(east - west) / max(cols, 1)
    dlat = abs(north - south) / max(rows, 1)
    top = max(north, south)
    row_lat = top - (np.arange(rows) + 0.5) * dlat
    dx = dlon * METERS_PER_DEGREE * np.cos(np.radians(row_lat))
    dx = np.maximum(dx, 1e-6)
    dy = max(dlat * METERS_PER_DEGREE, 1e-6)
    return dx, dy


def true_scale_hillshade(data, extent, vert_exag=TRUE_VERT_EXAG,
                         azimuth=LIGHT_AZIMUTH, altitude=LIGHT_ALTITUDE,
                         spread=LIGHT_SPREAD, weights=LIGHT_WEIGHTS,
                         method="weighted"):
    """Multidirectional hillshade, 0 (dark) to 1 (lit).

    azimuth is where the light comes from, in degrees clockwise from north;
    altitude is its height above the horizon in degrees.

    method "weighted" spreads four lights around the azimuth with fixed
    weights. method "usgs" is the USGS multidirectional hillshade (Mark, 1992,
    as in GDAL): lights at azimuth -90, -45, 0 and +45 degrees, each weighted
    per cell by cos^2(aspect - light azimuth), so the lights in line with the
    slope count most; at the default azimuth of 315 these are GDAL's 225,
    270, 315 and 360.

    The slope is worked out once, then each light is applied to it. The
    result is not stretched per view, so the same ground looks the same at
    every zoom.
    """
    z = np.asarray(data, dtype=float)
    if z.ndim != 2 or min(z.shape) < 2:
        return np.full(z.shape, np.sin(np.radians(altitude)))
    dx, dy = cell_size_m(z.shape, extent)
    d_row, d_col = np.gradient(z)
    # Rows run north to south, so a step down the rows is a step south.
    dz_east = d_col / dx[:, None] * vert_exag
    dz_north = -d_row / dy * vert_exag
    norm = np.sqrt(dz_east * dz_east + dz_north * dz_north + 1.0)
    alt = np.radians(altitude)
    if method == "usgs":
        spread = USGS_SPREAD
        # Downhill direction, clockwise from north. cos^2 is the same for the
        # uphill direction, so either way round gives the same weights.
        aspect = np.arctan2(-dz_east, -dz_north)
        flat = (dz_east == 0) & (dz_north == 0)
    shade = np.zeros_like(z)
    total = float(sum(weights))
    for offset, weight in zip(spread, weights):
        az = np.radians(azimuth + offset)
        lx = np.sin(az) * np.cos(alt)
        ly = np.cos(az) * np.cos(alt)
        lz = np.sin(alt)
        lit = np.clip((-dz_east * lx - dz_north * ly + lz) / norm, 0.0, 1.0)
        if method == "usgs":
            # The four weights add up to 2, hence the half.
            shade += 0.5 * np.cos(aspect - az) ** 2 * lit
        else:
            shade += (weight / total) * lit
    if method == "usgs":
        shade[flat] = np.sin(alt)
    return shade
