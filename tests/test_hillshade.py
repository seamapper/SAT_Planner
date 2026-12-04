"""True-scale hillshade, the hillshade method choice and the hillshade cache."""
import numpy as np

from sat_planner.mixins.plotting_mixin import PlottingMixin
from sat_planner.shading import cell_size_m, true_scale_hillshade, LIGHT_ALTITUDE


def ridge(rows, cols, extent, height=50.0):
    """North-south ridge: the west face looks west, the east face looks east."""
    west, east, _, _ = extent
    lon = np.linspace(west, east, cols)
    centre = (west + east) / 2
    half = (east - west) / 2
    profile = height * (1.0 - np.abs(lon - centre) / half)
    return np.tile(profile - 100.0, (rows, 1))


EXTENT = (-70.0, -69.99, 43.0, 43.01)  # about 810 m by 1110 m


class Host(PlottingMixin):
    def __init__(self, classic=False, method="weighted"):
        self.hillshade_method = "classic" if classic else method


def test_cell_size_follows_latitude():
    dx, dy = cell_size_m((10, 10), (-70.0, -69.0, 59.0, 61.0))
    assert np.isclose(dy, 0.2 * 111320.0)
    assert dx[0] < dx[-1]  # the north row is narrower
    assert np.isclose(dx[5], 0.1 * 111320.0 * np.cos(np.radians(59.9)), rtol=1e-3)


def test_faces_toward_the_light_are_brighter():
    z = ridge(40, 41, EXTENT)
    shade = true_scale_hillshade(z, EXTENT)
    west_face = shade[20, 5:15].mean()
    east_face = shade[20, 26:36].mean()
    assert west_face > east_face + 0.05


def test_flat_ground_is_the_same_grey_at_any_size():
    flat = np.full((30, 30), -50.0)
    shade = true_scale_hillshade(flat, EXTENT)
    assert np.allclose(shade, np.sin(np.radians(LIGHT_ALTITUDE)))


def test_shading_matches_at_two_resolutions():
    coarse = true_scale_hillshade(ridge(41, 41, EXTENT), EXTENT)
    fine = true_scale_hillshade(ridge(161, 161, EXTENT), EXTENT)
    # Same ground, same place on each face: same brightness.
    assert np.isclose(coarse[20, 10], fine[80, 40], atol=0.01)
    assert np.isclose(coarse[20, 30], fine[80, 120], atol=0.01)


def test_classic_switch_uses_original_method():
    z = ridge(20, 21, EXTENT)
    new = Host()._multidirectional_hillshade(z, 1.0, extent=EXTENT)
    classic = Host(classic=True)._multidirectional_hillshade(z, 1.0, extent=EXTENT)
    no_extent = Host()._multidirectional_hillshade(z, 1.0)
    np.testing.assert_allclose(new, true_scale_hillshade(z, EXTENT))
    np.testing.assert_allclose(classic, no_extent)
    assert not np.allclose(new, classic)


def test_switching_method_does_not_reuse_the_other_result():
    host = Host()
    z = ridge(20, 21, EXTENT)
    new = host._multidirectional_hillshade(z, 1.0, extent=EXTENT)
    host.hillshade_method = "classic"
    classic = host._multidirectional_hillshade(z, 1.0, extent=EXTENT)
    assert not np.allclose(new, classic)


def test_cache_reuses_result_for_the_same_grid():
    host = Host()
    z = ridge(20, 21, EXTENT)
    first = host._multidirectional_hillshade(z, 1.0, extent=EXTENT)
    assert host._multidirectional_hillshade(z, 2.0, extent=EXTENT) is first


def test_cache_ignores_a_new_grid_with_a_reused_id():
    host = Host(classic=True)
    old = ridge(20, 21, EXTENT)
    host._multidirectional_hillshade(old, 1.0)
    # Pretend a new grid got the freed grid's id: the stored grid is gone.
    (key, (ref, result)), = host._hillshade_cache.items()
    host._hillshade_cache[key] = (lambda: None, result)
    new_grid = old * 2.0
    real_key = (id(new_grid),) + key[1:]
    host._hillshade_cache[real_key] = host._hillshade_cache.pop(key)
    shade = host._multidirectional_hillshade(new_grid, 1.0)
    assert shade is not result
    assert host._hillshade_cache[real_key][0]() is new_grid


def test_true_scale_uses_fixed_grey_scale():
    assert Host()._hillshade_imshow_kwargs(EXTENT) == {"vmin": 0.0, "vmax": 1.0}
    assert Host(classic=True)._hillshade_imshow_kwargs(EXTENT) == {}

def test_light_from_the_east_lights_the_east_face():
    z = ridge(40, 41, EXTENT)
    shade = true_scale_hillshade(z, EXTENT, azimuth=90.0)
    assert shade[20, 26:36].mean() > shade[20, 5:15].mean() + 0.05


def test_lower_light_and_more_exaggeration_give_more_contrast():
    z = ridge(40, 41, EXTENT)
    base = true_scale_hillshade(z, EXTENT)
    low = true_scale_hillshade(z, EXTENT, altitude=20.0)
    steep = true_scale_hillshade(z, EXTENT, vert_exag=10.0)
    spread = lambda s: s[20, 5:15].mean() - s[20, 26:36].mean()
    assert spread(low) > spread(base)
    assert spread(steep) > spread(base)


def test_changed_light_settings_are_used_and_not_cached():
    host = Host()
    z = ridge(20, 21, EXTENT)
    first = host._multidirectional_hillshade(z, 1.0, extent=EXTENT)
    host.hillshade_vert_exag = 8.0
    host.hillshade_azimuth = 45.0
    host.hillshade_altitude = 30.0
    second = host._multidirectional_hillshade(z, 1.0, extent=EXTENT)
    assert second is not first
    np.testing.assert_allclose(
        second, true_scale_hillshade(z, EXTENT, vert_exag=8.0, azimuth=45.0, altitude=30.0)
    )


def test_light_settings_are_kept_in_range():
    host = Host()
    host.hillshade_vert_exag = 1000.0
    host.hillshade_azimuth = 405.0
    host.hillshade_altitude = 0.0
    assert host._true_scale_hillshade_settings() == (50.0, 45.0, 5.0)
    host.hillshade_vert_exag = "bad"
    assert host._true_scale_hillshade_settings()[0] == 3.0


def test_light_settings_save_and_load(monkeypatch):
    from sat_planner.mixins.config_mixin import ConfigMixin

    store = {}

    class ConfigHost(ConfigMixin):
        def _read_config(self):
            return dict(store)

        def _save_config_value(self, key, value):
            store[key] = value

    saver = ConfigHost()
    saver.hillshade_vert_exag, saver.hillshade_azimuth, saver.hillshade_altitude = 5.5, 270.0, 30.0
    saver._save_hillshade_light()
    loader = ConfigHost()
    loader._load_hillshade_light()
    assert (loader.hillshade_vert_exag, loader.hillshade_azimuth, loader.hillshade_altitude) == (5.5, 270.0, 30.0)


def test_usgs_method_matches_gdal_weighting_on_a_plane():
    # A plane facing west: only the 270-degree light lines up with it, so
    # the result is that light alone (cos^2 = 1; 360 is across it, cos^2 = 0;
    # 225 and 315 each get a half).
    rows, cols = 30, 31
    lon = np.linspace(EXTENT[0], EXTENT[1], cols)
    z = np.tile((lon - EXTENT[0]) * 20000.0, (rows, 1))  # rises to the east
    usgs = true_scale_hillshade(z, EXTENT, method="usgs")
    lit = {az: true_scale_hillshade(z, EXTENT, azimuth=az, spread=(0,), weights=(1,))
           for az in (225, 270, 315, 360)}
    expected = 0.5 * (lit[270] + 0.5 * lit[225] + 0.5 * lit[315])
    np.testing.assert_allclose(usgs[5:-5, 5:-5], expected[5:-5, 5:-5], atol=1e-9)


def test_usgs_method_flat_ground_and_east_light():
    flat = np.full((20, 20), -30.0)
    assert np.allclose(true_scale_hillshade(flat, EXTENT, method="usgs"), np.sin(np.radians(LIGHT_ALTITUDE)))
    z = ridge(40, 41, EXTENT)
    shade = true_scale_hillshade(z, EXTENT, method="usgs", azimuth=135.0)
    assert shade[20, 26:36].mean() > shade[20, 5:15].mean() + 0.05


def test_method_choice_is_used_and_cached_separately():
    z = ridge(20, 21, EXTENT)
    host = Host()
    weighted = host._multidirectional_hillshade(z, 1.0, extent=EXTENT)
    host.hillshade_method = "usgs"
    usgs = host._multidirectional_hillshade(z, 1.0, extent=EXTENT)
    np.testing.assert_allclose(usgs, true_scale_hillshade(z, EXTENT, method="usgs"))
    assert not np.allclose(weighted, usgs)
    host.hillshade_method = "nonsense"
    assert host._hillshade_method() == "weighted"


def test_hillshade_method_save_and_load():
    from sat_planner.mixins.config_mixin import ConfigMixin

    store = {}

    class ConfigHost(ConfigMixin):
        def _read_config(self):
            return dict(store)

        def _save_config_value(self, key, value):
            store[key] = value

    saver = ConfigHost()
    saver.hillshade_method = "usgs"
    saver._save_hillshade_method()
    loader = ConfigHost()
    loader._load_hillshade_method()
    assert loader.hillshade_method == "usgs"

    store.clear()
    store["classic_hillshade"] = True  # the earlier checkbox
    loader._load_hillshade_method()
    assert loader.hillshade_method == "classic"
    store.clear()
    loader._load_hillshade_method()
    assert loader.hillshade_method == "weighted"
