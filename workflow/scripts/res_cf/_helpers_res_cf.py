"""Thematic helpers shared across res_cf scripts.

Lives next to its consumers (d1_area_average, d2_bestsite_p95, d3_anchor_colo
and viz/diagnostics/plot_cf_map) rather than in a top-level common/ module, so
no script imports another.
The area-weighting helpers (cos_lat_weights, geom_area_weights, pick_p95_cell) and
the land-sea eligibility helpers below are used by the active Snakemake pipeline
(03/07/07b); the haversine helper is also used by standalone analysis scripts.
"""

from pathlib import Path

import atlite
import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr

from common._paths import REPO_ROOT


# ── Land-sea eligibility (issue #41) ─────────────────────────────────────────
# Coarse ERA5 (~27-31 km) coastal cells blend smooth-sea and rough-land wind, so
# onshore wind CF is inflated wherever a cell contains sea. atlite's
# `indicatormatrix` gives each cell's land-coverage fraction (area overlap with
# the region polygon, EPSG:4326) but a mostly-sea coastal cell still carries its
# inflated CF and can dominate P95 / best-site / max *selection*. These helpers
# drop cells whose land fraction is below a threshold (relative to the region's
# max), reproducing the validated notebook fix
# (notebooks/res_cf_coastal_cf_exploration.ipynb: full-land = w >= 0.98 * wmax).
#
# PLUGGABLE SOURCE: this is the single definition of per-cell eligibility shared
# by 03/07/07b. The land-fraction *source* is selectable via the config value
# `res_cf.eligibility_source` ("indicatormatrix" | "availabilitymatrix"):
#   - "indicatormatrix" (default): coarse land/sea outline, no extra data. This
#     is what the notebook validated and what ships enabled today.
#   - "availabilitymatrix": a finer land-sea fraction from atlite's
#     `availabilitymatrix(shapes, ExclusionContainer)` over a high-res land polygon.
#     Sharper coastline than NE-110m. Wired (see `cell_availability_fraction`) and
#     cross-checked against indicatormatrix — agrees in 5/6 areas. Needs the
#     ne_10m_land download; consumers are identical either way.
# See docs/land_eligibility_design.md.
#
# ONSHORE ONLY: offshore wind is sited on sea by design, so its callers pass
# min_land_fraction=0 and the indicatormatrix source: every cell weighs by how
# much of it the offshore geometry covers.

ELIGIBILITY_SOURCES = ("indicatormatrix", "availabilitymatrix")


def cell_land_fraction(cutout, geom) -> np.ndarray:
    """Flat (n_cells,) land-coverage fraction for one geometry.

    From atlite's `indicatormatrix` — the area fraction of each grid cell that
    overlaps `geom` (EPSG:4326). Cells outside the region are 0.
    """
    ind = cutout.indicatormatrix([geom]).tocsr()
    return np.asarray(ind[0, :].todense()).ravel()


_LAND_GEOM_CACHE: dict = {}


def _load_land_geoms(path):
    """Cached high-res land polygons (GeoDataFrame, EPSG:4326).

    Read once per path — 07/07b call the availability source several times
    (per tech), and re-reading the shapefile each time would be wasteful.
    """
    key = str(path)
    if key not in _LAND_GEOM_CACHE:
        import geopandas as gpd

        _LAND_GEOM_CACHE[key] = gpd.read_file(path).to_crs(4326)
    return _LAND_GEOM_CACHE[key]


def cell_availability_fraction(cutout, geom, availability_settings: dict) -> np.ndarray:
    """Flat (n_cells,) land fraction from a finer coastline (availabilitymatrix).

    The `eligibility_source='availabilitymatrix'` path. Excludes sea using a
    high-res land polygon (config `res_cf.availability.land_shapes`, e.g. Natural
    Earth 10 m land) rasterised at `res` m in the equal-area `crs` (the
    `availability_settings` a rule passes as params), then returns
    atlite's per-cell available fraction — 'fraction of cell that is land', the
    finer-coastline analogue of `cell_land_fraction` (which uses the coarse
    NE-110m outline). Same (y, x) C-order as `indicatormatrix`, so it drops into
    the same downstream slot unchanged. Onshore only: it measures land, so
    offshore callers ask for `indicatormatrix` instead.
    """
    import geopandas as gpd
    from shapely.geometry import box
    from atlite.gis import ExclusionContainer

    land_path = availability_settings["land_shapes"]
    crs = availability_settings["crs"]
    res = availability_settings["res"]

    p = Path(land_path)
    land = _load_land_geoms(p if p.is_absolute() else REPO_ROOT / p)

    # Clip land to the region's padded bbox so we only rasterise near the country
    # (the raw NE-10m land is whole continents — expensive to rasterise globally).
    minx, miny, maxx, maxy = geom.bounds
    pad = 1.0
    land_clip = land.clip(box(minx - pad, miny - pad, maxx + pad, maxy + pad))

    excluder = ExclusionContainer(crs=crs, res=res)
    # invert=False here yields available = land within the region (verified
    # empirically against indicatormatrix); atlite composes the geometry with the
    # region mask so the effect is "keep land, drop sea", not the literal reading
    # of the add_geometry docstring.
    excluder.add_geometry(land_clip.geometry, invert=False)

    shapes = gpd.GeoSeries([geom], crs=4326)
    avail = cutout.availabilitymatrix(shapes, excluder, disable_progressbar=True)
    return np.asarray(avail.values[0]).ravel()


def cell_eligible_fraction(cutout, geom, source: str, availability_settings: dict) -> np.ndarray:
    """Flat (n_cells,) eligible fraction from the configured `source`.

    Dispatches to `cell_land_fraction` (indicatormatrix, default) or
    `cell_availability_fraction` (availabilitymatrix). The one place the
    eligibility ingredient is chosen; the threshold and consumers are unaffected.
    """
    if source == "indicatormatrix":
        return cell_land_fraction(cutout, geom)
    if source == "availabilitymatrix":
        return cell_availability_fraction(cutout, geom, availability_settings)
    raise ValueError(
        f"Unknown eligibility_source {source!r}; expected one of {ELIGIBILITY_SOURCES}"
    )


def eligibility_mask(land_fraction: np.ndarray, min_land_fraction: float) -> np.ndarray:
    """Boolean keep-mask: cells with land fraction >= min_land_fraction * max.

    Threshold is relative to the region's maximum land fraction (`wmax`), matching
    the validated notebook method and staying robust for small regions with no
    fully-interior cell (there `wmax < 1`). The max-land cell is always kept, so
    at least one cell survives. Returns all-True when `min_land_fraction <= 0`.
    """
    if min_land_fraction <= 0:
        return np.ones_like(land_fraction, dtype=bool)
    wmax = land_fraction.max()
    if wmax <= 0:
        return np.zeros_like(land_fraction, dtype=bool)
    return land_fraction >= min_land_fraction * wmax


def eligibility_fraction_1d(cutout, geom, min_land_fraction: float,
                            source: str, availability_settings: dict) -> np.ndarray:
    """Flat (n_cells,) eligible fraction with sub-threshold cells zeroed.

    The core of the fix: take the per-cell eligible fraction from `source` and
    zero every cell below the land-sea cutoff. Shared by `eligibility_weights`
    (07/07b) and `eligibility_matrix` (03) so all consumers apply one rule.
    """
    lf = cell_eligible_fraction(cutout, geom, source, availability_settings)
    return np.where(eligibility_mask(lf, min_land_fraction), lf, 0.0)


def eligibility_weights(cutout, geom, min_land_fraction: float,
                        source: str, availability_settings: dict) -> np.ndarray:
    """Per-cell eligibility weight as a (y, x) array — 07/07b's P95/max/mean
    weights. Cells outside the region are already 0, so they stay excluded.

    The thresholded eligible fraction is scaled by cos(lat) so the weight is a
    physical-area one (issue #37), matching geom_area_weights: the threshold
    decides membership on land coverage, cos(lat) turns the surviving fractions
    into area weights.
    """
    frac = eligibility_fraction_1d(cutout, geom, min_land_fraction, source, availability_settings)
    n_y = cutout.data.sizes["y"]
    n_x = cutout.data.sizes["x"]
    return (frac * cos_lat_weights(cutout)).reshape(n_y, n_x)


def eligibility_matrix(cutout, geom, min_land_fraction: float,
                       source: str, availability_settings: dict):
    """(1, n_cells) sparse weight matrix for atlite's per_unit aggregation (03's
    country mean). Row values are the thresholded eligible fraction per cell,
    scaled by cos(lat) for physical-area weighting (issue #37), so
    `cutout.wind(matrix=..., per_unit=True)` gives an area-weighted mean over
    eligible land only.
    """
    from scipy.sparse import csr_matrix

    frac = eligibility_fraction_1d(cutout, geom, min_land_fraction, source, availability_settings)
    return csr_matrix((frac * cos_lat_weights(cutout)).reshape(1, -1))


def eligibility_mask_2d(cutout, geom, min_land_fraction: float,
                        source: str, availability_settings: dict) -> np.ndarray:
    """Boolean (y, x) keep-mask for `geom` — the 2-D form of `eligibility_mask`,
    for AND-ing into cell-validity checks (e.g. 07b candidate selection).
    """
    lf = cell_eligible_fraction(cutout, geom, source, availability_settings)
    n_y = cutout.data.sizes["y"]
    n_x = cutout.data.sizes["x"]
    return eligibility_mask(lf, min_land_fraction).reshape(n_y, n_x)


def cos_lat_weights(cutout) -> np.ndarray:
    """Per-cell cos(latitude) weights, flat in cutout-grid order.

    atlite's indicatormatrix returns land-coverage fractions computed in
    EPSG:4326, so every cell counts equally regardless of latitude. A lat/lon
    cell's physical area is proportional to cos(lat), so multiplying the
    fraction weights by these values turns a degree-area average into a
    physical-area average (issue #37). Unlike a region-specific equal-area CRS
    (e.g. EPSG:3035, Europe-only), cos(lat) is valid for every area.

    The ordering matches cutout.grid rows, which is also the column order of
    cutout.indicatormatrix(...) and the ravel of a (y, x) weight grid — so the
    result can scale either directly.
    """
    lats = cutout.grid["y"].to_numpy()
    return np.cos(np.deg2rad(lats))


def mask_cells_inside(cell_mean, geom) -> np.ndarray:
    """Boolean (y, x) grid marking cutout cells whose centre lies within `geom`.

    A point-in-polygon test on cell centres (touch counts as inside). This is the
    coarse "is the cell in the region" membership test — distinct from the
    fractional-overlap weighting in geom_area_weights; callers that only need
    set membership (best-cell, lattice sampling, unweighted comparisons) use this.
    """
    xs = cell_mean.coords["x"].values
    ys = cell_mean.coords["y"].values
    xx, yy = np.meshgrid(xs, ys)
    points = gpd.GeoSeries(gpd.points_from_xy(xx.ravel(), yy.ravel()), crs=4326)
    inside = points.within(geom) | points.touches(geom)
    return inside.values.reshape(cell_mean.shape)


def weighted_percentile(values: np.ndarray, weights: np.ndarray, q: float) -> float:
    """Weighted percentile of `values` (nonnegative `weights`), q in [0, 1].

    Entries with a non-finite value, non-finite weight, or zero weight are
    dropped. Returns NaN if nothing survives.
    """
    if not (0.0 <= q <= 1.0):
        raise ValueError("q must be in [0, 1].")

    m = np.isfinite(values) & np.isfinite(weights) & (weights > 0)
    v = values[m]
    w = weights[m]

    if v.size == 0:
        return np.nan

    order = np.argsort(v)
    v = v[order]
    w = w[order]

    cw = np.cumsum(w)
    cw /= cw[-1]

    idx = np.searchsorted(cw, q, side="left")
    idx = min(idx, v.size - 1)
    return float(v[idx])


def geom_area_weights(cutout, geom) -> np.ndarray:
    """Physical-area cell weights for `geom` as a (y, x) grid.

    atlite's indicatormatrix gives each cell's fractional overlap with `geom`
    (computed in EPSG:4326); scaling by cos_lat_weights turns those degree-area
    fractions into physical-area weights (issue #37). Cells outside `geom` get
    weight 0. Shared by scripts 03b, 07, 07b and viz/diagnostics/plot_cf_map so the whole
    pipeline uses one definition of area weighting.
    """
    indicator = cutout.indicatormatrix([geom]).tocsr()
    weights_1d = np.asarray(indicator[0, :].todense()).ravel() * cos_lat_weights(cutout)
    n_y = cutout.data.sizes["y"]
    n_x = cutout.data.sizes["x"]
    return weights_1d.reshape(n_y, n_x)


def pick_p95_cell(cell_mean, weights: np.ndarray, q: float = 0.95) -> tuple[int, int]:
    """(y, x) index of the in-region cell whose annual-mean CF is closest to the
    area-weighted q-percentile.

    `cell_mean` is a 2-D (y, x) grid of annual-mean CF (xr.DataArray or ndarray);
    `weights` is the matching (y, x) grid from geom_area_weights. Cells with
    weight 0 (outside the region) are excluded. This is the single definition of
    "the P95 cell" shared by scripts 03b, 07, 07b and viz/diagnostics/plot_cf_map.
    """
    vals2d = np.asarray(getattr(cell_mean, "values", cell_mean))
    w = np.asarray(weights)

    p = weighted_percentile(vals2d.ravel(), w.ravel(), q)

    valid = w.ravel() > 0
    if not valid.any():
        raise ValueError(
            "no cutout cell carries a positive weight: the geometry covers no cell "
            "of this cutout, so there is no P95 cell to pick"
        )
    vals = np.where(valid, vals2d.ravel(), np.nan)
    dist = np.abs(vals - p)
    idx_flat = np.nanargmin(dist)
    y_idx, x_idx = np.unravel_index(idx_flat, vals2d.shape)
    return int(y_idx), int(x_idx)


def haversine_distance_km(
    lon1: float,
    lat1: float,
    lon2: np.ndarray,
    lat2: np.ndarray,
) -> np.ndarray:
    """Great-circle distance (km) from one target point to arrays of points.

    `lon1`/`lat1` are the target point and `lon2`/`lat2` the candidate-point
    arrays, all in degrees.
    """
    # --- Previous docstring (kept for reference) below ---
    # Great-circle distance (km) between one target point and arrays of points.
    #
    # lon1, lat1: target point in degrees.
    # lon2, lat2: arrays of candidate point coordinates in degrees.
    earth_radius_km = 6371.0

    lon1_rad = np.deg2rad(lon1)
    lat1_rad = np.deg2rad(lat1)
    lon2_rad = np.deg2rad(lon2)
    lat2_rad = np.deg2rad(lat2)

    dlon = lon2_rad - lon1_rad
    dlat = lat2_rad - lat1_rad

    a = (
        np.sin(dlat / 2.0) ** 2
        + np.cos(lat1_rad) * np.cos(lat2_rad) * np.sin(dlon / 2.0) ** 2
    )
    c = 2.0 * np.arcsin(np.sqrt(a))

    return earth_radius_km * c


# ── CF grids, geometries and the best-site cell ─────────────────────────────
# Shared by d2_bestsite_p95, d3_anchor_colo and viz/diagnostics/plot_cf_map, so
# the map's P95 cell and the anchor cell are the cell the best-site stage picks.

def extract_cell_timeseries(
    cf_year: xr.DataArray,
    y_idx: int,
    x_idx: int,
) -> pd.Series:
    """Extract one grid cell's hourly CF series (clipped to [0, 1], 'time'-indexed)."""
    s = cf_year.isel(y=y_idx, x=x_idx).to_pandas()
    s.index = pd.to_datetime(s.index)
    s.name = "cf"
    return s.clip(0, 1)


def read_conversion_settings_from_rule_params(params) -> dict:
    """The turbines, panel, orientation and wind-CF flags a rule passes as params."""
    conversion_settings = {
        "wind_onshore_turbine": params.wind_onshore_turbine,
        "wind_offshore_turbine": params.wind_offshore_turbine,
        "pv_panel": params.pv_panel,
        "pv_orientation": params.pv_orientation,
        "wind_cf": params.wind_cf,
    }
    return conversion_settings


def build_cf_year(cutout_path: Path, tech: str, conversion_settings: dict) -> xr.DataArray:
    """Hourly CF of every cutout cell for one tech, with the given turbines and panel."""
    co = atlite.Cutout(path=str(cutout_path))
    wind_smooth = conversion_settings["wind_cf"]["smooth"]
    wind_add_cutout_windspeed = conversion_settings["wind_cf"]["add_cutout_windspeed"]

    if tech == "wind_onshore":
        cf = co.wind(
            turbine=conversion_settings["wind_onshore_turbine"],
            capacity_factor_timeseries=True,
            smooth=wind_smooth,
            add_cutout_windspeed=wind_add_cutout_windspeed,
        )
    elif tech == "wind_offshore":
        cf = co.wind(
            turbine=conversion_settings["wind_offshore_turbine"],
            capacity_factor_timeseries=True,
            smooth=wind_smooth,
            add_cutout_windspeed=wind_add_cutout_windspeed,
        )
    elif tech == "solar":
        cf = co.pv(
            panel=conversion_settings["pv_panel"],
            orientation=conversion_settings["pv_orientation"],
            capacity_factor_timeseries=True,
        )
    else:
        raise ValueError(f"Unknown tech: {tech}")

    if isinstance(cf, xr.Dataset):
        cf = cf[list(cf.data_vars)[0]]

    return cf


def load_region_geometry(shapes_path: Path, region: str):
    gdf = gpd.read_parquet(shapes_path)
    row = gdf.loc[gdf["region"] == region]
    if row.empty:
        raise ValueError(f"{region} not found in {shapes_path}")
    return row.geometry.iloc[0]


def geometry_for_tech(regions_path: Path, offshore_regions_path: Path, region: str, tech: str):
    shapes_path = offshore_regions_path if tech == "wind_offshore" else regions_path
    geometry = load_region_geometry(shapes_path, region)
    return geometry


def get_cell_coords(cf_year: xr.DataArray, y_idx: int, x_idx: int) -> tuple[float, float]:
    x = float(cf_year.x.values[x_idx])
    y = float(cf_year.y.values[y_idx])
    return x, y


def build_bestsite_cell_weights(cutout_path: Path, geom, tech: str, min_land_fraction: float,
                                eligibility_source: str, availability_settings: dict) -> np.ndarray:
    """The (y, x) cell weights the P95 pick ranks on, for one tech's geometry.

    Onshore drops sea-contaminated coastal cells by the land-sea cutoff (#41);
    offshore keeps every cell it overlaps, whichever land source is configured.
    Both are cos(lat) physical-area weighted (#37), inside eligibility_weights.
    """
    offshore = tech == "wind_offshore"
    weights = eligibility_weights(
        atlite.Cutout(path=str(cutout_path)), geom,
        0.0 if offshore else min_land_fraction,
        "indicatormatrix" if offshore else eligibility_source,
        availability_settings,
    )
    return weights
