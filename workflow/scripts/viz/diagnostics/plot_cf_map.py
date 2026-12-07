"""Plot mean annual CF as a spatial heatmap for one cutout area and tech.

Draws the region boundary as a white outline and marks the P95 best-site cell,
picked as bestsite_p95 picks it, and writes the area's resource summary beside
the map. Snakemake rule: plot_cf_map (in viz.smk).
"""

import logging
from pathlib import Path

import atlite
import pandas as pd
import geopandas as gpd
import numpy as np
import plotly.graph_objects as go
from shapely.geometry import MultiPolygon, Polygon

from common._logging import configure_logging
from scripts.res_cf._helpers_res_cf import mask_cells_inside, pick_p95_cell, weighted_percentile
from scripts.res_cf.d2_bestsite_p95 import (
    build_bestsite_cell_weights,
    build_cf_year,
    geometry_for_tech,
    read_conversion_settings_from_rule_params,
)
from scripts.viz.style import (
    apply_header,
    blue_black,
    fca_colormap,
    fca_template,
    save_figure,
)

configure_logging(snakemake)
log = logging.getLogger(__name__)

_AREA = snakemake.wildcards.area
_TECH = snakemake.wildcards.tech
_TECH_SNAKE_CASE = _TECH.replace("-", "_")
_START_DATE = snakemake.wildcards.start_date
_END_DATE = snakemake.wildcards.end_date
_CUTOUT_PATH = Path(snakemake.input.cutout)
_REGIONS_PATH = Path(snakemake.input.regions)
_OFFSHORE_REGIONS_PATH = Path(snakemake.input.offshore_regions)
_NATIONAL_MEAN_CF_PATH = Path(snakemake.input.area_average_cf)
_REGION = snakemake.params.region
_CONVERSION_SETTINGS = read_conversion_settings_from_rule_params(snakemake.params)
_OUT = Path(snakemake.output.png)
_SUMMARY_PATH = Path(snakemake.output.summary)


def _find_best_cell(cell_mean, geom):
    """Return the (y, x) index of the single highest-CF in-region cell."""
    inside = mask_cells_inside(cell_mean, geom)
    vals = np.where(inside, cell_mean.values, np.nan)
    idx_flat = np.nanargmax(vals)
    y_idx, x_idx = np.unravel_index(idx_flat, vals.shape)
    return int(y_idx), int(x_idx)


def _grid_mean_unweighted(cell_mean, geom) -> float:
    """Plain (point-in-polygon, unweighted) mean CF over in-region cells.
    NOT the area-weighted national mean — see _area_average_cf."""
    inside = mask_cells_inside(cell_mean, geom)
    return float(np.nanmean(np.where(inside, cell_mean.values, np.nan)))


def _area_average_cf(path: Path, tech_col: str) -> float:
    """Annual mean of the area-average CF export — the number the
    LCOE/LCOH pipeline actually consumes for the area-average scenario."""
    df = pd.read_parquet(path)
    return float(df[tech_col].mean())


def _boundary_segments(geom) -> tuple[list[float], list[float]]:
    """Flatten one or more polygon exteriors+holes into x/y arrays with NaN
    separators so a single Scatter trace can render all rings."""
    xs: list[float] = []
    ys: list[float] = []

    def _push(ring):
        rx, ry = zip(*ring.coords)
        xs.extend(rx)
        ys.extend(ry)
        xs.append(np.nan)
        ys.append(np.nan)

    polys = geom.geoms if isinstance(geom, MultiPolygon) else [geom]
    for poly in polys:
        if not isinstance(poly, Polygon):
            continue
        _push(poly.exterior)
        for interior in poly.interiors:
            _push(interior)
    return xs, ys


def write_resource_summary(cell_mean_values: np.ndarray, weights: np.ndarray, p95_cell_cf: float,
                           p95_cell_lon: float, p95_cell_lat: float,
                           p95_cell_x_idx: int, p95_cell_y_idx: int) -> None:
    """One row: the area-weighted mean, P90 and P95 of the cell-mean CF, the best cell and the P95 cell."""
    flat_cell_means = cell_mean_values.ravel()
    flat_weights = weights.ravel()
    resource_summary = pd.DataFrame([{
        "area": _AREA,
        "tech": _TECH,
        "start_date": _START_DATE,
        "end_date": _END_DATE,
        "national_mean_cf": float(np.nansum(flat_cell_means * flat_weights) / np.nansum(flat_weights)),
        "p90_cf": weighted_percentile(flat_cell_means, flat_weights, 0.90),
        "p95_cf": weighted_percentile(flat_cell_means, flat_weights, 0.95),
        "best_cell_cf": float(np.nanmax(np.where(flat_weights > 0, flat_cell_means, np.nan))),
        "p95_cell_cf": p95_cell_cf,
        "p95_cell_lon": p95_cell_lon,
        "p95_cell_lat": p95_cell_lat,
        "p95_cell_x_idx": p95_cell_x_idx,
        "p95_cell_y_idx": p95_cell_y_idx,
    }])
    resource_summary.to_csv(_SUMMARY_PATH, index=False)
    log.info(f"wrote {_SUMMARY_PATH}")


def main() -> None:
    """Build the CF grid, locate the P95 cell, and render the heatmap to PNG + HTML."""
    _OUT.parent.mkdir(parents=True, exist_ok=True)

    log.info(f"loading cutout {_CUTOUT_PATH}")
    cutout = atlite.Cutout(str(_CUTOUT_PATH))

    log.info(f"computing {_TECH} CF grid")
    cf_grid = build_cf_year(_CUTOUT_PATH, _TECH_SNAKE_CASE, _CONVERSION_SETTINGS)
    cell_mean = cf_grid.mean("time")

    land_gdf = gpd.read_parquet(_REGIONS_PATH).to_crs(4326)
    land_geom = land_gdf.geometry.iloc[0]
    geom = geometry_for_tech(_REGIONS_PATH, _OFFSHORE_REGIONS_PATH, _REGION, _TECH_SNAKE_CASE)

    if _TECH == "solar":
        tech_detail = f"{_CONVERSION_SETTINGS['pv_orientation'].replace('_', '-')} orientation"
    elif _TECH == "wind-onshore":
        tech_detail = f"{_CONVERSION_SETTINGS['wind_onshore_turbine']} turbine"
    elif _TECH == "wind-offshore":
        tech_detail = f"{_CONVERSION_SETTINGS['wind_offshore_turbine']} turbine"
    else:
        tech_detail = _TECH

    # The same weights and pick as bestsite_p95, so the star is the model's cell.
    weights = build_bestsite_cell_weights(
        _CUTOUT_PATH, geom, _TECH_SNAKE_CASE, snakemake.params.min_land_fraction,
        snakemake.params.eligibility_source, snakemake.params.availability,
    )
    y_idx, x_idx = pick_p95_cell(cell_mean, weights)
    p95_lat = float(cutout.data.coords["y"].isel(y=y_idx))
    p95_lon = float(cutout.data.coords["x"].isel(x=x_idx))
    p95_cf  = float(cell_mean.isel(y=y_idx, x=x_idx))
    write_resource_summary(cell_mean.values, weights, p95_cf, p95_lon, p95_lat, x_idx, y_idx)
    log.info(f"P95 cell: lat={p95_lat:.2f} lon={p95_lon:.2f} cf={p95_cf:.3f}")
    by_idx, bx_idx = _find_best_cell(cell_mean, geom)
    best_lat = float(cutout.data.coords["y"].isel(y=by_idx))
    best_lon = float(cutout.data.coords["x"].isel(x=bx_idx))
    best_cf  = float(cell_mean.isel(y=by_idx, x=bx_idx))
    log.info(f"Best cell: lat={best_lat:.2f} lon={best_lon:.2f} cf={best_cf:.3f}")

    area_average_cf = _area_average_cf(_NATIONAL_MEAN_CF_PATH, _TECH)
    grid_mean_cf = _grid_mean_unweighted(cell_mean, geom)

    lons = cutout.data.coords["x"].values
    lats = cutout.data.coords["y"].values

    land_bx, land_by = _boundary_segments(land_geom)

    fig = go.Figure()
    fig.add_trace(go.Heatmap(
        x=lons,
        y=lats,
        z=cell_mean.values,
        colorscale=fca_colormap,
        zmin=0,
        colorbar=dict(
            title=dict(text=f"Mean annual CF<br>({tech_detail})", side="right"),
            thickness=14,
            len=0.8,
        ),
        hovertemplate="lon %{x:.2f}, lat %{y:.2f}<br>CF %{z:.3f}<extra></extra>",
    ))
    fig.add_trace(go.Scatter(
        x=land_bx, y=land_by,
        mode="lines",
        line=dict(color="white", width=1.6),
        hoverinfo="skip",
        showlegend=False,
        name="land boundary",
    ))

    if _TECH == "wind-offshore":
        offshore_bx, offshore_by = _boundary_segments(geom)
        fig.add_trace(go.Scatter(
            x=offshore_bx, y=offshore_by,
            mode="lines",
            line=dict(color="white", width=1.2, dash="dash"),
            hoverinfo="skip",
            showlegend=False,
            name="offshore region",
        ))
    fig.add_trace(go.Scatter(
        x=[p95_lon], y=[p95_lat],
        mode="markers",
        marker=dict(symbol="star", size=18, color="white",
                    line=dict(color=blue_black, width=1.2)),
        name=f"P95 site (CF={p95_cf:.3f})",
        hovertemplate=f"P95 site<br>lon %{{x:.2f}}, lat %{{y:.2f}}<br>CF {p95_cf:.3f}<extra></extra>",
    ))

    fig.add_trace(go.Scatter(
        x=[best_lon], y=[best_lat],
        mode="markers",
        marker=dict(symbol="x", size=14, color="white",
                    line=dict(color=blue_black, width=2.5)),
        name=f"Best site (CF={best_cf:.3f})",
        hovertemplate=f"Best site<br>lon %{{x:.2f}}, lat %{{y:.2f}}<br>CF {best_cf:.3f}<extra></extra>",
    ))

    stats_text = (
        f"National mean (area-weighted): {area_average_cf:.5f}<br>"
        f"Grid mean (unweighted): {grid_mean_cf:.5f}<br>"
        f"P95 CF: {p95_cf:.3f}<br>"
        f"Best CF: {best_cf:.3f}"
    )
    fig.add_annotation(
        text=stats_text,
        xref="paper", yref="paper",
        x=0.02, y=0.98, xanchor="left", yanchor="top",
        showarrow=False, align="left",
        font=dict(family="Titillium Web", size=13, color="white"),
        bgcolor="rgba(51,67,77,0.75)",
        bordercolor="white", borderwidth=1, borderpad=6,
    )

    fig.update_layout(
        template=fca_template,
        # Degrees are self-evident from the ticks, so no axis titles (and no
        # sideways "Latitude" title — see the no-rotated-y-title house rule).
        xaxis_title=None,
        yaxis_title=None,
        # Legend bottom-left so it clears the bottom-right brand logo.
        legend=dict(x=0.01, y=0.01, xanchor="left", yanchor="bottom",
                    bgcolor="rgba(255,255,255,0.7)"),
    )
    # Equal-aspect lat/lon. scaleratio≈1 is fine away from poles; at mid-
    # latitudes longitude visually stretches but matches the matplotlib version.
    fig.update_yaxes(scaleanchor="x", scaleratio=1)

    apply_header(
        fig,
        title=f"{_REGION} — {_TECH} mean annual CF ({_START_DATE[:4]})",
        subtitle=f"{tech_detail} · P95 and best site marked",
        fig_width=900, fig_height=720,
        margin_l=70, margin_r=120, margin_t=90, margin_b=70,
        show_logo=False,   # the colorbar already occupies the bottom-right corner
    )
    saved = save_figure(fig, _OUT.parent, _OUT.stem)
    log.info(f"saved {' + '.join(saved)}")


if __name__ == "__main__":
    main()
