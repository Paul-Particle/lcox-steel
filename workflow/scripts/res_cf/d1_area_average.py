from pathlib import Path
import atlite
import geopandas as gpd
import pandas as pd
from scipy.sparse import diags

import logging

from snakemake.script import Snakemake
from scripts.res_cf._helpers_res_cf import cos_lat_weights, eligibility_matrix

from common._logging import configure_logging

log = logging.getLogger(__name__)


def to_cf_series(x, region_name: str, name="cf"):
    obj = x.to_pandas()

    if not isinstance(obj, pd.DataFrame):
        s = obj
    elif obj.shape[1] == 1:
        s = obj.iloc[:, 0]
    elif region_name in obj.columns:
        s = obj[region_name]
    else:
        s = obj.iloc[:, 0]

    s.index = pd.to_datetime(s.index)
    s.index.name = "time"
    return s.rename(name).clip(0, 1)

def get_region_gdf(path: Path, region_name: str) -> gpd.GeoDataFrame:
    gdf = gpd.read_parquet(path).to_crs(4326)
    gdf = gdf.loc[gdf["region"] == region_name, ["region", "geometry"]].copy()

    if gdf.empty:
        raise ValueError(f"Region '{region_name}' not found in {path}")

    return gdf

def main(snakemake: Snakemake) -> None:
    configure_logging(snakemake)
    tech = snakemake.wildcards.tech
    cutout_path = Path(snakemake.input.cutout)
    regions_path = Path(snakemake.input.regions)
    offshore_regions_path = Path(snakemake.input.offshore_regions)
    output_path = Path(snakemake.output[0])
    region_name = snakemake.params.region
    wind_onshore_turbine = snakemake.params.wind_onshore_turbine
    wind_offshore_turbine = snakemake.params.wind_offshore_turbine
    pv_panel = snakemake.params.pv_panel
    pv_orientation = snakemake.params.pv_orientation
    wind_cf_settings = snakemake.params.wind_cf
    min_land_fraction = snakemake.params.min_land_fraction
    eligibility_source = snakemake.params.eligibility_source
    availability_settings = snakemake.params.availability
    wind_smooth = wind_cf_settings.get("smooth", False)
    wind_add_cutout_windspeed = wind_cf_settings.get("add_cutout_windspeed", True)

    output_path.parent.mkdir(parents=True, exist_ok=True)

    gdf = get_region_gdf(regions_path, region_name)
    offshore_gdf = get_region_gdf(offshore_regions_path, region_name)

    cutout = atlite.Cutout(str(cutout_path))
    # Onshore land weights carry the #41 land-sea eligibility cutoff (drops
    # sea-contaminated coastal border cells) via the configured source, and are
    # cos(lat) physical-area weighted (#37) — both folded into eligibility_matrix.
    # Offshore is sited on sea by design, so it keeps the raw indicatormatrix (no
    # cutoff, no source swap) but is still area-weighted by cos(lat) for #37.
    onshore_geom = gdf.geometry.iloc[0]
    matrix = eligibility_matrix(cutout, onshore_geom, min_land_fraction, eligibility_source,
                                availability_settings)
    offshore_matrix = cutout.indicatormatrix(offshore_gdf).tocsr() @ diags(cos_lat_weights(cutout))

    if tech == "wind-onshore":
        wind_cf = cutout.wind(
            matrix=matrix,
            turbine=wind_onshore_turbine,
            capacity_factor=False,
            per_unit=True,
            smooth=wind_smooth,
            add_cutout_windspeed=wind_add_cutout_windspeed,
        )
        series = to_cf_series(wind_cf, region_name)

    elif tech == "wind-offshore":
        offshore_wind_cf = cutout.wind(
            matrix=offshore_matrix,
            turbine=wind_offshore_turbine,
            capacity_factor=False,
            per_unit=True,
            smooth=wind_smooth,
            add_cutout_windspeed=wind_add_cutout_windspeed,
        )
        series = to_cf_series(offshore_wind_cf, region_name)

    elif tech == "solar":
        solar_cf = cutout.pv(
            matrix=matrix,
            panel=pv_panel,
            orientation=pv_orientation,
            capacity_factor=False,
            per_unit=True,
        )
        series = to_cf_series(solar_cf, region_name)

    else:
        raise ValueError(f"Unknown tech: {tech!r}")

    # Column name = tech wildcard, so downstream scripts (solve_network)
    # can read the tech key straight off the parquet without a separate param.
    series.rename(tech).to_frame().to_parquet(output_path, index=True)

    log.info("Wrote:")
    log.info(f"{output_path}")
    log.info(f"({len(series)} rows")
    log.info(f"mean={series.mean():.3f})")


if __name__ == "__main__":
    main(snakemake)
