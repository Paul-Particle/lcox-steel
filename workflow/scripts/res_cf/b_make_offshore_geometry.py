"""Build offshore region geometry from EEZ shapefile for one area.

Takes the country's EEZ polygon, subtracts the onshore land, and clips to
a buffer of offshore_max_distance_km km around the coast — the area where
offshore wind makes economic sense.

Output: resources/shapes/{area}_offshore_geo.parquet — one row, (region, geometry).
"""

from pathlib import Path
import geopandas as gpd

import logging

from snakemake.script import Snakemake

from common._logging import configure_logging
log = logging.getLogger(__name__)


def main(snakemake: Snakemake) -> None:
    configure_logging(snakemake)
    eez_shapefile = Path(snakemake.input.offshore_zone)
    land_regions_path = Path(snakemake.input.regions)
    output_parquet = Path(snakemake.output[0])
    iso3 = snakemake.params.iso3
    region_name = snakemake.params.region
    max_distance_km = float(snakemake.params.offshore_max_distance_km)
    log.info(f"Configured offshore distance limit: {max_distance_km}")
    if not eez_shapefile.exists():
        raise FileNotFoundError(f"Cannot find EEZ shapefile at: {eez_shapefile}")

    if not land_regions_path.exists():
        raise FileNotFoundError(f"Cannot find land regions file at: {land_regions_path}")

    output_parquet.parent.mkdir(parents=True, exist_ok=True)
    log.info(f"building offshore region for {region_name} (ISO3={iso3}, max {max_distance_km:.0f} km)")

    eez = gpd.read_file(str(eez_shapefile)).to_crs(4326)

    gdf = eez.loc[
        (eez["ISO_TER1"] == iso3) &
        (eez["POL_TYPE"] == "200NM"),
        ["ISO_TER1", "geometry"],
    ].copy()

    gdf["region"] = region_name
    gdf = gdf[["region", "geometry"]]
    gdf = gdf.dissolve(by="region", as_index=False)


    land = gpd.read_parquet(land_regions_path).to_crs(4326)

    land_buffer = land.to_crs(6933).copy()
    land_buffer["geometry"] = land_buffer.buffer(max_distance_km * 1000)
    land_buffer = land_buffer.to_crs(4326)
    offshore_zone_geom = gdf.loc[gdf["region"] == region_name, "geometry"].iloc[0]

    land_geom = land.loc[land["region"] == region_name, "geometry"].iloc[0]

    buf_geom = land_buffer.loc[land_buffer["region"] == region_name, "geometry"].iloc[0]

    offshore_geom = (
            offshore_zone_geom.difference(land_geom)
            .intersection(buf_geom)
    )

    gdf = gpd.GeoDataFrame({"region": [region_name], "geometry": [offshore_geom]}, crs=4326)
    gdf["geometry"] = gdf["geometry"].buffer(0)
    if not gdf.is_valid.all():
        log.warning("Warning: some offshore geometries are invalid")
    # -----------------------------------

    gdf.to_parquet(output_parquet)
    area_km2 = gdf.to_crs(6933)["geometry"].area.iloc[0] / 1e6

    log.info(f"wrote {output_parquet} ({region_name}: "
             f"{area_km2:.0f} km²)")


if __name__ == "__main__":
    main(snakemake)
