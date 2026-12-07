"""Build a single country/region geometry for RES capacity factor extraction.

Source: Natural Earth Admin 1 states and provinces (1:10m) when the area lists
`admin1_names` — the dissolve of those units of `iso3` — and Natural Earth
Admin 0 countries (1:110m) by ISO3 otherwise.

Output: resources/shapes/{area}_geo.parquet — one row, columns (region, geometry).
If mainland_bbox is given, only polygon parts whose centroid falls inside
[lon_min, lon_max, lat_min, lat_max] are kept (drops overseas territories).

--- Previous module docstring (kept for reference) below ---

Build country/region geometries for RES capacity factor extraction with Atlite.

Source:
- Natural Earth Admin 0 countries (1:110m)

Output:
- data/shapes/regions.geojson

Regions:
- DE
- FR
- ES
- AUS
- BRA
"""

import logging
from pathlib import Path

import geopandas as gpd
from shapely.geometry.base import BaseGeometry
from snakemake.script import Snakemake

from common._logging import configure_logging

log = logging.getLogger(__name__)


def _one_country(world: gpd.GeoDataFrame, iso_a3: str) -> BaseGeometry:
    # Natural Earth: ISO_A3 can be -99; ADM0_A3 / SOV_A3 are more reliable
    for col in ["ADM0_A3", "SOV_A3", "ISO_A3"]:
        if col in world.columns:
            sel = world.loc[world[col] == iso_a3, "geometry"]
            if not sel.empty:
                # dissolve to single geometry
                return sel.union_all() if hasattr(sel, "union_all") else sel.unary_union

    raise ValueError(f"Code '{iso_a3}' not found in columns ADM0_A3/SOV_A3/ISO_A3.")
# generalzied version of France-only function
def restrict_to_bbox(region_geom: BaseGeometry, bbox: list[float]) -> BaseGeometry:
    """Return only the polygon parts whose centroid falls inside `bbox`.

    `bbox` is [lon_min, lon_max, lat_min, lat_max]; raises if nothing remains.
    """
    parts = list(region_geom.geoms) if region_geom.geom_type == "MultiPolygon" else [region_geom]
    lon_min, lon_max, lat_min, lat_max = bbox
    # Keep only polygons whose centroid is in [lon_min, lon_max, lat_min, lat_max].
    mainland_parts = [
        p for p in parts
        if lon_min <= p.centroid.x <= lon_max and lat_min <= p.centroid.y <= lat_max
    ]

    if not mainland_parts:
        raise ValueError(f"No polygon parts inside bbox {bbox}.")

    return gpd.GeoSeries(mainland_parts, crs=4326).union_all()


def main(snakemake: Snakemake) -> None:
    configure_logging(snakemake)
    natural_earth_shapefile = Path(snakemake.input[0])
    output_parquet = Path(snakemake.output[0])
    area = snakemake.wildcards.area
    iso3 = snakemake.params.iso3
    region_name = snakemake.params.region
    mainland_bbox = snakemake.params.mainland_bbox
    admin1_names = snakemake.params.admin1_names

    if not natural_earth_shapefile.exists():
        raise FileNotFoundError(
            f"Cannot find Natural Earth shapefile at: {natural_earth_shapefile}\n"
            "Download it as README 'Setup → External data files' describes."
        )

    output_parquet.parent.mkdir(parents=True, exist_ok=True)

    shapes = gpd.read_file(str(natural_earth_shapefile)).to_crs(4326)

    if admin1_names:
        # Names repeat across countries (Victoria, Distrito Federal), so select
        # within the country first.
        selected_units = shapes.loc[
            (shapes["adm0_a3"] == iso3) & shapes["name"].isin(admin1_names)
        ]
        missing_names = sorted(set(admin1_names) - set(selected_units["name"]))
        if missing_names:
            raise ValueError(f"{area}: no Admin 1 unit of {iso3} is named {missing_names}.")
        geom = selected_units.geometry.union_all()
    else:
        geom = _one_country(shapes, iso3)

    if mainland_bbox is not None:
        geom = restrict_to_bbox(geom, mainland_bbox)

    #de_lu = geoms["DE"].union(geoms["LU"])

    region = gpd.GeoDataFrame(
        {
            "region": [region_name], 
            "geometry": [geom]
        }, 
        crs=4326
        )

    # Fix occasional invalid geometries
    region["geometry"] = region["geometry"].buffer(0)

    region.to_parquet(output_parquet)
    log.info(f"wrote {output_parquet}")
    log.info(f"({area} → {region_name})")


if __name__ == "__main__":
    main(snakemake)
