"""
d2_bestsite_p95.py

Purpose
-------
Creates "best-site" hourly CF time series by extracting physically consistent,
site-level CF profiles from Atlite CF grids for wind onshore, wind offshore, and
solar — one independent best cell per technology (no co-location across techs).

This replaces the previous uplift-factor-based approach with direct extraction
from the underlying climate data.

Anchor-based co-location (one technology fixing the site for the others) has
moved to d3_anchor_colo.py, which also replaces the
old proximity+quality-floor counterpart matching with complementarity-based
multi-candidate selection.

Method
------
- Reads an annual Atlite cutout
- Computes hourly CF per grid cell for the tech wildcard's technology using:
    - wind: turbine power curve (smoothing per `wind_cf.smooth`)
    - solar: standard PV conversion
- Computes annual mean CF per grid cell
- Builds area-based cell weights via atlite's indicatormatrix (area-fraction
  overlap with the region), matching the method used in scripts 03 and 06
- Identifies the representative P95 grid cell using area-weighted percentile
  ranking (not a plain unweighted percentile — matters for large/distorted
  countries where grid-cell area varies with latitude)
- Extracts that cell's hourly CF time series

Notes
-----
- Purely climate-resource based (no land-use, grid, or permitting constraints)
- Best-site CFs represent high-quality project locations within national boundaries
- National (area-average) CFs are generated separately by script 03
- Internal consistency check (not enforced in code):
    best-site mean CF >= national mean CF

Outputs
-------
resources/timeseries/{area}_{tech}_bestsite-p95_{start_date}_{end_date}.parquet
    The tech's P95 cell CF series, one column named by the tech wildcard. The
    Arrow schema metadata key `bestsite_p95` holds JSON with the tech, the cell
    (lat, lon, x_idx, y_idx), its mean CF, the weighted P95 of the cell means
    and a timestamp.
"""

# NOTE: `from __future__ import annotations` (present in the reference script)
# cannot be used here — Snakemake prepends its preamble before running the
# script, so this would no longer be the file's first statement (SyntaxError).
# The type hints below are valid on the pinned Python (3.12) without it.

from pathlib import Path
import json
import numpy as np
import pandas as pd
import logging
import pyarrow as pa
import pyarrow.parquet as pq
from snakemake.script import Snakemake

from common._logging import configure_logging
from scripts.res_cf._helpers_res_cf import (
    build_bestsite_cell_weights,
    build_cf_year,
    extract_cell_timeseries,
    geometry_for_tech,
    get_cell_coords,
    pick_p95_cell,
    read_conversion_settings_from_rule_params,
    weighted_percentile,
)
log = logging.getLogger(__name__)


def main(snakemake: Snakemake) -> None:
    configure_logging(snakemake)
    area = snakemake.wildcards.area
    tech_key = snakemake.wildcards.tech
    tech = tech_key.replace("-", "_")
    conversion_settings = read_conversion_settings_from_rule_params(snakemake.params)
    cutout_path = Path(snakemake.input.cutout)

    cf_year = build_cf_year(cutout_path, tech, conversion_settings)
    geom = geometry_for_tech(
        Path(snakemake.input.regions), Path(snakemake.input.offshore_regions),
        snakemake.params.region, tech,
    )

    weights = build_bestsite_cell_weights(
        cutout_path, geom, tech, snakemake.params.min_land_fraction,
        snakemake.params.eligibility_source, snakemake.params.availability,
    )

    cell_mean = cf_year.mean("time").values
    y_idx, x_idx = pick_p95_cell(cell_mean, weights)
    national_mean = float(np.nansum(cell_mean * weights) / np.nansum(weights))
    series = extract_cell_timeseries(cf_year, y_idx, x_idx)
    log.info(f"{area} | {tech}: national_mean={national_mean:.3f} best_mean={series.mean():.3f}")

    cell_lon, cell_lat = get_cell_coords(cf_year, y_idx, x_idx)
    bestsite_metadata = {
        "tech": tech_key,
        "cell": {"lat": cell_lat, "lon": cell_lon, "x_idx": x_idx, "y_idx": y_idx},
        "cell_mean_cf": float(cell_mean[y_idx, x_idx]),
        "weighted_p95_cf": weighted_percentile(cell_mean.ravel(), weights.ravel(), 0.95),
        "run_timestamp_utc": pd.Timestamp.now("UTC").isoformat(),
    }
    table = pa.Table.from_pandas(series.rename(tech_key).to_frame(), preserve_index=True)
    schema_metadata = dict(table.schema.metadata or {})
    schema_metadata[b"bestsite_p95"] = json.dumps(bestsite_metadata).encode()
    pq.write_table(table.replace_schema_metadata(schema_metadata), snakemake.output[0])


if __name__ == "__main__":
    main(snakemake)
