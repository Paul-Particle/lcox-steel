"""One area's charges parquet for one period: what a national run reads about its electricity.

resources/electricity_charges/{area}_{start_date}_{end_date}.parquet holds,
for the consumer the config names (`electricity_charges.consumer`):

* the column `fee_per_mwh`: the €/MWh charged on every MWh imported over the
  grid, on top of the market price, hour by hour;
* for an area with tariff periods (ESP), the column `period`: each hour's
  period, for the rates by period that differ between regimes;
* everything else as JSON in the Arrow schema metadata: the grid regimes the
  solve chooses between, the charges on consumption, the connection costs, and
  where they came from (see scripts/grid/_tariff.py, `charges_frame`).

An area without a workbook gets a file all the same, with a zero fee and no
regimes: a national run there is charged as a proxy run is, on the
assumptions' `grid` block, and pays nothing on consumption.
"""

import logging
from pathlib import Path

import pandas as pd
import yaml

if "snakemake" not in globals():
    from common._stubs import snakemake

from common._logging import configure_logging
from scripts.grid import _tariff

configure_logging(snakemake)
log = logging.getLogger(__name__)


def main() -> None:
    area = snakemake.wildcards.area
    consumer = snakemake.params.consumer
    charges = _tariff.for_consumer(
        yaml.safe_load(Path(snakemake.input.charges).read_text(encoding="utf-8")), consumer
    )
    # Hourly from the first hour of the start date to the last of the end date,
    # as the market and capacity-factor series run.
    start = pd.Timestamp(snakemake.wildcards.start_date)
    end = pd.Timestamp(snakemake.wildcards.end_date) + pd.Timedelta(hours=23)
    index = pd.date_range(start, end, freq="h")

    table, metadata = _tariff.charges_frame(charges, index)
    hourly = metadata["hourly_fee"]
    log.info(f"{area}/{consumer}: {hourly['eur_per_mwh']} EUR/MWh on every imported MWh "
             f"({', '.join(hourly['components']) or 'none'}), {len(index)} hours, from {charges['source']}")
    if hourly["eur_per_mwh_by_period"]:
        log.info(f"{area}: on top by tariff period, EUR/MWh: {hourly['eur_per_mwh_by_period']}")
    if _tariff.PERIOD_COLUMN in table:
        counts = table[_tariff.PERIOD_COLUMN].value_counts().sort_index()
        log.info(f"{area}: hours by tariff period: {counts.to_dict()}")
    if _tariff.OFFPEAK_COLUMN in table:
        weights = table[_tariff.OFFPEAK_COLUMN]
        log.info(f"{area}: {int((weights > 0).sum())} of {len(index)} hours off-peak; a flat load "
                 f"would count {weights.mean():.1%} off-peak")
    for regime in metadata["grid"]["regimes"] or []:
        log.info(f"  {regime['name']}: {regime['capacity_eur_per_mw_per_year']} EUR/MW/yr, "
                 f"{regime['energy_eur_per_mwh']} EUR/MWh on top, {regime['fixed_eur_per_year']} EUR/yr")
        for key, what in (("capacity_by_period_eur_per_mw_per_year", "EUR/MW/yr on the power contracted"),
                          ("energy_by_period_eur_per_mwh", "EUR/MWh on top")):
            if regime.get(key):
                log.info(f"    by period, {what}: {regime[key]}")
        if regime.get(_tariff.PRICE_SHARE) or regime.get(_tariff.PRICE_SHARE_BY_PERIOD):
            log.info(f"    share of the price: {regime[_tariff.PRICE_SHARE]} + by period "
                     f"{regime[_tariff.PRICE_SHARE_BY_PERIOD]}")
        for floor in regime.get("floors") or []:
            log.info(f"    floor: {floor['name']} at least {floor[_tariff.MIN_EUR_PER_MWH]} EUR/MWh imported")

    out = Path(snakemake.output[0])
    out.parent.mkdir(parents=True, exist_ok=True)
    _tariff.write_charges_parquet(out, table, metadata)


if __name__ == "__main__":
    main()
