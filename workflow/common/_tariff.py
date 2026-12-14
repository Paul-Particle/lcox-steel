"""Turn one country's electricity-charges workbook into what the model prices.

The workbook (data/electricity_charges/{area}.xlsx) lists every charge on top
of the wholesale price, and its `model_variable` says what each is charged on:

* **the grid connection** — `fee_eur_per_mw_per_year`, `fee_eur_per_mwh`,
  `fee_eur_per_year` and `multiplier` rows. They exist only where the run buys
  grid power, and they become the regimes below, which the solve tries.
* **consumption** — `consumption_eur_per_mwh` rows, on every MWh the plant's
  processes draw, own renewables included (the Industriestrompreis, the
  Strompreiskompensation; they are negative because they are subsidies). They
  apply to every national run in the area, with a grid or without, and are part
  of the optimisation (see scripts/solve/national_fees.py). They are charged on
  what the processes draw, not on what the battery cycles, so storing and
  losing energy earns no subsidy. Rows sharing a `one_of` param exclude each
  other; the cheaper for the plant is kept.

A grid bill depends on the plant's utilisation hours h = E / p_nom and its
annual energy E. Tariffs define h as annual import over peak import; p_nom of
the grid import stands in for the peak because every MW of it is charged, so
the optimum builds no more than its highest hourly import. Billing peaks are
15-minute averages, so the hourly model reads h slightly high. A tariff that
measures h against a longer average (FRA: the highest 24-hour rolling average
of the import) says so in its settings sheet's `utilisation_window_h`; the
solve then bounds h by that average instead of p_nom (see
scripts/solve/national_fees.py, `add_regime_bounds`). Neither h nor E
is known before the solve, and h is a ratio of two decision variables, so a
plain LP cannot price it directly. Instead the tariff is cut into regimes:
within each, the bill is linear,

    bill = capacity · p_nom + energy · E + fixed,

and valid only while h_min ≤ h ≤ h_max and e_min ≤ E ≤ e_max. The solve runs
once per regime with those bounds as linear constraints and keeps the cheapest
(see scripts/solve/national_fees.py). This leads to several LPs for one
scenario and more computational effort.

Where the regimes come from, in the tariff sheet's terms:

* **h bands** — rate rows with `h_min`/`h_max` (the Leistungspreis and
  Arbeitspreis below and above 2500 h). Their boundaries cut [0, ∞) into base
  bands; a rate row without h bounds applies in every band.
* **tiers** — rate rows with `tier_from_mwh`/`tier_to_mwh`, where only the
  energy inside the tier pays that rate (KWKG, offshore, §19 surcharges). Within
  tier k the bill is r_k·E + Σ_{i<k} r_i·width_i − r_k·from_k, so each tier
  boundary cuts E into segments with their own energy rate and fixed offset.
  A grid run is assumed to build a connection and import at least 1 GWh a
  year through it (`ASSUMED_MIN_ANNUAL_IMPORT_MWH`), so every regime holds
  from 1 GWh: the segments below it get no regime of their own, which reduces
  the number of solves per scenario, and the first GWh's higher rate is exact
  in the fixed term of the others. The case of a plant on its own renewables
  with no connection at all is not lost: it is the RES-only scenario of the
  same route, technology and site.
* **multipliers** — discount rows (§19 StromNEV, the French TURPE reduction)
  with their own h range and `e_min_mwh`, scaling the components named in
  `applies_to`: rates and €/yr rows alike (the TURPE reduction also lowers the
  metering and customer management fees). The workbook lists every component
  a discount scales; a group name is not enough. Each adds regimes next to the
  base bands rather than replacing them. A discount may overlap its base band
  because the cheapest regime wins; that is why multipliers above 1 are
  refused. A discount that holds in the whole of its base regime's box (ESP's
  cargos discount from 1 GWh, the import every regime assumes) replaces it,
  as the base regime could never win.
* **off-peak share** — a discount may also hold only for a range of the
  plant's off-peak share, its `offpeak_min`/`offpeak_max` (the French TURPE
  reduction for anti-cyclical sites: one factor from 44 % off-peak, another
  from 40 to 44 % with at least 500 GWh). The share is the import in off-peak
  hours over all the import, each hour counted at its weight in the
  workbook's `offpeak_periods` sheet (see read_offpeak_calendar). France counts the
  low season's off-peak hours (Apr–Oct) in full and the high season's by
  half: its off-peak rate is (off-peak energy + low-season off-peak energy)
  / (2 × energy). The share is a ratio of two sums of the same hourly import,
  so the solve puts its bounds in multiplied out, as linear constraints, as
  it does h's. The law averages the rate over two of the last three years and
  rounds it up to the thousandth; here it is the run's own period, unrounded.
* **shares** — `percent_of` rows, a percentage of the components named in
  `applies_to`, as they stand in each regime after its discount (the French
  CTA: 5 % of the metering, customer management and second-feed fees after
  the TURPE reduction). A share takes the shape of what it is a share of: of a
  €/yr fee it is €/yr, of a rate it is a rate. `wholesale` in applies_to is
  the market price of each hour, which only the solve knows: a share of it is
  a fraction of each hour's price on the import (ESP's network losses, 1.5–
  1.7 % by period), applied in the solve (scripts/solve/national_fees.py,
  `regime_price_share`). A share may name no other share but one of the price
  alone, which is worked out first: ESP's excise is 0.77 % of the price, the
  losses and the tariff's components.

* **tariff periods** — rate rows with a `period` (ESP's P1–P6), the hours of
  which the workbook's `periods` sheet gives (see read_period_calendar). So
  far only €/MWh rows may name one: a component then has one rate per
  period, charged on the import in that period's hours. That is linear in the
  hourly import, so it cuts no regime: a regime carries the rates by period
  next to its flat €/MWh (`energy_by_period`), a discount scales them and a
  share of them is a rate by period too. Where a component's rates by period
  are the same in every regime (ESP's peajes energy rates), they go into the
  parquet's hourly fee column, each hour at its period's rate; where a
  discount makes them differ (ESP's cargos energy rates), they stay in the
  regimes and the solve prices each hour from the parquet's period column.
  A €/MW/yr row may name a period too (ESP's peajes and cargos power rates):
  it is charged on the power the plant contracts for that period, which the
  solve chooses (scripts/solve/national_fees.py, `add_contracted_power`). The
  settings sheet's `contracted_power_order` says how the contracted powers
  rise, P1 ≤ P2 ≤ … ≤ P6 for ESP; the last is the connection's size p_nom,
  as it bounds every hour's import, and each other period's is a variable
  of its own that bounds the import in that period's hours.

What stays out of the regimes:

* **connection costs** — `connection_capex_eur_per_mw` and `connection_capex_eur`
  rows, paid once when the connection is built and the same whichever regime
  bills it. They replace the config's `grid.connection_capex_eur_per_mw`; the
  solve annualises both over the config's `grid.connection_financing_period`
  (see scripts/solve/national_fees.py). The part per MW sizes the connection.
  The fixed one-off sum is owed for building a connection at all, a yes/no
  decision an LP could only price with a binary variable; as every grid run of
  a workbook area builds one (see the tiers above), it is a constant instead,
  which the solve adds to every regime's cost.
* **the capacity tax** — `peak_import_eur_per_mw_per_year` rows (FRA's
  capacity_tax): a rate on the plant's reference power, its average import
  over the peak hours of the year's peak days (the workbook's `peak_periods`
  sheet, see read_peak_calendar). No discount scales it, so it is the same in
  every regime. The peak days are chosen from the run's prices, so the solve
  picks them (`capacity_peak_hours`); with the days fixed, an average over
  fixed hours is linear in the import, and the tax is exactly a €/MWh on the
  import in those hours: rate / number of peak hours.

The workbook's own sheets compute the values; pandas reads the values Excel
cached on its last save, so the workbook has to be saved by Excel.
"""

from __future__ import annotations

import datetime
import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

# The values of the tariff sheet's `model_variable` column: what a row is
# charged on.
CAPACITY = "fee_eur_per_mw_per_year"  # per MW of the connection's peak (Leistungspreis)
ENERGY = "fee_eur_per_mwh"  # per MWh imported (Arbeitspreis, surcharges, taxes)
FIXED = "fee_eur_per_year"  # per year, whatever the plant does (metering)
MULTIPLIER = "multiplier"  # a factor on other rows (the §19 discount, the TURPE reduction)
PERCENT_OF = "percent_of"  # a percentage of other rows, after any discount (the French CTA)
CONSUMPTION = "consumption_eur_per_mwh"  # per MWh consumed, own renewables included
PEAK_IMPORT = "peak_import_eur_per_mw_per_year"  # per MW imported on average in the peak hours (the French capacity tax)
CONNECTION = ("connection_capex_eur", "connection_capex_eur_per_mw")  # paid once for the connection
# The key a component's €/MWh by tariff period sits under, in a regime and in the hourly fee.
BY_PERIOD = "energy_eur_per_mwh_by_period"
CAPACITY_BY_PERIOD = "capacity_eur_per_mw_per_year_by_period"
# The reserved name a `percent_of` row's applies_to may give for the market
# price of each hour, which the solve knows and the tariff does not (ESP: the
# network losses are 1.5–1.7 % of it, and the excise's base includes it).
WHOLESALE = "wholesale"
# The keys a share of the price sits under: a fraction of each hour's market
# price, flat and by tariff period.
PRICE_SHARE, PRICE_SHARE_BY_PERIOD = "price_share", "price_share_by_period"

# The unit the `unit` column must give for each model_variable. A check, not a
# conversion: the workbook converts to these units itself, and a row in any
# other unit (ct/kWh where EUR/MWh is expected) stops the rule rather than be
# read ten times too small. A model_variable missing here is refused as unknown.
UNITS = {
    CAPACITY: "EUR/MW/yr",
    ENERGY: "EUR/MWh",
    FIXED: "EUR/yr",
    MULTIPLIER: "factor",
    PERCENT_OF: "percent",
    CONSUMPTION: "EUR/MWh",
    PEAK_IMPORT: "EUR/MW/yr",
    "connection_capex_eur": "EUR",
    "connection_capex_eur_per_mw": "EUR/MW",
}
# What the `period` column can hold a rate for so far: a €/MWh, charged on the
# import in that period's hours (see read_period_calendar), and a €/MW/yr,
# charged on the power contracted for that period. A row of any other
# model_variable that fills it is refused rather than read as if its time
# window were not there; ESP's losses by period wait for it.
PERIOD_VARIABLES = (ENERGY, CAPACITY)
# The calendar sheets (see read_offpeak_calendar, read_peak_calendar,
# read_period_calendar). The day types a period row may name: a public holiday
# is a holiday whatever weekday it falls on, any other Saturday or Sunday a
# weekend, every other day a weekday.
OFFPEAK_PERIODS_SHEET, PEAK_PERIODS_SHEET, PERIODS_SHEET = "offpeak_periods", "peak_periods", "periods"
HOLIDAYS_SHEET, SETTINGS_SHEET = "holidays", "settings"
DAYTYPES = ("weekday", "weekend", "holiday")
# The keys the `params` column may hold (see _parse_params). `min_eur_per_mwh`
# is a floor: what a discount leaves of its components, or what a share comes
# to, is at least this per MWh imported (ESP: 0.5 €/MWh on the cargos after
# the electro-intensive discount, and on the steel excise).
MIN_EUR_PER_MWH = "min_eur_per_mwh"
# On a discount with a floor: the share of its components' undiscounted cost
# that is eligible, which the floor is on (ESP: 60.25 % of the cargos; the
# beneficiary may not bear less than 0.5 €/MWh of the eligible costs, and pays
# the rest in full on top).
ELIGIBLE_SHARE = "eligible_share"
# On a discount: it is a grant paid after the bill, so the shares are charged
# on the bill, its components undiscounted (ESP: the excise on the full cargos).
GRANT = "grant"
KNOWN_PARAMS = ("one_of", MIN_EUR_PER_MWH, ELIGIBLE_SHARE, GRANT)

INF = math.inf
# What a grid run is assumed to import a year at least, through a connection it
# always builds. Every regime holds from here (see build_regimes).
ASSUMED_MIN_ANNUAL_IMPORT_MWH = 1_000.0


@dataclass
class Regime:
    """One linear piece of the bill and the (h, E) box it holds in."""

    name: str
    h_min: float
    h_max: float
    e_min_mwh: float
    e_max_mwh: float
    # The off-peak share the regime holds for (0–1); open unless a discount sets it.
    offpeak_min: float = 0.0
    offpeak_max: float = INF
    capacity_eur_per_mw_per_year: float = 0.0
    energy_eur_per_mwh: float = 0.0
    fixed_eur_per_year: float = 0.0
    # €/MWh on the import in each tariff period's hours, on top of energy_eur_per_mwh
    # (ESP's peajes and cargos energy rates: P1 to P6); empty for a tariff without periods.
    energy_by_period: dict = field(default_factory=dict)
    # €/MW/yr on the power contracted for each tariff period (ESP's peajes and
    # cargos power rates), on top of capacity_eur_per_mw_per_year, which is on p_nom.
    capacity_by_period: dict = field(default_factory=dict)
    # A fraction of each hour's market price on the import, flat and by tariff
    # period (ESP's network losses and the excise on the price and the losses).
    price_share: float = 0.0
    price_share_by_period: dict = field(default_factory=dict)
    components: dict = field(default_factory=dict)
    # Floors on what some components come to a year, at least min_eur_per_mwh
    # × the import (`min_eur_per_mwh` params): each {"name", "components",
    # "min_eur_per_mwh", "floored_share", "surcharges"}, a discount's before a
    # share's. The floor is on `floored_share` of what the components cost as
    # charged (1, or for a discount with an eligible_share the eligible part it
    # leaves). The solve tops a component up to its floor
    # (scripts/solve/national_fees.py, `add_floors`); `surcharges` are the
    # shares charged on that top-up as well, none where the discount is a grant.
    floors: list = field(default_factory=list)

    def add(self, component: str, capacity=0.0, energy=0.0, fixed=0.0, by_period=None,
            capacity_by_period=None, price_share=0.0, price_share_by_period=None) -> None:
        """Add one component's rates to the regime.

        The totals are what the solve prices; `components` keeps the same
        numbers by component, for the report's list of charges. Both grow
        together here, so the components always add up to the totals.
        `by_period` is a €/MWh for each period the component names,
        `capacity_by_period` a €/MW/yr; `price_share` a fraction of each
        hour's market price, `price_share_by_period` one by period.
        """
        self.capacity_eur_per_mw_per_year += capacity
        self.energy_eur_per_mwh += energy
        self.fixed_eur_per_year += fixed
        entry = self.components.setdefault(
            component,
            {"capacity_eur_per_mw_per_year": 0.0, "energy_eur_per_mwh": 0.0, "fixed_eur_per_year": 0.0},
        )
        entry["capacity_eur_per_mw_per_year"] += capacity
        entry["energy_eur_per_mwh"] += energy
        entry["fixed_eur_per_year"] += fixed
        if price_share:
            self.price_share += price_share
            entry[PRICE_SHARE] = entry.get(PRICE_SHARE, 0.0) + price_share
        for total, key, rates in ((self.energy_by_period, BY_PERIOD, by_period),
                                  (self.capacity_by_period, CAPACITY_BY_PERIOD, capacity_by_period),
                                  (self.price_share_by_period, PRICE_SHARE_BY_PERIOD, price_share_by_period)):
            for period, rate in (rates or {}).items():
                total[period] = total.get(period, 0.0) + rate
                own = entry.setdefault(key, {})
                own[period] = own.get(period, 0.0) + rate

    def to_dict(self) -> dict:
        # Drop components that add nothing, so the YAML shows what is billed. A
        # component's rates by period are kept whole when any is not zero (ESP's
        # capacity payments charge nothing in P6, and say so).
        def billed(value) -> bool:
            return any(rate != 0.0 for rate in value.values()) if isinstance(value, dict) else value != 0.0

        def number(key, value):
            return _share(value) if key in (PRICE_SHARE, PRICE_SHARE_BY_PERIOD) else _num(value)

        components = {
            name: {key: ({period: number(key, rate) for period, rate in value.items()} if isinstance(value, dict)
                         else number(key, value))
                   for key, value in parts.items() if billed(value)}
            for name, parts in self.components.items()
            if any(billed(value) for value in parts.values())
        }
        return {
            "name": self.name,
            "h_min": _num(self.h_min),
            "h_max": _num(self.h_max),
            "e_min_mwh": _num(self.e_min_mwh),
            "e_max_mwh": _num(self.e_max_mwh),
            "offpeak_min": _num(self.offpeak_min),
            "offpeak_max": _num(self.offpeak_max),
            "capacity_eur_per_mw_per_year": _num(self.capacity_eur_per_mw_per_year),
            "energy_eur_per_mwh": _num(self.energy_eur_per_mwh),
            "fixed_eur_per_year": _num(self.fixed_eur_per_year),
            "energy_by_period_eur_per_mwh": {period: _num(rate) for period, rate in self.energy_by_period.items()},
            "capacity_by_period_eur_per_mw_per_year": {period: _num(rate)
                                                       for period, rate in self.capacity_by_period.items()},
            "floors": [dict(floor) for floor in self.floors],
            PRICE_SHARE: _share(self.price_share),
            PRICE_SHARE_BY_PERIOD: {period: _share(rate) for period, rate in self.price_share_by_period.items()},
            "components": components,
        }


def _num(value: float):
    """A float for the YAML, with an open bound as null."""
    if value == INF:
        return None
    value = float(value)
    return int(value) if value.is_integer() else round(value, 6)


def _share(value: float) -> float:
    """A fraction of the price for the YAML: finer than _num's 6 decimals, as
    the excise on the losses (0.77 % of 1.6 %) is a share of 0.000123."""
    return round(float(value), 12)


def _bound(value, default: float) -> float:
    """A bound from a workbook cell, `default` where the cell is empty.

    The caller says what empty means: every lower bound (h_min, e_min_mwh,
    tier_from_mwh) is read with 0 and every upper bound with INF, so an empty
    cell is no limit.
    """
    return default if pd.isna(value) else float(value)


def _parse_params(text) -> dict:
    """The `params` cell as a dict: "one_of=ets_or_isp" → {"one_of": "ets_or_isp"}.

    Several params are separated by ";"; an unknown key stops the rule.
    """
    if pd.isna(text) or not str(text).strip():
        return {}
    params = {}
    for item in str(text).split(";"):
        key, _, value = item.partition("=")
        key, value = key.strip(), value.strip()
        if key not in KNOWN_PARAMS:
            raise ValueError(f"unknown param {key!r} in {text!r}; known: {KNOWN_PARAMS}")
        params[key] = value
    return params


def _applies_to(text) -> list[str]:
    """The `applies_to` cell as names: "power_fee, electricity_fee" → ["power_fee", "electricity_fee"]."""
    if pd.isna(text):
        return []
    return [name.strip() for name in str(text).split(",") if name.strip()]


def _of_price_only(text) -> bool:
    """Whether an applies_to cell names the market price alone: a share of the
    price (ESP's network losses), which every other share may name in turn."""
    return _applies_to(text) == [WHOLESALE]


def read_workbook(path: Path) -> pd.DataFrame:
    """The tariff sheet. The calendar sheets are read by read_offpeak_calendar and
    read_peak_calendar; the others only compute the tariff sheet's values."""
    return pd.read_excel(path, sheet_name="tariff").dropna(how="all")


def _months(text, source: str) -> list[int]:
    """The `months` cell as month numbers: "1-3, 11-12" → [1, 2, 3, 11, 12]; empty is every month."""
    if pd.isna(text) or not str(text).strip():
        return list(range(1, 13))
    # Excel reads a typed "4-10" as 4 October unless the cell is formatted as
    # text, and the sheet then holds a date.
    if isinstance(text, (pd.Timestamp, datetime.date)):
        raise ValueError(f"{source}: a months cell holds the date {text:%Y-%m-%d}, which Excel made of a "
                         f"range like '{text.day}-{text.month}'; format the cell as text and type the range again")
    months = []
    for item in str(text).split(","):
        first, _, last = item.strip().partition("-")
        months += range(int(first), int(last or first) + 1)
    if not set(months) <= set(range(1, 13)):
        raise ValueError(f"{source}: months {text!r} name a month outside 1–12")
    return sorted(set(months))


def _clock(sheets: dict, sheet: str, source: str) -> dict:
    """What every calendar sheet shares: the `settings` sheet's timezone, the
    clock its hours are in, and the `holidays` sheet's public holidays."""
    settings = sheets.get(SETTINGS_SHEET)
    timezone = None
    if settings is not None:
        found = settings.loc[settings["name"] == "timezone", "value"]
        timezone = found.iloc[0] if not found.empty else None
    if not isinstance(timezone, str) or not timezone.strip():
        raise ValueError(f"{source}: the {sheet} sheet needs the settings sheet's timezone, the clock its hours are in")
    holidays = sheets.get(HOLIDAYS_SHEET)
    dates = [] if holidays is None else sorted(
        pd.to_datetime(holidays["date"].dropna()).dt.strftime("%Y-%m-%d").unique())
    return {"timezone": timezone.strip(), "holidays": dates}


def _hours(row, sheet: str, label: str, source: str) -> dict:
    """One calendar row's months, day types and local hours (hour_from ≤ hour < hour_to)."""
    daytypes = [name.strip() for name in str(row.daytypes).split("|")]
    unknown = set(daytypes) - set(DAYTYPES)
    if unknown:
        raise ValueError(f"{source}: {sheet} row {label} names unknown day types {sorted(unknown)}; known: {DAYTYPES}")
    hour_from, hour_to = int(row.hour_from), int(row.hour_to)
    if not 0 <= hour_from < hour_to <= 24:
        raise ValueError(f"{source}: {sheet} row {label} runs from {hour_from} to {hour_to} h, not within 0–24")
    return {"months": _months(row.months, source), "daytypes": daytypes, "hour_from": hour_from, "hour_to": hour_to}


def _calendar_rows(sheets: dict, sheet: str) -> pd.DataFrame | None:
    """A calendar sheet's rows, or None where the workbook has no such sheet or leaves it empty."""
    if sheet not in sheets:
        return None
    rows = sheets[sheet].dropna(how="all")
    return None if rows.empty else rows


def read_offpeak_calendar(path: Path, sheets: dict | None = None) -> dict | None:
    """The workbook's off-peak calendar, or None for a workbook without one.

    The `offpeak_periods` sheet cuts every hour of the year into periods, each
    row one stretch of local clock hours (hour_from ≤ hour < hour_to) on some
    months and day types, with the weight its import counts at in the off-peak
    share (`offpeak_weight`; 0 for the hours that are not off-peak). FRA:
    offpeak_high at 0.5, offpeak_low at 1, day at 0. The `holidays` sheet lists
    the public holidays, which are their own day type; the `settings` sheet's
    `timezone` the clock the hours are in.

    A workbook whose tariff periods are its off-peak hours gives the weights
    in its `periods` sheet instead, in an `offpeak_weight` column: ESP's
    cargos discount needs at least 46 % of the consumption in P6, so P6 weighs
    1 and P1–P5 weigh 0. A workbook giving weights in both sheets is refused,
    as it would be unclear which count.
    """
    source = str(path)
    sheets = sheets if sheets is not None else pd.read_excel(path, sheet_name=None)
    periods = _calendar_rows(sheets, OFFPEAK_PERIODS_SHEET)
    sheet = OFFPEAK_PERIODS_SHEET
    tariff_periods = _calendar_rows(sheets, PERIODS_SHEET)
    weighted = tariff_periods is not None and "offpeak_weight" in tariff_periods \
        and tariff_periods["offpeak_weight"].notna().any()
    if weighted:
        if periods is not None:
            raise ValueError(f"{source}: both the {OFFPEAK_PERIODS_SHEET} and the {PERIODS_SHEET} sheet give "
                             f"offpeak_weight; give them in one")
        periods, sheet = tariff_periods, PERIODS_SHEET
    if periods is None:
        return None
    rows = []
    for row in periods.itertuples():
        if pd.isna(row.offpeak_weight):
            raise ValueError(f"{source}: period {row.period!r} of the {sheet} sheet has no offpeak_weight "
                             f"(0 for hours that are not off-peak)")
        rows.append({"period": str(row.period).strip(), **_hours(row, sheet, repr(row.period), source),
                     "offpeak_weight": float(row.offpeak_weight)})
    return {**_clock(sheets, sheet, source), "periods": rows}


def read_peak_calendar(path: Path, sheets: dict | None = None) -> dict | None:
    """The workbook's peak calendar for the capacity tax, or None for a workbook without a `peak_periods` sheet.

    Each row of the `peak_periods` sheet is one stretch of local clock hours
    (hour_from ≤ hour < hour_to) on some months and day types in which a peak
    day's peak hours lie, and `peak_days` how many days of those months are
    peak days. Rows with the same months make one season and must give the same
    number. FRA: 7–10 h and 17–20 h on weekdays, 16 days in Jan–Mar and 6 in
    Nov–Dec. Which days they are is chosen from the run's prices (see
    `capacity_peak_hours`). The clock and the holidays are the off-peak
    calendar's (`settings`, `holidays`).
    """
    source = str(path)
    sheets = sheets if sheets is not None else pd.read_excel(path, sheet_name=None)
    periods = _calendar_rows(sheets, PEAK_PERIODS_SHEET)
    if periods is None:
        return None
    seasons: dict[tuple, dict] = {}
    for number, row in enumerate(periods.itertuples(), start=1):
        if pd.isna(row.peak_days) or int(row.peak_days) != row.peak_days or row.peak_days < 1:
            raise ValueError(f"{source}: {PEAK_PERIODS_SHEET} row {number} needs peak_days, a whole number of days")
        hours = _hours(row, PEAK_PERIODS_SHEET, str(number), source)
        season = seasons.setdefault(tuple(hours["months"]), {"months": hours["months"],
                                                             "peak_days": int(row.peak_days), "hours": []})
        if season["peak_days"] != int(row.peak_days):
            raise ValueError(f"{source}: the {PEAK_PERIODS_SHEET} rows for months {hours['months']} "
                             f"give different peak_days ({season['peak_days']} and {int(row.peak_days)})")
        season["hours"].append({key: hours[key] for key in ("daytypes", "hour_from", "hour_to")})
    return {**_clock(sheets, PEAK_PERIODS_SHEET, source), "seasons": list(seasons.values())}


def _local_days(calendar: dict, index: pd.DatetimeIndex, source: str) -> tuple[pd.DatetimeIndex, pd.Series]:
    """Each hour of `index` on the calendar's local clock, and its day type.

    `index` is the model's: hourly and UTC-naive. A public holiday is a holiday
    whatever weekday it falls on, any other Saturday or Sunday a weekend.
    Every year of the run must have a holiday listed, as every year has some:
    a year without is a holidays sheet that does not reach it, which would read
    its holidays as weekdays. The run's years are those of its UTC hours; the
    hours that spill into the next local year at the run's end (23 h UTC on 31
    December is 0 h on 1 January in Paris) are read with that year's holidays
    where the sheet lists them, and as ordinary days where not.
    """
    local = index.tz_localize("UTC").tz_convert(calendar["timezone"])
    holidays = set(calendar["holidays"])
    covered = {date[:4] for date in holidays}
    missing = sorted({str(year) for year in index.year} - covered)
    if missing:
        raise ValueError(f"{source}: the holidays sheet lists no holiday in {missing}, "
                         f"which the run's hours reach; add that year's public holidays")
    daytype = pd.Series("weekday", index=index)
    daytype[local.dayofweek >= 5] = "weekend"
    daytype[local.strftime("%Y-%m-%d").isin(holidays)] = "holiday"
    return local, daytype


def _in(hours: dict, local: pd.DatetimeIndex, daytype: pd.Series, months) -> np.ndarray:
    """Which hours a calendar row holds: its months, its day types, its stretch of the clock."""
    return (local.month.isin(months) & daytype.isin(hours["daytypes"]).to_numpy()
            & (local.hour >= hours["hour_from"]) & (local.hour < hours["hour_to"]))


def _row_of_each_hour(calendar: dict, index: pd.DatetimeIndex, sheet: str, source: str) -> np.ndarray:
    """For each hour of `index`, the position of the one calendar row it falls in.

    Each hour is read on the calendar's local clock (Paris for FRA, Madrid for
    ESP, with their daylight saving; see `_local_days`) and must fall in
    exactly one row of the sheet; a gap or an overlap stops the rule rather
    than count an hour wrong.
    """
    local, daytype = _local_days(calendar, index, source)
    position = np.full(len(index), -1)
    matches = np.zeros(len(index), dtype=int)
    for number, row in enumerate(calendar["periods"]):
        hit = _in(row, local, daytype, row["months"])
        position[hit] = number
        matches[hit] += 1
    for wrong, what in ((matches == 0, "no period"), (matches >= 2, "more than one period")):
        if wrong.any():
            first = local[int(np.argmax(wrong))]
            raise ValueError(f"{source}: {int(wrong.sum())} hours fall in {what} of the {sheet} sheet, "
                             f"the first {first:%Y-%m-%d %H:%M} local time")
    return position


def offpeak_weights(calendar: dict, index: pd.DatetimeIndex, source: str = "") -> pd.Series:
    """The weight each hour of `index` counts at in the off-peak share."""
    position = _row_of_each_hour(calendar, index, OFFPEAK_PERIODS_SHEET, source)
    weights = np.array([row["offpeak_weight"] for row in calendar["periods"]])
    return pd.Series(weights[position], index=index).rename_axis("time")


def read_period_calendar(path: Path, sheets: dict | None = None) -> dict | None:
    """The workbook's tariff periods, or None for a workbook without a `periods` sheet.

    The `periods` sheet cuts every hour of the year into the tariff's periods,
    each row one stretch of local clock hours (hour_from ≤ hour < hour_to) on
    some months and day types, and `period` the name the tariff sheet's rows
    give their rates for. ESP: P1 (dearest) to P6, six seasons of weekdays,
    weekends and national holidays in P6. The clock and the holidays are the
    `settings` and `holidays` sheets'.
    """
    source = str(path)
    sheets = sheets if sheets is not None else pd.read_excel(path, sheet_name=None)
    periods = _calendar_rows(sheets, PERIODS_SHEET)
    if periods is None:
        return None
    rows = []
    for row in periods.itertuples():
        if pd.isna(row.period) or not str(row.period).strip():
            raise ValueError(f"{source}: a row of the {PERIODS_SHEET} sheet names no period")
        name = str(row.period).strip()
        rows.append({"period": name, **_hours(row, PERIODS_SHEET, repr(name), source)})
    return {**_clock(sheets, PERIODS_SHEET, source), "periods": rows}


def period_labels(calendar: dict, index: pd.DatetimeIndex, source: str = "") -> pd.Series:
    """The tariff period each hour of `index` falls in (ESP: P1 to P6)."""
    position = _row_of_each_hour(calendar, index, PERIODS_SHEET, source)
    names = np.array([row["period"] for row in calendar["periods"]], dtype=object)
    return pd.Series(names[position], index=index, dtype=object).rename_axis("time")


def capacity_peak_hours(calendar: dict, price: pd.Series, source: str = "") -> pd.Series:
    """Which hours of the run are the capacity tax's peak hours: True in them.

    In each season, the days whose peak hours (the season's rows, on the local
    clock) have the highest mean price, as many as its peak_days. France's
    grid operator signals the peak days a day ahead by the expected strain on
    the system; under the model's perfect foresight the price stands in for
    it, as in elec-cost. Both of a winter's seasons are taken from the run's
    own year (Jan–Mar and Nov–Dec of the same calendar year), not from one
    November-to-March delivery period. A season with fewer candidate days in
    the run than it needs stops the solve rather than charge the tax on too
    few hours.
    """
    local, daytype = _local_days(calendar, price.index, source)
    dates = pd.Series(local.strftime("%Y-%m-%d"), index=price.index)
    peak = pd.Series(False, index=price.index)
    for season in calendar["seasons"]:
        candidate = np.zeros(len(price), dtype=bool)
        for hours in season["hours"]:
            candidate |= _in(hours, local, daytype, season["months"])
        days = price[candidate].groupby(dates[candidate]).mean()
        if len(days) < season["peak_days"]:
            raise ValueError(f"{source}: months {season['months']} need {season['peak_days']} capacity peak days, "
                             f"but the run's hours hold only {len(days)} candidate days")
        chosen = days.nlargest(season["peak_days"]).index
        peak |= candidate & dates.isin(chosen).to_numpy()
    return peak


def _select_rows(tariff: pd.DataFrame, consumer: str, source: str) -> pd.DataFrame:
    """The rows that bill this consumer, checked for what the regimes can express."""
    missing_values = tariff[tariff["value"].isna()]
    if not missing_values.empty:
        raise ValueError(
            f"{source}: rows {list(missing_values['component'])} have no cached value — "
            f"open the workbook in Excel and save it so its formulas are evaluated"
        )
    # A row with no consumer bills everyone; a row that names one bills only it.
    # For iron_steel: every unnamed row, its own Stromsteuer (0) and §19 surcharge
    # (0.25); standard's Stromsteuer and §19 surcharge are left out.
    rows = tariff[tariff["consumer"].isna() | (tariff["consumer"] == consumer)].copy()

    # Each check stops the rule with what is wrong, rather than let a row be
    # priced wrong or dropped without a word.
    unknown = set(rows["model_variable"]) - set(UNITS)
    if unknown:
        raise ValueError(f"{source}: unknown model_variable {sorted(unknown)}; known: {sorted(UNITS)}")
    for row in rows.itertuples():
        if row.unit != UNITS[row.model_variable]:
            raise ValueError(
                f"{source}: {row.component} is a {row.model_variable} in {row.unit!r}, "
                f"expected {UNITS[row.model_variable]!r}"
            )
    if "period" not in rows:
        rows["period"] = math.nan
    rows["period"] = rows["period"].map(lambda value: value if pd.isna(value) else str(value).strip())
    # A share of the price alone may name a period too: ESP's network losses,
    # a percentage of each hour's price that differs by period.
    of_price = (rows["model_variable"] == PERCENT_OF) & rows["applies_to"].map(_of_price_only) \
        if "applies_to" in rows else pd.Series(False, index=rows.index)
    timed = rows[rows["period"].notna() & ~rows["model_variable"].isin(PERIOD_VARIABLES) & ~of_price]
    if not timed.empty:
        raise NotImplementedError(
            f"{source}: a period on {sorted(set(timed['component']))} "
            f"({', '.join(sorted(set(timed['model_variable'])))}) is not modelled yet; "
            f"only {', '.join(PERIOD_VARIABLES)} rows and shares of {WHOLESALE!r} alone may name one")

    rows["params"] = rows["params"].map(_parse_params) if "params" in rows else [{}] * len(rows)
    return rows


def _consumption(rows: pd.DataFrame) -> tuple[float, dict[str, float]]:
    """The €/MWh charged on consumption, and the rate of each component it came from."""
    charged = rows[rows["model_variable"] == CONSUMPTION]
    used = {}
    exclusive = {}
    for row in charged.itertuples():
        group = row.params.get("one_of")
        if group is None:
            used[row.component] = used.get(row.component, 0.0) + row.value
        else:
            exclusive.setdefault(group, []).append(row)
    for group_rows in exclusive.values():
        # The rows exclude each other and apply to the same MWh: the plant takes
        # whichever is cheaper for it, the most negative.
        best = min(group_rows, key=lambda row: row.value)
        used[best.component] = used.get(best.component, 0.0) + best.value
    return sum(used.values()), used


def _covers(row, lo: float, hi: float, lo_col: str, hi_col: str) -> bool:
    """Whether a row's range (its lo_col..hi_col cells) holds the whole of lo..hi.

    The Leistungspreis row of 2500 h and up covers the band 2500–∞ but not
    0–2500. The same for tiers, with the tier columns.
    """
    return _bound(getattr(row, lo_col), 0.0) <= lo and _bound(getattr(row, hi_col), INF) >= hi


def _breakpoints(rows: pd.DataFrame, lo_col: str, hi_col: str) -> list[tuple[float, float]]:
    """Every boundary the rows' ranges name, as neighbouring pairs from 0 to ∞.

    DEU's h bounds 0 and 2500 give [(0, 2500), (2500, ∞)]; its tier bounds,
    [(0, 1000), (1000, ∞)]. A third band in the workbook, at 5000 h, would
    give three pairs without a change here.
    """
    points = {0.0, INF}
    points |= {float(v) for v in rows[lo_col].dropna()}
    points |= {float(v) for v in rows[hi_col].dropna()}
    ordered = sorted(points)
    return list(zip(ordered[:-1], ordered[1:]))


def _component_terms(rows: pd.DataFrame, band, segment, source: str) -> dict:
    """capacity/energy/fixed of each rate component within one h band and E segment."""
    terms = {}
    for component, comp_rows in rows.groupby("component", sort=False):
        # The component's rows that hold in this band: the Leistungspreis keeps
        # one of its two, the KWKG surcharge (no h bounds) both its tiers.
        in_band = [row for row in comp_rows.itertuples() if _covers(row, *band, "h_min", "h_max")]
        if not in_band:
            raise ValueError(
                f"{source}: {component} has no rate for {band[0]:g}–{band[1]:g} h; "
                f"its h ranges must cover every hour band"
            )
        # A component with rates by tariff period (ESP's peajes: one row per
        # period) has one flat rate per period in the band, a €/MWh or a
        # €/MW/yr; a period it names no row for charges nothing. Its rows all
        # name a period, or none do, and all charge the same kind of rate.
        timed = [row for row in in_band if pd.notna(row.period)]
        if timed:
            if len(timed) != len(in_band):
                raise ValueError(f"{source}: {component} has rows with a period and rows without one")
            by_period = {}
            for row in timed:
                if pd.notna(row.tier_from_mwh) or pd.notna(row.tier_to_mwh):
                    raise NotImplementedError(f"{source}: {component} is tiered within a period, "
                                              f"which is not modelled yet")
                if row.period in by_period:
                    raise ValueError(f"{source}: {component} has more than one rate for period {row.period} "
                                     f"in {band[0]:g}–{band[1]:g} h")
                by_period[row.period] = row.value
            kinds = {row.model_variable for row in timed}
            if len(kinds) > 1:
                raise ValueError(f"{source}: {component}'s rows by period mix {sorted(kinds)}")
            terms[component] = {"capacity_by_period" if kinds == {CAPACITY} else "by_period": by_period}
            continue
        # A component is either one flat rate in the band, or a set of tiers.
        # Two flat rates in the same band would leave it unclear which applies.
        tiered = [row for row in in_band if pd.notna(row.tier_from_mwh) or pd.notna(row.tier_to_mwh)]
        flat = [row for row in in_band if row not in tiered]
        if tiered and flat or len(flat) > 1:
            raise ValueError(f"{source}: {component} has more than one rate for {band[0]:g}–{band[1]:g} h")
        if flat:
            row = flat[0]
            key = "capacity" if row.model_variable == CAPACITY else "energy"
            terms[component] = {key: row.value}
            continue

        # The tiers, checked to run from 0 to ∞ without a gap or an overlap.
        if any(row.model_variable != ENERGY for row in tiered):
            raise ValueError(f"{source}: {component} is tiered, which only an energy rate can be")
        tiers = sorted(tiered, key=lambda row: _bound(row.tier_from_mwh, 0.0))
        edge = 0.0
        for row in tiers:
            if _bound(row.tier_from_mwh, 0.0) != edge:
                raise ValueError(f"{source}: {component}'s tiers leave a gap or overlap at {edge:g} MWh")
            edge = _bound(row.tier_to_mwh, INF)
        if edge != INF:
            raise ValueError(f"{source}: {component}'s last tier must be open-ended")

        # The LP can price one €/MWh per regime, but a tiered charge has several:
        # the first MWh pay one rate, the ones above it another. Within the
        # segment, every MWh falls in the same tier, so the bill can be written
        # as that tier's rate on all the MWh plus a constant, which corrects for
        # the MWh below the tier having been priced at the wrong rate:
        #
        #     bill = rate · E + (what the earlier tiers cost in full − rate · start)
        #
        # KWKG above 1 GWh: 4.46 €/MWh on the first 1000 MWh, 0.669 above, so
        # 0.669 · E + (4.46 · 1000 − 0.669 · 1000) = 0.669 · E + 3,791 €/yr,
        # which at E = 5000 MWh is 7,136 €, as 4.46 · 1000 + 0.669 · 4000 is.
        # `current` is the tier the segment lies in, `start` where it begins, and
        # `below` what every tier before it charges in full.
        current = next(row for row in tiers if _covers(row, *segment, "tier_from_mwh", "tier_to_mwh"))
        start = _bound(current.tier_from_mwh, 0.0)
        below = sum(
            row.value * (_bound(row.tier_to_mwh, INF) - _bound(row.tier_from_mwh, 0.0))
            for row in tiers if _bound(row.tier_to_mwh, INF) <= start
        )
        terms[component] = {"energy": current.value, "fixed": below - current.value * start}
    return terms


def _label(prefix: str, lo: float, hi: float) -> str:
    """A range for a regime's name: ("h", 2500, ∞) → "h2500-", ("e", 0, 1000) → "e0-1000"."""
    return f"{prefix}{lo:g}-" + ("" if hi == INF else f"{hi:g}")


def build_regimes(rows: pd.DataFrame, source: str) -> list[Regime]:
    """Every regime of the selected rows. Unconditioned €/yr rows sit in each one's fixed term.

    A base regime for each h band (and energy segment, where a tier cuts
    one), then one more for each discount and band it overlaps. DEU: h0-2500,
    h2500- and the three §19 discounts.
    """
    # Four piles by what a row is charged on. The rates make the bands and the
    # bill; the €/yr rows go into every regime's fixed term; the multipliers add
    # the discount regimes; the shares are added last, on what the others came
    # to. Consumption and connection rows are in none of them: they are not part
    # of the grid bill (see _consumption, _connection). A sheet without the
    # off-peak columns holds no off-peak condition.
    for column in ("offpeak_min", "offpeak_max"):
        if column not in rows:
            rows = rows.assign(**{column: math.nan})
    conditions = ["h_min", "h_max", "e_min_mwh", "tier_from_mwh", "tier_to_mwh", "offpeak_min", "offpeak_max"]
    rates = rows[rows["model_variable"].isin([CAPACITY, ENERGY])]
    fixed_rows = rows[rows["model_variable"] == FIXED]
    multipliers = rows[rows["model_variable"] == MULTIPLIER]
    shares = rows[rows["model_variable"] == PERCENT_OF]
    # A share is a fraction: 44 % is 0.44. A 44 would hold for no plant at all
    # and its regime would never be solved feasibly, so it stops the rule here.
    for column in ("offpeak_min", "offpeak_max"):
        outside = rows[rows[column].notna() & ~rows[column].between(0.0, 1.0)]
        if not outside.empty:
            raise ValueError(f"{source}: {column} of {list(outside['component'])} must be a share "
                             f"between 0 and 1 (0.44 for 44 %)")
    # Only a discount holds for an off-peak range; a rate that did would cut the
    # base bands by it, which the regimes do not do yet.
    conditioned_rates = rates[rates[["offpeak_min", "offpeak_max"]].notna().any(axis=1)]
    if not conditioned_rates.empty:
        raise NotImplementedError(
            f"{source}: an offpeak_min/offpeak_max condition on a rate row ({list(conditioned_rates['component'])}) "
            f"is not modelled yet — only multipliers carry one"
        )
    conditioned_fixed = fixed_rows[fixed_rows[conditions].notna().any(axis=1)]
    if not conditioned_fixed.empty:
        raise NotImplementedError(f"{source}: conditions on €/yr rows {list(conditioned_fixed['component'])} are not modelled yet")
    # A share follows its components into every regime; it has no box of its own.
    conditioned_shares = shares[shares[conditions].notna().any(axis=1)]
    if not conditioned_shares.empty:
        raise NotImplementedError(f"{source}: conditions on percent_of rows {list(conditioned_shares['component'])} are not modelled yet")
    if rates["e_min_mwh"].notna().any():
        raise NotImplementedError(
            f"{source}: an e_min_mwh condition on a rate row ({list(rates.loc[rates['e_min_mwh'].notna(), 'component'])}) "
            f"is not modelled yet — only multipliers carry one"
        )
    # What a discount or a share may name: the components that make up the bill
    # before any share. A share of a share is not allowed, so the order in which
    # shares are added cannot change the bill.
    billed = set(rates["component"]) | set(fixed_rows["component"])
    # The one share a share may name: a share of the price alone (ESP's
    # losses), computed from the price before any other share, so the order
    # still cannot change the bill. A share may name the price itself too; a
    # discount may name neither.
    price_shares = shares[shares["applies_to"].map(_of_price_only).astype(bool)]
    other_shares = shares.drop(price_shares.index)
    of_price = set(price_shares["component"])
    if of_price & set(other_shares["component"]):
        raise ValueError(f"{source}: {sorted(of_price & set(other_shares['component']))} have rows that are a share "
                         f"of the price alone and rows that are not")
    for row in multipliers.itertuples():
        if not 0.0 <= row.value <= 1.0:
            raise ValueError(
                f"{source}: {row.component} multiplies by {row.value}; only discounts (0–1) are allowed, "
                f"because the cheapest regime is the one kept"
            )
    for row in pd.concat([multipliers, shares]).itertuples():
        names = _applies_to(row.applies_to)
        if not names:
            raise ValueError(f"{source}: {row.component} has no applies_to")
        known = billed if row.model_variable == MULTIPLIER else billed | of_price | {WHOLESALE}
        unknown = set(names) - known
        if unknown:
            raise ValueError(f"{source}: {row.component} applies to unknown components {sorted(unknown)}")

    # The floors (`min_eur_per_mwh`). A share's holds in every regime, as the
    # share does; a discount's only in the discount's own regimes, on what it
    # leaves of its components. A share charged on all of a discount's
    # components is charged on its top-up too; on some of them only, it is
    # unclear which part of the top-up it would be charged on, so refused.
    def is_grant(row) -> bool:
        flag = str(row.params.get(GRANT, "")).strip().lower()
        if flag and flag not in ("true", "yes", "1", "false", "no", "0"):
            raise ValueError(f"{source}: {row.component}'s {GRANT}={flag!r} must be true or false")
        if flag in ("true", "yes", "1") and row.model_variable != MULTIPLIER:
            raise ValueError(f"{source}: {row.component} has {GRANT}, which only a discount may have")
        return flag in ("true", "yes", "1")

    def floored_share(row) -> float:
        """The part of what a discount leaves that its floor is on: of the
        eligible share, what the discount leaves of it. ESP: (0.6025 − (1 −
        0.487875)) / 0.487875, as the 85 % reduction comes off the eligible
        60.25 % alone."""
        eligible = row.params.get(ELIGIBLE_SHARE)
        if eligible is None:
            return 1.0
        if row.model_variable != MULTIPLIER or MIN_EUR_PER_MWH not in row.params:
            raise ValueError(f"{source}: {row.component} has an {ELIGIBLE_SHARE}, which only a discount "
                             f"with a {MIN_EUR_PER_MWH} may have")
        eligible = float(eligible)
        if not (1.0 - row.value) - 1e-9 <= eligible <= 1.0:
            raise ValueError(f"{source}: {row.component}'s {ELIGIBLE_SHARE} {eligible} must lie between what "
                             f"it takes off ({1.0 - row.value:g}) and 1")
        return (eligible - (1.0 - row.value)) / row.value if row.value else 0.0

    def floor_of(row) -> float | None:
        value = row.params.get(MIN_EUR_PER_MWH)
        is_grant(row)
        if value is None:
            floored_share(row)
            return None
        if row.model_variable not in (MULTIPLIER, PERCENT_OF) or row.component in of_price:
            raise ValueError(f"{source}: {row.component} has a {MIN_EUR_PER_MWH}, which only a discount or a "
                             f"share of tariff components may have")
        return float(value)

    def surcharges(components: list[str]) -> dict[str, float]:
        on_top = {}
        for row in other_shares.itertuples():
            named = set(_applies_to(row.applies_to)) & set(components)
            if named and named != set(components):
                raise NotImplementedError(f"{source}: {row.component} is charged on part of the components "
                                          f"{components} that a floor tops up, which is not modelled yet")
            if named:
                on_top[row.component] = on_top.get(row.component, 0.0) + row.value / 100.0
        return on_top

    for row in rows.itertuples():
        if MIN_EUR_PER_MWH in row.params or ELIGIBLE_SHARE in row.params or GRANT in row.params:
            floor_of(row)
    share_floors = [{"name": row.component, "components": [row.component], MIN_EUR_PER_MWH: floor_of(row),
                     "floored_share": 1.0, "surcharges": {}}
                    for row in other_shares.itertuples() if floor_of(row) is not None]
    for row in price_shares.itertuples():
        floor_of(row)

    bands = _breakpoints(rates, "h_min", "h_max")

    # Each energy segment is priced at its own tier rates (`segment`) and holds
    # for a range of annual import (`window`, the regime's e_min..e_max box).
    # The 1 GWh boundary in DEU is a tier: the tiered surcharges charge the
    # first GWh a year at a higher rate than every GWh after it. We assume a
    # grid run builds a connection and imports at least
    # ASSUMED_MIN_ANNUAL_IMPORT_MWH (1 GWh) a year through it, so no window
    # starts below it:
    # - the segments below 1 GWh get no regimes of their own; each would be one
    #   more solve that a plant consuming TWh never wins;
    # - the first segment above it holds from 1 GWh, and the first GWh's higher
    #   rate sits exactly in its fixed term, as every regime's import is at
    #   least that;
    # - so every grid run builds a connection, which makes the connection's
    #   fixed costs (metering, the fixed one-off sum) certain: constants the
    #   solve adds to every regime's cost rather than yes/no decisions.
    # A plant on its own renewables with no connection at all is the RES-only
    # scenario of the same route, technology and site.
    segments = [s for s in _breakpoints(rates, "tier_from_mwh", "tier_to_mwh")
                if s[1] > ASSUMED_MIN_ANNUAL_IMPORT_MWH]
    windows = [(max(lo, ASSUMED_MIN_ANNUAL_IMPORT_MWH), hi) for lo, hi in segments]

    # One regime: its box (h_lo..h_hi, e_lo..e_hi), every €/yr row, and each
    # rate component's terms in its band and segment, scaled by `scale` where a
    # discount applies to the component (1, no discount, where it does not).
    # Then the shares, each a percentage of its components as they stand now,
    # after the discount: the CTA is 5 % of the TURPE fees the plant actually
    # pays, so in the TURPE reduction's regime it is 5 % of the reduced fees.
    def regime(name, h_lo, h_hi, e_lo, e_hi, band, segment, scale=None, offpeak=(0.0, INF), floors=(),
               grant=False):
        piece = Regime(name, h_lo, h_hi, e_lo, e_hi, *offpeak, floors=[*floors, *share_floors])
        _fill(piece, band, segment, scale or {})
        # A grant is paid after the bill: the shares are charged on the bill,
        # what the components come to before it (ESP: the excise on the full
        # cargos), so they are worked out on an undiscounted copy.
        bill = piece if not (grant and scale) else _fill(Regime(name, h_lo, h_hi, e_lo, e_hi), band, segment, {})
        _add_shares(piece, bill)
        return piece

    def _fill(piece, band, segment, scale):
        """The regime's €/yr rows, rates and shares of the price alone, scaled by the discount."""
        for row in fixed_rows.itertuples():
            piece.add(row.component, fixed=row.value * scale.get(row.component, 1.0))
        for component, parts in _component_terms(rates, band, segment, source).items():
            factor = scale.get(component, 1.0)
            piece.add(
                component,
                capacity=parts.get("capacity", 0.0) * factor,
                energy=parts.get("energy", 0.0) * factor,
                fixed=parts.get("fixed", 0.0) * factor,
                by_period={period: rate * factor for period, rate in parts.get("by_period", {}).items()},
                capacity_by_period={period: rate * factor
                                    for period, rate in parts.get("capacity_by_period", {}).items()},
            )
        # The shares of the price alone first (ESP's losses: 1.6 % of the
        # price in P1, by period); no discount scales them.
        for row in price_shares.itertuples():
            share = row.value / 100.0
            if pd.notna(row.period):
                piece.add(row.component, price_share_by_period={row.period: share})
            else:
                piece.add(row.component, price_share=share)
        return piece

    def _add_shares(piece, bill):
        """The other shares, on what `bill`'s components come to: the regime's
        own, or before the discount where it is a grant."""
        # A share names no share but those of the price (see
        # `billed`), so the order they are added in does not matter. A share of
        # rates by period is a rate by period, as a share of a rate is a rate;
        # a share of the price, or of a share of it, is a share of the price
        # (ESP's excise: 0.77 % of the price and of the losses on it).
        for row in other_shares.itertuples():
            names = _applies_to(row.applies_to)
            of = [bill.components[name] for name in names if name != WHOLESALE]
            share = row.value / 100.0
            by_period, capacity_by_period, price_by_period = {}, {}, {}
            for parts in of:
                for period, rate in parts.get(BY_PERIOD, {}).items():
                    by_period[period] = by_period.get(period, 0.0) + share * rate
                for period, rate in parts.get(CAPACITY_BY_PERIOD, {}).items():
                    capacity_by_period[period] = capacity_by_period.get(period, 0.0) + share * rate
                for period, rate in parts.get(PRICE_SHARE_BY_PERIOD, {}).items():
                    price_by_period[period] = price_by_period.get(period, 0.0) + share * rate
            piece.add(
                row.component,
                capacity=share * sum(parts["capacity_eur_per_mw_per_year"] for parts in of),
                energy=share * sum(parts["energy_eur_per_mwh"] for parts in of),
                fixed=share * sum(parts["fixed_eur_per_year"] for parts in of),
                by_period=by_period,
                capacity_by_period=capacity_by_period,
                price_share=share * ((WHOLESALE in names) + sum(parts.get(PRICE_SHARE, 0.0) for parts in of)),
                price_share_by_period=price_by_period,
            )
        return piece

    # The base regimes: every band with every segment. A tariff with one segment
    # names its regimes by their band alone.
    many_segments = len(segments) > 1
    regimes = []
    for band in bands:
        for segment, window in zip(segments, windows):
            name = _label("h", *band) + ("_" + _label("e", *window) if many_segments else "")
            regimes.append(regime(name, *band, *window, band, segment))

    # The discount regimes, next to the base ones rather than in their place. A
    # discount holds where its own range overlaps a band: §19's 7000–7500 h
    # lies in the band 2500–∞, whose rates it scales, and misses 0–2500. Its
    # energy condition (≥ 10 GWh) narrows the segment's window the same way. A
    # plant inside the discount's box also fits the base regime of its band;
    # both are solved and the cheaper, the discount, wins. That is why only
    # factors up to 1 are allowed: one above would never win and never apply.
    # An off-peak range cuts nothing: no base regime has one, so it is carried
    # into each of the discount's regimes as a bound of its own, as the TURPE
    # reduction for anti-cyclical sites holds in every h band.
    #
    # A discount whose box is its base regime's whole box replaces it instead:
    # every plant that fits the base regime fits the discount too, and pays no
    # more there, so the base regime could never be the cheapest and would only
    # be one more solve. ESP's cargos discount holds from 1 GWh a year, the
    # import every regime assumes anyway (ASSUMED_MIN_ANNUAL_IMPORT_MWH, see the
    # tiers above), so ESP has one regime, the discounted one. §19's discounts
    # and the TURPE reduction hold only in part of their band, or for an
    # off-peak share, so their base regimes stay.
    base = {(r.h_min, r.h_max, r.e_min_mwh, r.e_max_mwh): position for position, r in enumerate(regimes)}
    replaced = set()
    for row in multipliers.itertuples():
        lo, hi = _bound(row.h_min, 0.0), _bound(row.h_max, INF)
        e_min = _bound(row.e_min_mwh, 0.0)
        offpeak = (_bound(row.offpeak_min, 0.0), _bound(row.offpeak_max, INF))
        offpeak_label = "" if offpeak == (0.0, INF) else "_" + _label("op", *offpeak)
        scale = {name: row.value for name in _applies_to(row.applies_to)}
        own_floor = floor_of(row)
        grant = is_grant(row)
        # A grant is paid after the bill, so no share is charged on what its
        # floor withholds of it either.
        floors = [] if own_floor is None else [
            {"name": row.component, "components": _applies_to(row.applies_to), MIN_EUR_PER_MWH: own_floor,
             "floored_share": floored_share(row),
             "surcharges": {} if grant else surcharges(_applies_to(row.applies_to))}]
        for band in bands:
            h_lo, h_hi = max(lo, band[0]), min(hi, band[1])
            if h_lo >= h_hi:
                continue
            for segment, window in zip(segments, windows):
                e_lo = max(e_min, window[0])
                if e_lo >= window[1]:
                    continue
                name = f"{row.component}_{_label('h', h_lo, h_hi)}" + (
                    "_" + _label("e", e_lo, window[1]) if many_segments or e_lo > 0 else "") + offpeak_label
                discounted = regime(name, h_lo, h_hi, e_lo, window[1], band, segment, scale, offpeak, floors,
                                    grant)
                position = base.get((h_lo, h_hi, e_lo, window[1]))
                if offpeak == (0.0, INF) and position is not None and _no_dearer(discounted, regimes[position]):
                    replaced.add(position)
                regimes.append(discounted)

    return [piece for position, piece in enumerate(regimes) if position not in replaced]


def _no_dearer(cheaper: Regime, than: Regime) -> bool:
    """Whether a regime charges no more than another in every term, so for every plant.

    A discount scales rates down, so it holds unless a scaled component is
    negative; checked rather than assumed, as only then may the dearer regime
    be dropped unsolved.
    """
    tolerance = 1e-9
    # A floor of its own can make the discounted regime the dearer one (ESP's
    # cargos discount leaves at least 0.5 €/MWh), so it never replaces another.
    if cheaper.floors != than.floors:
        return False

    def below(mine: dict, theirs: dict) -> bool:
        return all(mine.get(p, 0.0) <= theirs.get(p, 0.0) + tolerance for p in set(mine) | set(theirs))

    return (cheaper.capacity_eur_per_mw_per_year <= than.capacity_eur_per_mw_per_year + tolerance
            and cheaper.energy_eur_per_mwh <= than.energy_eur_per_mwh + tolerance
            and cheaper.fixed_eur_per_year <= than.fixed_eur_per_year + tolerance
            and below(cheaper.energy_by_period, than.energy_by_period)
            and below(cheaper.capacity_by_period, than.capacity_by_period)
            # A share of the price is cheaper only where the price is positive,
            # and Spain's falls below zero; so the shares must be the same.
            and math.isclose(cheaper.price_share, than.price_share, abs_tol=tolerance)
            and below(cheaper.price_share_by_period, than.price_share_by_period)
            and below(than.price_share_by_period, cheaper.price_share_by_period))


def _connection(rows: pd.DataFrame) -> dict:
    """The one-off cost of building the connection: per MW, and in one sum.

    Each in total and by component, e.g. the Netzanschlusskosten with a part per
    MW and a fixed part, and the Baukostenzuschuss per MW.
    """
    components = {}
    for row in rows[rows["model_variable"].isin(CONNECTION)].itertuples():
        entry = components.setdefault(row.component, {"capex_eur_per_mw": 0.0, "capex_eur": 0.0})
        key = "capex_eur" if row.model_variable == "connection_capex_eur" else "capex_eur_per_mw"
        entry[key] += row.value
    return {
        "capex_eur_per_mw": _num(sum(entry["capex_eur_per_mw"] for entry in components.values())),
        "capex_eur": _num(sum(entry["capex_eur"] for entry in components.values())),
        "components": {name: {key: _num(value) for key, value in entry.items()}
                       for name, entry in components.items()},
    }


def _capacity_tax(rows: pd.DataFrame, source: str) -> dict:
    """The rate on the reference power, in total and by component (FRA: capacity_tax)."""
    taxed = rows[rows["model_variable"] == PEAK_IMPORT]
    conditions = [column for column in ("h_min", "h_max", "e_min_mwh", "tier_from_mwh", "tier_to_mwh",
                                        "offpeak_min", "offpeak_max") if column in taxed]
    conditioned = taxed[taxed[conditions].notna().any(axis=1)]
    if not conditioned.empty:
        raise NotImplementedError(f"{source}: conditions on {PEAK_IMPORT} rows {list(conditioned['component'])} "
                                  f"are not modelled yet")
    components = {}
    for row in taxed.itertuples():
        components[row.component] = components.get(row.component, 0.0) + row.value
    return {"eur_per_mw_per_year": _num(sum(components.values())),
            "components": {name: _num(value) for name, value in components.items()}}


def _consumer_charges(tariff: pd.DataFrame, consumer: str, source: str) -> dict:
    """One consumer's grid regimes, consumption charge, connection costs and capacity tax."""
    rows = _select_rows(tariff, consumer, source)
    rate, components = _consumption(rows)
    return {
        "grid": {"regimes": [piece.to_dict() for piece in build_regimes(rows, source)]},
        "consumption": {"eur_per_mwh": _num(rate),
                        "components": {name: _num(value) for name, value in components.items()}},
        "connection": _connection(rows),
        "capacity_tax": _capacity_tax(rows, source),
    }


# The settings sheet's row for how many hours the reference power of the
# utilisation hours is averaged over (FRA: 24, the highest 24-hour rolling
# average); an area without it measures h against the connection's size.
UTILISATION_WINDOW = "utilisation_window_h"


def read_utilisation_window(sheets: dict, source: str) -> int | None:
    """The settings sheet's `utilisation_window_h`: utilisation hours are the
    annual import over the highest average import over this many consecutive
    hours. None where the row is missing or empty, or says 1: then the
    connection's size p_nom stands in for the peak, as before."""
    settings = sheets.get(SETTINGS_SHEET)
    if settings is None:
        return None
    found = settings.loc[settings["name"] == UTILISATION_WINDOW, "value"]
    if found.empty or pd.isna(found.iloc[0]):
        return None
    value = found.iloc[0]
    try:
        hours = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{source}: {UTILISATION_WINDOW} is {value!r}; it must be a whole number of hours") from None
    if hours < 1 or not hours.is_integer():
        raise ValueError(f"{source}: {UTILISATION_WINDOW} is {value!r}; it must be a whole number of hours, at least 1")
    return None if hours == 1 else int(hours)


# The settings sheet's row for the order the contracted powers of a tariff
# with power rates by period rise in (ESP: "P1, P2, P3, P4, P5, P6", as the
# law requires P1 ≤ P2 ≤ … ≤ P6). The last is the connection's size.
CONTRACTED_POWER_ORDER = "contracted_power_order"


def read_contracted_power_order(sheets: dict, source: str) -> list[str] | None:
    """The settings sheet's `contracted_power_order` as period names, lowest
    first; None where the row is missing or empty."""
    settings = sheets.get(SETTINGS_SHEET)
    if settings is None:
        return None
    found = settings.loc[settings["name"] == CONTRACTED_POWER_ORDER, "value"]
    if found.empty or pd.isna(found.iloc[0]) or not str(found.iloc[0]).strip():
        return None
    order = [name.strip() for name in str(found.iloc[0]).split(",") if name.strip()]
    if len(set(order)) != len(order):
        raise ValueError(f"{source}: {CONTRACTED_POWER_ORDER} {found.iloc[0]!r} names a period twice")
    return order


def build_charges(path: Path, area: str) -> dict:
    """One area's charges as the dict written to resources/electricity_charges/{area}.yaml.

    One entry under `consumers` per consumer the tariff sheet's `consumer`
    column names (DEU: iron_steel and standard), each with what a plant charged as
    that consumer pays: `grid`, the regimes the solve tries where the run
    buys grid power; `consumption`, the charge on every MWh the
    plant's processes draw; `connection`, the one-off cost of building the grid
    connection. A row with no consumer bills every one. Which consumer a run is
    charged as is the config's `electricity_charges.consumer`, not the
    workbook's: iron_steel, unless a run asks for another (see `for_consumer`).
    """
    source = str(path)
    tariff = read_workbook(path)
    # Every consumer the workbook names, each priced in full; the run picks one.
    consumers = sorted(tariff["consumer"].dropna().astype(str).str.strip().unique())
    if not consumers:
        raise ValueError(f"{source}: the tariff sheet's consumer column names no consumer")

    rows = tariff[tariff["model_variable"].isin(UNITS)]
    # What each component is, for the report's list of charges: the workbook's
    # own `national_term` column (the charge's name in the country's own
    # terms: Leistungspreis, CTA), carried through unread by the regimes.
    terms = {row.component: (None if pd.isna(row.national_term) else row.national_term)
             for row in rows.itertuples()}

    priced = {consumer: _consumer_charges(tariff, consumer, source) for consumer in consumers}
    sheets = pd.read_excel(path, sheet_name=None)
    # A discount that holds for an off-peak range needs the hours' weights.
    calendar = read_offpeak_calendar(path, sheets)
    if calendar is None:
        conditioned = sorted({regime["name"] for own in priced.values() for regime in own["grid"]["regimes"]
                              if regime["offpeak_min"] or regime["offpeak_max"] is not None})
        if conditioned:
            raise ValueError(f"{source}: regimes {conditioned} hold for an off-peak share, but the workbook has "
                             f"no {OFFPEAK_PERIODS_SHEET!r} sheet, or an empty one, that says which hours are off-peak")
    # A capacity tax needs the peak hours it is charged on.
    peak_calendar = read_peak_calendar(path, sheets)
    if peak_calendar is None:
        taxed = sorted({name for own in priced.values() for name in own["capacity_tax"]["components"]})
        if taxed:
            raise ValueError(f"{source}: {taxed} are charged on the import in the peak hours, but the workbook "
                             f"has no {PEAK_PERIODS_SHEET!r} sheet, or an empty one, that says which they are")
    # Rates by tariff period need the hours of each period, and a period the
    # tariff names that the calendar does not would charge no hour at all.
    period_calendar = read_period_calendar(path, sheets)
    named = sorted({str(period).strip() for period in tariff.get("period", pd.Series(dtype=object)).dropna()})
    if named and period_calendar is None:
        raise ValueError(f"{source}: the tariff names periods {named}, but the workbook has no "
                         f"{PERIODS_SHEET!r} sheet, or an empty one, that says which hours they are")
    if named:
        unknown = sorted(set(named) - {row["period"] for row in period_calendar["periods"]})
        if unknown:
            raise ValueError(f"{source}: the tariff names periods {unknown} that the {PERIODS_SHEET} sheet has no hours for")
    # Power rates by period are charged on a contracted power per period, which
    # needs the order they rise in, over every period of the calendar: a
    # period left out would leave its hours' import unbounded by any of them.
    order = read_contracted_power_order(sheets, source)
    contracted = any(regime["capacity_by_period_eur_per_mw_per_year"]
                     for own in priced.values() for regime in own["grid"]["regimes"])
    if contracted:
        if order is None:
            raise ValueError(f"{source}: the tariff has power rates by period, but the settings sheet has no "
                             f"{CONTRACTED_POWER_ORDER} that says how the contracted powers rise (ESP: P1, ..., P6)")
        calendar_periods = {row["period"] for row in period_calendar["periods"]}
        if set(order) != calendar_periods:
            raise ValueError(f"{source}: {CONTRACTED_POWER_ORDER} {order} must name each period of the "
                             f"{PERIODS_SHEET} sheet once, {sorted(calendar_periods)}")

    return {
        "area": area,
        "source": source.replace("\\", "/"),
        "national_terms": terms,
        "offpeak_calendar": calendar,
        "peak_calendar": peak_calendar,
        "period_calendar": period_calendar,
        CONTRACTED_POWER_ORDER: order if contracted else None,
        UTILISATION_WINDOW: read_utilisation_window(sheets, source),
        "consumers": priced,
    }


def default_charges(area: str) -> dict:
    """An area without a workbook: its grid and its connection are priced from
    the config's `grid` block, and nothing is charged on consumption, whichever
    consumer the run is charged as."""
    return {"area": area, "source": "config", "national_terms": {}, "offpeak_calendar": None,
            "peak_calendar": None, "period_calendar": None, CONTRACTED_POWER_ORDER: None,
            UTILISATION_WINDOW: None, "consumers": None}


def for_consumer(charges: dict | None, consumer: str) -> dict | None:
    """An area's charges as one consumer pays them, as the solve and the report read them.

    `charges` is one resources/electricity_charges/{area}.yaml; `consumer` the
    config's `electricity_charges.consumer`. An area without a workbook charges
    every consumer the same: the config's grid fees and nothing on consumption.
    """
    if charges is None:
        return None
    flat = {"area": charges["area"], "source": charges["source"], "consumer": consumer,
            "national_terms": charges.get("national_terms") or {},
            "offpeak_calendar": charges.get("offpeak_calendar"),
            "peak_calendar": charges.get("peak_calendar"),
            "period_calendar": charges.get("period_calendar"),
            CONTRACTED_POWER_ORDER: charges.get(CONTRACTED_POWER_ORDER),
            UTILISATION_WINDOW: charges.get(UTILISATION_WINDOW)}
    if charges.get("consumers") is None:
        return {**flat, "grid": {"regimes": None},
                "consumption": {"eur_per_mwh": 0.0, "components": {}}, "connection": None,
                "capacity_tax": {"eur_per_mw_per_year": 0.0, "components": {}}}
    if consumer not in charges["consumers"]:
        raise ValueError(f"{charges['source']}: no charges for consumer {consumer!r}; "
                         f"the workbook names {sorted(charges['consumers'])}")
    return {**flat, **charges["consumers"][consumer]}


# -- The charges parquet: what a national run reads ---------------------------
#
# One file per area and period, resources/electricity_charges/{area}_{start}_{end}.parquet,
# with everything the solve needs about the area's charges: what varies by hour
# in a column, the rest as JSON in the parquet's Arrow schema metadata, as the
# multi-site capacity-factor files keep their site coordinates (see
# scripts/res_cf/d3_anchor_colo.py). The base time series are not copied: a
# national run reads them unchanged, plus this file for each area it draws
# electricity in.

# The column: €/MWh on every MWh imported over the grid, on top of the market
# price, hour by hour.
FEE_COLUMN = "fee_per_mwh"
# The weight each hour's import counts at in the off-peak share (see
# offpeak_weights); only in the file of an area whose workbook has a calendar.
OFFPEAK_COLUMN = "offpeak_weight"
# The tariff period each hour falls in (see period_labels); only in the file of
# an area whose workbook has a periods sheet.
PERIOD_COLUMN = "period"
# The metadata key holding the rest, as JSON.
METADATA_KEY = b"electricity_charges"


def _same(rates: list[float]) -> bool:
    return all(math.isclose(rate, rates[0], rel_tol=0.0, abs_tol=1e-9) for rate in rates)


def split_hourly(charges: dict) -> tuple[dict, dict]:
    """Move the €/MWh every grid regime charges alike out of the regimes.

    A component whose energy rate is the same in every regime (DEU: the KWKG,
    offshore and §19 surcharges above the first GWh, which no band or discount
    changes) is a charge on every imported MWh, whichever regime bills the
    connection. It goes into the hourly fee column, and the regimes keep only
    what differs between them (the Arbeitspreis, scaled by §19's discounts),
    so no MWh is charged twice. A component whose rate differs between regimes
    stays in them entirely; its fixed €/yr (a tier's offset) stays in them too.

    The same for rates by tariff period: a component with the same rate in
    each period in every regime (ESP's peajes energy rates, which no discount
    scales) goes into the column, each hour at its period's rate; one that
    differs between regimes (ESP's cargos energy rates, which the
    electro-intensive discount scales in its regimes only) stays in them, and
    the solve prices it hour by hour from the period column.

    `charges` is one consumer's charges (`for_consumer`). Returns the rates
    moved, by component (a €/MWh, or a €/MWh by period), and `charges` with
    the regimes reduced by them. An area without regimes (no workbook) moves
    nothing.
    """
    regimes = (charges.get("grid") or {}).get("regimes")
    if not regimes:
        return {}, charges

    def parts(regime: dict, component: str) -> dict:
        return regime["components"].get(component) or {}

    names = dict.fromkeys(name for regime in regimes for name in regime["components"])
    hourly = {}
    for name in names:
        rates = [float(parts(regime, name).get("energy_eur_per_mwh", 0.0)) for regime in regimes]
        if rates[0] != 0.0 and _same(rates):
            hourly[name] = rates[0]
        tables = [parts(regime, name).get(BY_PERIOD) or {} for regime in regimes]
        periods = sorted(set().union(*tables))
        by_period = {period: [float(table.get(period, 0.0)) for table in tables] for period in periods}
        # A component with both, alike in every regime (ESP's excise for a
        # standard consumer: on grid stability, flat, and on the peajes, by
        # period), moves its flat rate; its rates by period stay in the regimes,
        # which the solve prices from the period column all the same.
        if (name not in hourly and any(rates[0] != 0.0 for rates in by_period.values())
                and all(_same(r) for r in by_period.values())):
            hourly[name] = {period: rates[0] for period, rates in by_period.items()}

    flat = sum(rate for rate in hourly.values() if not isinstance(rate, dict))
    moved_by_period = _by_period_sum(hourly)
    reduced = []
    for regime in regimes:
        components = {}
        for name, own in regime["components"].items():
            own = dict(own)
            if name in hourly:
                own.pop(BY_PERIOD if isinstance(hourly[name], dict) else "energy_eur_per_mwh", None)
            if own:
                components[name] = own
        left = dict(regime.get("energy_by_period_eur_per_mwh") or {})
        for period, rate in moved_by_period.items():
            left[period] = _num(float(left.get(period, 0.0)) - rate)
        reduced.append({**regime,
                        "energy_eur_per_mwh": _num(float(regime["energy_eur_per_mwh"]) - flat),
                        "energy_by_period_eur_per_mwh": {period: rate for period, rate in left.items() if rate != 0},
                        "components": components})
    split = {**charges, "grid": {**charges["grid"], "regimes": reduced}}
    return hourly, split


def _by_period_sum(components: dict) -> dict[str, float]:
    """The €/MWh by period of several components together; flat rates are left out."""
    total: dict[str, float] = {}
    for rate in components.values():
        if isinstance(rate, dict):
            for period, value in rate.items():
                total[period] = total.get(period, 0.0) + float(value)
    return total


def hourly_by_period(rates: dict, periods: pd.Series | None, source: str = "") -> pd.Series:
    """A €/MWh by period as an hourly series, each hour at its period's rate (0 for a period not named).

    `periods` is the period column of the charges parquet; a rate by period in
    an area without one stops the rule rather than charge it in no hour.
    """
    if not rates:
        return pd.Series(0.0, index=periods.index) if periods is not None else pd.Series(dtype=float)
    if periods is None:
        raise ValueError(f"{source}: rates by period {sorted(rates)} but no {PERIOD_COLUMN!r} column that says "
                         f"which hours they are")
    return periods.map({period: float(rate) for period, rate in rates.items()}).fillna(0.0).astype(float)


def charges_frame(charges: dict, index: pd.DatetimeIndex) -> tuple[pd.DataFrame, dict]:
    """The charges parquet's table and its metadata, for one consumer's charges.

    The fee is the same in every hour for DEU and FRA, whose tariffs charge no
    €/MWh by time of use; ESP's peajes energy rates differ by tariff period,
    so its column holds each hour at its period's rate, on the same naive
    hourly index the market series use. An area whose workbook has an
    off-peak calendar (FRA) gets a column with each hour's weight in the
    off-peak share; one whose workbook has tariff periods (ESP) a column with
    each hour's period, for the rates by period that stay in the regimes.
    """
    hourly, split = split_hourly(charges)
    source = charges.get("source", "")
    flat = sum(rate for rate in hourly.values() if not isinstance(rate, dict))
    table = pd.DataFrame({FEE_COLUMN: float(flat)}, index=index)
    table.index.name = "time"
    calendar = charges.get("offpeak_calendar")
    if calendar:
        table[OFFPEAK_COLUMN] = offpeak_weights(calendar, index, source).to_numpy()
    period_calendar = charges.get("period_calendar")
    periods = None
    if period_calendar:
        periods = period_labels(period_calendar, index, source)
        table[PERIOD_COLUMN] = periods.to_numpy()
    by_period = _by_period_sum(hourly)
    if by_period:
        table[FEE_COLUMN] += hourly_by_period(by_period, periods, source).to_numpy()
    metadata = {**split, "hourly_fee": {
        "eur_per_mwh": _num(flat),
        "eur_per_mwh_by_period": {period: _num(rate) for period, rate in by_period.items()},
        "components": {name: ({period: _num(value) for period, value in rate.items()} if isinstance(rate, dict)
                              else _num(rate))
                       for name, rate in hourly.items()}}}
    return table, metadata


def write_charges_parquet(path: Path, table: pd.DataFrame, metadata: dict) -> None:
    """Write the table with `metadata` as JSON under METADATA_KEY."""
    arrow = pa.Table.from_pandas(table)
    arrow = arrow.replace_schema_metadata({**(arrow.schema.metadata or {}),
                                          METADATA_KEY: json.dumps(metadata).encode()})
    pq.write_table(arrow, path)


def read_charges_parquet(path: Path) -> tuple[pd.DataFrame, dict]:
    """The hourly table (the fee, and the off-peak weights where the area has them) and the charges of one charges parquet."""
    metadata = pq.read_schema(path).metadata or {}
    if METADATA_KEY not in metadata:
        raise ValueError(f"{path} has no {METADATA_KEY.decode()!r} metadata; it is not a charges parquet")
    return pd.read_parquet(path), json.loads(metadata[METADATA_KEY])
