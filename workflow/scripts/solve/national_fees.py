"""A run's electricity charges, in the optimisation.

Every run is charged on the tariff of each area it draws electricity in, the
origin's and, on an export, the destination's, where the area has a charges
workbook: generate_inputs writes the area's charges into the scenario's
overlay, under `electricity_charges.areas` (see `areas_from_assumptions`).
This module puts what they charge into the network and its optimisation:

* **The grid connections** ("meters": the origin's `grid_import` and, on an
  export, the destination's `destination_supply`), each billed on its own
  area's tariff. A tariff is cut into regimes, each a linear bill that holds
  in a band of utilisation hours and annual energy (common/_tariff.py).
  The run is solved once per combination of the meters' regimes, each an LP
  with that regime's rates on the meter and its band as linear constraints,
  and the cheapest is kept (`solve_cheapest`). DEU has five regimes, so a
  domestic DEU grid run solves five times, and an export with DEU at both
  ends twenty-five. Where the connection is built from its parts
  (scripts/solve/connection.py), the combinations are compared on its whole
  units rather than the LP's per-MW price of them, and the cheapest is
  solved once more with those units fixed.
* **The charges on consumption** (DEU: the Strompreiskompensation): a €/MWh,
  negative where a subsidy, on every MWh the plant's processes draw, from the
  grid or from its own renewables (see `add_consumption_charges`). It applies
  to RES-only national runs as well, which have no connection and solve once.
* **The capacity tax** (FRA's capacity_tax): a rate per MW of the meter's
  average import over the peak hours of the year's peak days, chosen on the
  meter's own prices before the solve. With the hours fixed, it is a €/MWh on
  the import in them, the same in every regime (see `capacity_tax_per_mwh`).

An area without a workbook leaves its meter on the assumptions' proxy `grid`
fees and charges nothing on consumption. A run with no workbook area solves
once, as build_network priced it.

One solve per regime rather than one MILP that picks the regime with binary
variables: on a full year of hourly snapshots HiGHS took over 50 minutes on
the MILP without proving its optimum, against about 7 minutes for one LP.

Every solve is an LP, so the kept network has dual values (shadow prices) as
any run does, those of its regime's LP.

What no network cost carries is in `n.meta["national_charges"]` for the report
(`record`): each meter's regime and bill, with its fixed €/yr and the
connection's fixed one-off sum, and each side's charge on consumption.
"""

from __future__ import annotations

import hashlib
import itertools
import logging
import math
from collections.abc import Callable, Iterable
from dataclasses import dataclass

import pandas as pd
import pypsa
import xarray as xr

from common import _tariff
from common._paths import REPO_ROOT
from scripts.solve._helpers_solve import annuity_factor, electricity_draw_ports, supply_chain

log = logging.getLogger(__name__)

# The meters, by the generator build_network adds for each.
GRID_IMPORT = "grid_import"
DESTINATION_SUPPLY = "destination_supply"


@dataclass
class Area:
    """One area's charges as the run is charged them, on the run's hours (`areas_from_assumptions`)."""

    area: str
    charges: dict  # the area's charges (`_tariff.charges_frame`): grid regimes, consumption, connection
    fee: pd.Series  # €/MWh on every imported MWh, hourly
    # Each hour's weight in the off-peak share; None for an area without an off-peak calendar.
    offpeak_weight: pd.Series | None = None
    # Each hour's tariff period (ESP: P1 to P6); None for an area without tariff periods.
    period: pd.Series | None = None

    @property
    def regimes(self) -> list[dict] | None:
        return (self.charges.get("grid") or {}).get("regimes")

    @property
    def charged_as(self) -> str:
        """`national`, on the area's own tariff, or `proxy`, on the assumptions' `grid` fees."""
        return "national" if self.regimes else "proxy"

    @property
    def consumption_eur_per_mwh(self) -> float:
        return float((self.charges.get("consumption") or {}).get("eur_per_mwh") or 0.0)

    @property
    def utilisation_window_h(self) -> int | None:
        """The hours the reference power of h is averaged over; None: p_nom."""
        return self.charges.get(_tariff.UTILISATION_WINDOW)

    @property
    def contracted_power_order(self) -> list[str] | None:
        """The tariff periods, lowest contracted power first (ESP: P1 to P6); None without power rates by period."""
        return self.charges.get(_tariff.CONTRACTED_POWER_ORDER)

    @property
    def capacity_tax_eur_per_mw_per_year(self) -> float:
        return float((self.charges.get("capacity_tax") or {}).get("eur_per_mw_per_year") or 0.0)


@dataclass
class Meter:
    """One grid connection of the run, billed on its area's tariff."""

    name: str  # the generator: GRID_IMPORT or DESTINATION_SUPPLY
    area: Area
    price: pd.Series  # the market's €/MWh, hourly
    wacc: float

    @property
    def from_workbook(self) -> bool:
        return bool(self.area.regimes)

    def capacity_peak_hours(self, snapshots: pd.Index) -> pd.Series:
        """The capacity tax's peak hours among the run's, chosen on this meter's
        own prices (see _tariff.capacity_peak_hours). Empty-handed (all False)
        where the area charges no capacity tax."""
        if not self.area.capacity_tax_eur_per_mw_per_year:
            return pd.Series(False, index=snapshots)
        calendar = self.area.charges.get("peak_calendar")
        if not calendar:
            raise ValueError(f"{self.area.area} charges a capacity tax but its charges have no peak calendar")
        return _tariff.capacity_peak_hours(calendar, self.price.reindex(snapshots), self.area.charges.get("source", ""))


def areas_from_assumptions(assumptions: dict, area_names: Iterable[str], index: pd.DatetimeIndex) -> dict[str, Area]:
    """Each of the run's areas' charges, by area, on the run's hours `index`.

    An area under the assumptions' `electricity_charges.areas` (from the
    scenario's overlay, see common/generate_inputs.py) is charged on its own
    tariff, as `_tariff.CONSUMER` pays it; any other at the `grid` block's
    proxy fees, with nothing on consumption (`_tariff.default_charges`). Stops
    if a workbook has changed since its charges were written, as the run would
    be charged the old ones.
    """
    listed = (assumptions.get("electricity_charges") or {}).get("areas") or {}
    areas = {}
    for area in dict.fromkeys(area_names):
        block = listed.get(area)
        if block is not None:
            check_workbook_unchanged(area, block)
        charges = block if block is not None else _tariff.default_charges(area)
        table, metadata = _tariff.charges_frame(charges, index)
        periods = table.get(_tariff.PERIOD_COLUMN)
        areas[area] = Area(area, metadata, table[_tariff.FEE_COLUMN], table.get(_tariff.OFFPEAK_COLUMN),
                           None if periods is None else periods.astype(object))
        hourly = metadata["hourly_fee"]
        log.info(f"{area}: charged as {areas[area].charged_as}"
                 + (f" (from {metadata['source']}): {len(areas[area].regimes)} regimes, "
                    f"{hourly['eur_per_mwh']} EUR/MWh on every imported MWh"
                    + (f" and by period {hourly['eur_per_mwh_by_period']}" if hourly["eur_per_mwh_by_period"] else "")
                    if block is not None else ", the grid block's fees"))
    return areas


def check_workbook_unchanged(area: str, block: dict) -> None:
    """Stop if the workbook `block` was written from is missing or has changed since."""
    path = REPO_ROOT / block["source"]
    if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest() != block.get("workbook_sha256"):
        raise RuntimeError(f"{area}: {block['source']} is missing or has changed since its charges were written "
                           f"into this scenario's overlay; rerun `python -m common.generate_inputs`")


def _bound(value, default: float) -> float:
    """A regime's bound from the metadata, where an open one is null: `default` then."""
    return default if value is None else float(value)


def connection_annuity(connection_cfg: dict, wacc: float) -> float:
    """The annuity a connection charge is paid off at: the assumptions' `network` block's financing period."""
    return annuity_factor(wacc, connection_cfg["financing_period"])


def lump_sum_eur_per_year(meter: Meter, connection_cfg: dict) -> float:
    """The connection's fixed one-off cost, annualised.

    Owed for building a connection at all, whatever its size. Every regime holds
    from 1 GWh of import a year (common/_tariff.py), so a grid run of a
    workbook area always builds one, and the sum is a constant of every solve.
    """
    return connection_annuity(connection_cfg, meter.wacc) * float(meter.area.charges["connection"]["capex_eur"])


def candidates(meters: list[Meter]) -> list[dict[str, dict]]:
    """Every combination of one regime per workbook meter, as {meter: regime}.

    A domestic DEU run has one meter and 5 combinations; an export from an area
    without a workbook to DEU, 5; one with DEU at both ends, 25. A run with no
    workbook meter (RES-only, or no workbook in its areas) has one, empty.
    """
    choosing = [meter for meter in meters if meter.from_workbook]
    return [dict(zip((meter.name for meter in choosing), combo))
            for combo in itertools.product(*(meter.area.regimes for meter in choosing))]


def apply_regime(n: pypsa.Network, meter: Meter, regime: dict, connection_cfg: dict) -> None:
    """Price the meter under one regime, in place of the assumptions' `grid` fees.

    `capital_cost` per MW of the connection a year: its annualised capex per MW
    from the workbook plus the regime's capacity charge. `marginal_cost` per MWh
    imported: the market price, the hourly fee column (what every regime charges
    alike), the capacity tax in its peak hours (`capacity_tax_per_mwh`) and the
    regime's own energy rate on top, flat and, for a tariff with periods, each
    hour at its period's rate (`regime_energy_per_mwh`), and the regime's
    shares of the price, as a fraction of each hour's price (`regime_price_share`).
    """
    fee = meter.area.fee.reindex(n.snapshots)
    if fee.isna().any():
        raise ValueError(f"{meter.area.area}'s hourly charges miss {int(fee.isna().sum())} of the "
                         f"run's hours; they were built on other hours")
    n.generators.at[meter.name, "capital_cost"] = (
        connection_annuity(connection_cfg, meter.wacc) * float(meter.area.charges["connection"]["capex_eur_per_mw"])
        + p_nom_capacity_eur_per_mw_per_year(meter, regime)
    )
    price = meter.price.reindex(n.snapshots)
    n.generators_t.marginal_cost[meter.name] = (price * (1.0 + regime_price_share(n, meter, regime))
                                                + fee + capacity_tax_per_mwh(n, meter)
                                                + regime_energy_per_mwh(n, meter, regime))


def regime_price_share(n: pypsa.Network, meter: Meter, regime: dict) -> pd.Series:
    """The fraction of each hour's market price the regime charges on top, hour by hour.

    ESP: the network losses, 1.5–1.7 % of the price by period (the energy
    bought on top of what the meter records), and the excise on the price and
    on the losses, 0.77 % × (1 + loss). A fraction of a price the run knows,
    so still a €/MWh per hour and linear in the import; the price may be
    negative, and so may the charge then be.
    """
    flat = pd.Series(float(regime.get(_tariff.PRICE_SHARE) or 0.0), index=n.snapshots)
    by_period = regime.get(_tariff.PRICE_SHARE_BY_PERIOD) or {}
    if not by_period:
        return flat
    return flat + _tariff.hourly_by_period(by_period, run_periods(n, meter), meter.area.area)


def p_nom_capacity_eur_per_mw_per_year(meter: Meter, regime: dict) -> float:
    """The regime's €/MW/yr on the connection's size p_nom: its flat capacity
    rate, and for a tariff with power rates by period the top period's (ESP:
    P6), whose contracted power is the connection's size (see `add_contracted_power`)."""
    rate = float(regime["capacity_eur_per_mw_per_year"])
    by_period = regime.get("capacity_by_period_eur_per_mw_per_year") or {}
    if by_period:
        rate += float(by_period.get(_order(meter)[-1], 0.0))
    return rate


def _order(meter: Meter) -> list[str]:
    order = meter.area.contracted_power_order
    if not order:
        raise ValueError(f"{meter.area.area} charges power rates by period but its charges have no "
                         f"{_tariff.CONTRACTED_POWER_ORDER}")
    return order


def add_contracted_power(n: pypsa.Network, meter: Meter, regime: dict) -> None:
    """Contract a power for each tariff period and charge the regime's rate on it. Call from extra_functionality.

    ESP charges its peajes and cargos power rates per MW contracted for each
    period, and the contracted powers may not fall from one period to the
    next, P1 ≤ P2 ≤ … ≤ P6 (`contracted_power_order`). The top period's is
    the connection's size p_nom, which bounds every hour's import already;
    its rate is on p_nom (`apply_regime`). Every other period gets a variable
    of its own:

        import in each of the period's hours ≤ its contracted power,
        each contracted power ≤ the next one's, the last below the top ≤ p_nom,

    and its rate × its contracted power joins the objective. A plant that
    draws less in the dear periods (P1: weekday 9–14 h and 18–22 h in winter
    and July) contracts less there, and pays less. Still linear, so one LP
    per regime, as before. The rates are per year, as the objective's capital
    costs are.
    """
    rates = regime.get("capacity_by_period_eur_per_mw_per_year") or {}
    if not rates:
        return
    order = _order(meter)
    lower = order[:-1]
    if not lower:
        return
    model = n.model
    tag = f"{meter.name}_contracted"
    periods = run_periods(n, meter).to_numpy()
    flow = model.variables["Generator-p"].sel(name=meter.name)
    p_nom = model.variables["Generator-p_nom"].sel(name=meter.name)
    contracted = model.add_variables(lower=0.0, coords=[pd.Index(lower, name="tariff_period")],
                                     name=f"{tag}_power")

    def power(period: str):
        return contracted.sel(tariff_period=period, drop=True)

    for period in lower:
        hours = n.snapshots[periods == period]
        if len(hours):
            model.add_constraints(flow.sel(snapshot=hours) - power(period) <= 0, name=f"{tag}_{period}")
    for low, high in zip(lower, lower[1:]):
        model.add_constraints(power(low) - power(high) <= 0, name=f"{tag}_{low}_le_{high}")
    model.add_constraints(power(lower[-1]) - p_nom <= 0, name=f"{tag}_{lower[-1]}_le_p_nom")
    rate = xr.DataArray([float(rates.get(period, 0.0)) for period in lower],
                        coords={"tariff_period": lower}, dims="tariff_period")
    model.add_objective(model.objective.expression + (contracted * rate).sum(), overwrite=True)


def _component_hourly_rate(n: pypsa.Network, meter: Meter, regime: dict, name: str) -> pd.Series:
    """The €/MWh one component charges on the import, hour by hour: its part of
    the hourly fee and of the regime, flat and by period, and its shares of the price."""
    periods = run_periods(n, meter)
    rate = pd.Series(0.0, index=n.snapshots)
    hourly = (meter.area.charges.get("hourly_fee") or {}).get("components", {}).get(name)
    if isinstance(hourly, dict):
        rate += _tariff.hourly_by_period(hourly, periods, meter.area.area)
    elif hourly:
        rate += float(hourly)
    parts = regime["components"].get(name) or {}
    rate += float(parts.get("energy_eur_per_mwh", 0.0))
    if parts.get(_tariff.BY_PERIOD):
        rate += _tariff.hourly_by_period(parts[_tariff.BY_PERIOD], periods, meter.area.area)
    shares = pd.Series(float(parts.get(_tariff.PRICE_SHARE, 0.0)), index=n.snapshots)
    if parts.get(_tariff.PRICE_SHARE_BY_PERIOD):
        shares += _tariff.hourly_by_period(parts[_tariff.PRICE_SHARE_BY_PERIOD], periods, meter.area.area)
    return rate + shares * meter.price.reindex(n.snapshots)


def _component_cost(n: pypsa.Network, meter: Meter, regime: dict, name: str):
    """One component's €/yr as a linear expression of the solve's variables:
    its rates on the import, its capacity rates on p_nom and on the powers
    contracted below the top period, its fixed €/yr."""
    model = n.model
    flow = model.variables["Generator-p"].sel(name=meter.name)
    p_nom = model.variables["Generator-p_nom"].sel(name=meter.name)
    rate = xr.DataArray(_component_hourly_rate(n, meter, regime, name).values,
                        coords={"snapshot": n.snapshots}, dims="snapshot")
    cost = (flow * _weights(n) * rate).sum()
    parts = regime["components"].get(name) or {}
    on_p_nom = float(parts.get("capacity_eur_per_mw_per_year", 0.0))
    by_period = parts.get(_tariff.CAPACITY_BY_PERIOD) or {}
    if by_period:
        order = _order(meter)
        on_p_nom += float(by_period.get(order[-1], 0.0))
        contracted = model.variables[f"{meter.name}_contracted_power"]
        for period in order[:-1]:
            if by_period.get(period):
                cost = cost + float(by_period[period]) * contracted.sel(tariff_period=period, drop=True)
    if on_p_nom:
        cost = cost + on_p_nom * p_nom
    return cost + float(parts.get("fixed_eur_per_year", 0.0))


def add_floors(n: pypsa.Network, meter: Meter, regime: dict) -> None:
    """Top each floored charge up to its floor. Call from extra_functionality, after `add_contracted_power`.

    A floor (`min_eur_per_mwh`) says a charge comes to at least so much per
    MWh imported: ESP's steel excise at least 0.5 €/MWh, and the eligible
    cargos the electro-intensive grant leaves the plant to bear (60.25 % of
    the cargos, of which the grant takes 85 %) at least 0.5 €/MWh as well,
    the other 39.75 % paid in full on top. For each, a top-up u ≥ 0 with

        u ≥ floor × E − floored_share × what the charge's components come to,

    and u (and any share charged on it) joins the objective. ESP's grant is
    paid after the bill, so the excise is not charged on its top-up. The solve keeps u as small as it may, so the plant
    pays exactly the larger of the charge and its floor; still one LP. A
    floor is on the year as a whole; the law's are on each bill.
    """
    floors = regime.get("floors") or []
    if not floors:
        return
    model = n.model
    flow = model.variables["Generator-p"].sel(name=meter.name)
    energy = (flow * _weights(n)).sum()
    top_ups = []  # (floor, its variable), in order
    for floor in floors:
        amount = float(floor.get("floored_share", 1.0)) * sum(
            _component_cost(n, meter, regime, name) for name in floor["components"])
        # What earlier floors' top-ups add to these components (the excise on the cargos').
        for earlier, variable in top_ups:
            on_top = sum(share for name, share in earlier["surcharges"].items() if name in floor["components"])
            if on_top:
                amount = amount + on_top * variable
        top_up = model.add_variables(lower=0.0, name=f"{meter.name}_floor_{floor['name']}")
        model.add_constraints(top_up + amount - float(floor[_tariff.MIN_EUR_PER_MWH]) * energy >= 0,
                              name=f"{meter.name}_floor_{floor['name']}")
        weight = 1.0 + sum(floor["surcharges"].values())
        model.add_objective(model.objective.expression + weight * top_up, overwrite=True)
        top_ups.append((floor, top_up))


def floor_top_ups(floors: list[dict], amounts: dict[str, float], energy: float) -> list[dict]:
    """What each floor topped its charge up by, €/yr, in order: the larger of 0
    and floor × energy − what its components came to (`amounts`), the earlier
    floors' surcharges on their top-ups counted, as the LP has it."""
    done = []
    for floor in floors:
        amount = float(floor.get("floored_share", 1.0)) * sum(amounts.get(name, 0.0) for name in floor["components"])
        amount += sum(entry["top_up_eur_per_year"] * share for entry in done
                      for name, share in entry["surcharges"].items() if name in floor["components"])
        top_up = max(0.0, float(floor[_tariff.MIN_EUR_PER_MWH]) * energy - amount)
        done.append({**floor, "amount_eur_per_year": amount, "top_up_eur_per_year": top_up})
    return done


def contracted_power_mw(n: pypsa.Network, meter: Meter) -> dict[str, float] | None:
    """The solved meter's contracted power per period, lowest first: each
    period's the highest import in its own and every lower period's hours (the
    least the ordering allows, which the LP picks as every rate is positive),
    the top period's p_nom. None for an area without power rates by period."""
    order = meter.area.contracted_power_order
    if not order:
        return None
    periods = run_periods(n, meter)
    flow = n.generators_t.p[meter.name]
    contracted, running = {}, 0.0
    for period in order[:-1]:
        in_period = flow[(periods == period).to_numpy()]
        running = max(running, float(in_period.max()) if len(in_period) else 0.0)
        contracted[period] = running
    contracted[order[-1]] = float(n.generators.at[meter.name, "p_nom_opt"])
    return contracted


def run_periods(n: pypsa.Network, meter: Meter) -> pd.Series | None:
    """Each of the run's hours' tariff period in the meter's area; None for an area without periods."""
    periods = meter.area.period
    if periods is None:
        return None
    periods = periods.reindex(n.snapshots)
    if periods.isna().any():
        raise ValueError(f"{meter.area.area}'s tariff periods miss {int(periods.isna().sum())} of the "
                         f"run's hours; they were built on other hours")
    return periods


def regime_energy_per_mwh(n: pypsa.Network, meter: Meter, regime: dict) -> pd.Series:
    """The regime's own €/MWh on the import, hour by hour: its flat rate, plus
    its rate in each hour's tariff period (ESP's cargos energy rates, which the
    electro-intensive discount scales in its regimes only)."""
    flat = pd.Series(float(regime["energy_eur_per_mwh"]), index=n.snapshots)
    by_period = regime.get("energy_by_period_eur_per_mwh") or {}
    if not by_period:
        return flat
    return flat + _tariff.hourly_by_period(by_period, run_periods(n, meter), meter.area.area)


def capacity_tax_per_mwh(n: pypsa.Network, meter: Meter) -> pd.Series:
    """The capacity tax as a €/MWh on the import, hour by hour: 0 outside the peak hours.

    The tax is rate × the average import over the H peak hours. With the hours
    fixed before the solve, that is rate / H on every MWh imported in them. The
    objective weights each hour (a window shorter than a year counts as one
    average year), so the rate is divided by each hour's weight, and the
    weighted cost comes back to rate × the average import, unweighted, as
    the tax is billed.
    """
    peak = meter.capacity_peak_hours(n.snapshots)
    rate = meter.area.capacity_tax_eur_per_mw_per_year
    if not peak.any():
        return pd.Series(0.0, index=n.snapshots)
    weights = n.snapshot_weightings["objective"]
    return (rate / int(peak.sum()) / weights).where(peak, 0.0)


def _weights(n: pypsa.Network) -> xr.DataArray:
    """The objective weightings, which build_network sets so the window counts as one average year."""
    return xr.DataArray(n.snapshot_weightings["objective"].values, coords={"snapshot": n.snapshots},
                        dims="snapshot")


def offpeak_weights(n: pypsa.Network, meter: Meter) -> pd.Series:
    """Each of the run's hours' weight in the meter's area's off-peak share."""
    weights = meter.area.offpeak_weight
    if weights is None:
        raise ValueError(f"{meter.area.area} has no off-peak calendar, "
                         f"but a regime of its tariff holds for an off-peak share")
    weights = weights.reindex(n.snapshots)
    if weights.isna().any():
        raise ValueError(f"{meter.area.area}'s off-peak weights miss {int(weights.isna().sum())} of the "
                         f"run's hours; they were built on other hours")
    return weights


def _check_hourly(n: pypsa.Network, meter: Meter) -> None:
    """A rolling average over W hours needs the run's snapshots to be consecutive hours."""
    steps = pd.Series(n.snapshots).diff().dropna()
    if not (steps == pd.Timedelta(hours=1)).all():
        raise ValueError(f"{meter.area.area} measures utilisation hours against a "
                         f"{meter.area.utilisation_window_h}-hour rolling average, which needs consecutive "
                         f"hourly snapshots; this run's are not")


def reference_power_mw(n: pypsa.Network, meter: Meter) -> float:
    """The solved meter's reference power of h: the highest average import over
    the area's window of hours, or p_nom where the area has no window."""
    window = meter.area.utilisation_window_h
    if window is None:
        return float(n.generators.at[meter.name, "p_nom_opt"])
    return float(n.generators_t.p[meter.name].rolling(window).mean().max())


def add_regime_bounds(n: pypsa.Network, meter: Meter, regime: dict) -> None:
    """Keep the meter's (h, E) and its off-peak share inside the regime's box. Call from extra_functionality.

    E is the meter's import over one average year, weighted as the objective is,
    as the tariff's bands are per year. h = E / p_nom is a ratio of two
    variables, so its bounds go in multiplied out (E ≥ h_min · p_nom,
    E ≤ h_max · p_nom), which keeps them linear. An open bound adds nothing.

    An area whose tariff measures h against the highest average import over W
    consecutive hours (FRA: W = 24, `utilisation_window_h`) has h = E / P_W,
    with P_W the maximum over all W-hour windows. E ≥ h_min · P_W holds exactly
    when E ≥ h_min · (mean import over w) for every window w, one linear
    constraint per window. E ≤ h_max · P_W would need the maximum itself, which
    an LP cannot bound from below, so a regime with an upper h bound in such an
    area is refused (FRA's have none).

    The off-peak share is O / E, with O the import weighted hour by hour by the
    area's off-peak weights (common/_tariff.py, `offpeak_weights`): a
    ratio again, in again multiplied out (O ≥ offpeak_min · E, O ≤ offpeak_max · E).
    """
    h_min, h_max = _bound(regime["h_min"], 0.0), _bound(regime["h_max"], math.inf)
    e_min, e_max = _bound(regime["e_min_mwh"], 0.0), _bound(regime["e_max_mwh"], math.inf)
    # A regime from before the off-peak share has neither key: no bound.
    op_min, op_max = _bound(regime.get("offpeak_min"), 0.0), _bound(regime.get("offpeak_max"), math.inf)
    meter_name = meter.name
    model = n.model
    flow = model.variables["Generator-p"].sel(name=meter_name)
    energy = (flow * _weights(n)).sum("snapshot")
    p_nom = model.variables["Generator-p_nom"].sel(name=meter_name)
    tag = f"{meter_name}_tariff"
    if op_min > 0.0 or op_max < math.inf:
        weights = xr.DataArray(offpeak_weights(n, meter).values, coords={"snapshot": n.snapshots}, dims="snapshot")
        offpeak = (flow * _weights(n) * weights).sum("snapshot")
        if op_min > 0.0:
            model.add_constraints(offpeak - op_min * energy >= 0, name=f"{tag}_offpeak_min")
        if op_max < math.inf:
            model.add_constraints(offpeak - op_max * energy <= 0, name=f"{tag}_offpeak_max")
    window = meter.area.utilisation_window_h
    if window is None:
        if h_min > 0.0:
            model.add_constraints(energy - h_min * p_nom >= 0, name=f"{tag}_h_min")
        if h_max < math.inf:
            model.add_constraints(energy - h_max * p_nom <= 0, name=f"{tag}_h_max")
    else:
        if h_max < math.inf:
            raise ValueError(f"{meter.area.area}: regime {regime['name']} holds up to {h_max} h, but the area "
                             f"measures h against a {window}-hour rolling average, whose maximum an LP "
                             f"cannot bound from below")
        if h_min > 0.0:
            _check_hourly(n, meter)
            if window > len(n.snapshots):
                raise ValueError(f"{meter.area.area}: the run has {len(n.snapshots)} hours, fewer than the "
                                 f"{window}-hour window its utilisation hours are measured over")
            # Each full window's import sum, from the window's last hour on.
            windows = flow.rolling(snapshot=window).sum().isel(snapshot=slice(window - 1, None))
            # P_W as a running maximum m: at each window's last hour t, m_t is at
            # least the window's average and at least m_{t-1}, so the last m is
            # at least every window's average, and E ≥ h_min · m_last holds once.
            # Same feasible set as E ≥ h_min · window average per window, as m
            # can always track the highest average so far. That form put all of
            # E's hours into each of the ~8737 rows (77 million nonzeros, 11 GB
            # for a year); one P_W variable in every window row instead made a
            # dense column, on which HiPO stalled short of optimal (~40% of
            # FRA's national-charges runs). Here every row holds W + 1 or 2 terms.
            ends = n.snapshots[window - 1:]
            running = model.add_variables(lower=0.0, coords=[ends], name=f"{tag}_running_peak")
            model.add_constraints((1.0 / window) * windows - running <= 0, name=f"{tag}_running_peak")
            # From the second window on: the first has no m_{t-1}.
            later = slice(1, None)
            model.add_constraints(running.shift(snapshot=1).isel(snapshot=later) - running.isel(snapshot=later) <= 0,
                                  name=f"{tag}_running_peak_rises")
            model.add_constraints(energy - h_min * running.isel(snapshot=-1) >= 0, name=f"{tag}_h_min")
    if e_min > 0.0:
        model.add_constraints(energy >= e_min, name=f"{tag}_e_min")
    if e_max < math.inf:
        model.add_constraints(energy <= e_max, name=f"{tag}_e_max")


def consumption_rates(n: pypsa.Network, areas: dict[str, Area], origin: str, destination: str) -> dict[str, float]:
    """The €/MWh charged on consumption, by the bus a draw is on.

    A draw on the destination's electricity bus (an export's furnace) is charged
    at the destination's rate, every other draw at the origin's.
    """
    destination_bus = (supply_chain(n, DESTINATION_SUPPLY)[-1]
                       if DESTINATION_SUPPLY in n.generators.index else None)
    rates = {}
    for _, _, bus in electricity_draw_ports(n):
        area = destination if bus == destination_bus else origin
        rates[bus] = areas[area].consumption_eur_per_mwh if area in areas else 0.0
    return rates


def add_consumption_charges(n: pypsa.Network, rates: dict[str, float]) -> None:
    """Charge every MWh the plant's processes draw at its bus's rate. Call from extra_functionality.

    The draws are `electricity_draw_ports`: on bus0 the link's flow, on the
    other ports -efficiency · flow. The battery and the lines are not among
    them, so storing energy and losing it earns no subsidy, and with the
    steel output fixed the processes draw no more than it takes.
    """
    # € per MW of each link's flow (p0) and hour: a link drawing on two ports
    # (the H2 shaft's auxiliaries and its preheat) adds both.
    per_link: dict[str, float] = {}
    for link, port, bus in electricity_draw_ports(n):
        per_flow = 1.0 if port == 0 else -float(n.links.at[link, f"efficiency{port}"])
        per_link[link] = per_link.get(link, 0.0) + rates.get(bus, 0.0) * per_flow
    per_link = {link: rate for link, rate in per_link.items() if rate != 0.0}
    if not per_link:
        return
    # One term over all the drawing links at once, so no link's own name is
    # left on it as a coordinate the others do not share.
    rate = xr.DataArray(list(per_link.values()), coords={"name": list(per_link)}, dims="name")
    flow = n.model.variables["Link-p"].sel(name=list(per_link))
    model = n.model
    model.add_objective(model.objective.expression + (flow * rate * _weights(n)).sum(), overwrite=True)


def _constant_eur_per_year(combo: dict[str, dict], meters: list[Meter], connection_cfg: dict) -> float:
    """What a combination of regimes costs a year that no LP decision moves: each
    meter's regime's fixed €/yr (metering, the tier offsets) and the connection's
    fixed one-off sum. Constants within one solve, so left out of it and added for
    the comparison between solves, which they can decide."""
    by_name = {meter.name: meter for meter in meters}
    return sum(float(regime["fixed_eur_per_year"]) + lump_sum_eur_per_year(by_name[name], connection_cfg)
               for name, regime in combo.items())


def _label(combo: dict[str, dict]) -> str:
    return ", ".join(f"{meter}={regime['name']}" for meter, regime in combo.items()) or "no grid tariff"


def regime_extra(combo: dict[str, dict], meters: list[Meter], extra_functionality: Callable) -> Callable:
    """The extra_functionality of a solve under `combo`: what every solve shares,
    and each meter's regime's band, contracted powers and floors beside it."""
    by_name = {meter.name: meter for meter in meters}

    def extra(n: pypsa.Network, snapshots) -> None:
        extra_functionality(n, snapshots)
        for name, regime in combo.items():
            add_regime_bounds(n, by_name[name], regime)
            add_contracted_power(n, by_name[name], regime)
            add_floors(n, by_name[name], regime)

    return extra


def solve_cheapest(n: pypsa.Network, run: str, meters: list[Meter], connection_cfg: dict,
                   solve: Callable[[pypsa.Network, Callable], tuple[str, str]],
                   extra_functionality: Callable,
                   whole_units: Callable[[pypsa.Network], float] | None = None,
                   ) -> tuple[pypsa.Network, dict[str, dict], list[dict]]:
    """Solve once per combination of the meters' regimes and keep the cheapest.

    `solve(n, extra_functionality)` optimises n and returns PyPSA's (status,
    condition); `extra_functionality(n, snapshots)` adds what every solve shares
    (the battery's inverter, the charges on consumption), and each regime's
    band is added beside it (`regime_extra`). Cheapest is the objective plus
    each combination's constants (`_constant_eur_per_year`), plus, where the
    connection is built from its parts, `whole_units(n)`: what its whole units
    cost a year more than the LP's per-MW price of them (scripts/solve/connection.py),
    so the regimes are compared on the connection they would really build.

    Returns the cheapest solved network, which is n itself or a copy of it,
    the combination it was solved under, and every combination tried with its
    cost, for n.meta.
    """
    combos = candidates(meters)
    by_name = {meter.name: meter for meter in meters}
    tried, best_n, best = [], None, None
    for position, combo in enumerate(combos):
        for name, regime in combo.items():
            apply_regime(n, by_name[name], regime, connection_cfg)
        extra = regime_extra(combo, meters, extra_functionality)

        status, condition = solve(n, extra)
        # A regime's bounds are hard constraints on top of the plant's fixed
        # steel output, and a band can be impossible for it: one that holds only
        # up to some GWh a year a grid-only plant must exceed. That says the
        # regime does not apply, not that the model is broken, so the next is
        # tried. DEU's bands have no upper energy bound and lower ones a plant
        # can always meet, if dearly, so none of them ends here.
        if condition in ("infeasible", "infeasible_or_unbounded") and combo:
            log.info(f"{run}: {_label(combo)} leaves no feasible plant ({condition})")
            tried.append({"regimes": _label(combo), "total_eur_per_year": None})
            continue
        # Anything short of an optimum exports zero capacities that read as the cheapest run.
        if condition != "optimal":
            raise RuntimeError(f"{run}: the solver ended with status {status!r}, condition {condition!r}")
        total = float(n.objective) + _constant_eur_per_year(combo, meters, connection_cfg)
        adjustment = whole_units(n) if whole_units is not None else 0.0
        total += adjustment
        if len(combos) > 1:
            log.info(f"{run}: {_label(combo)} costs {total:,.0f} EUR/yr"
                     + (f", the connection's whole units {adjustment:+,.0f} of it" if whole_units else ""))
        tried.append({"regimes": _label(combo), "total_eur_per_year": total,
                      "whole_units_eur_per_year": adjustment})
        if best is None or total < best[1]:
            best = (combo, total)
            # Every solve overwrites the results in n, so the cheapest network so
            # far is kept as a copy, replaced when a cheaper one comes along: at
            # most two networks in memory, and no solve repeated to get the
            # winner back. The last combination needs no copy, as nothing solves
            # after it. PyPSA copies a solved network only without its solver
            # model, which the next solve builds anew anyway.
            if position == len(combos) - 1:
                best_n = n
            else:
                n.model.solver_model = None
                best_n = n.copy()

    # If no regime fits, the tariff's bands leave the plant nowhere to be, and a
    # result that looks normal would hide it.
    if best is None:
        raise RuntimeError(f"{run}: no combination of grid tariff regimes leaves a feasible plant")
    if len(combos) > 1:
        log.info(f"{run}: cheapest of {len(combos)} regime combinations is {_label(best[0])}")
    return best_n, best[0], tried


def _annual_energy_mwh(n: pypsa.Network, generator: str) -> float:
    return float((n.generators_t.p[generator] * n.snapshot_weightings["objective"]).sum())


def _meter_outcome(n: pypsa.Network, meter: Meter, regime: dict, connection_cfg: dict) -> dict:
    """What the meter's grid bill and its connection came to, for n.meta and the report."""
    charges = meter.area.charges
    terms = charges.get("national_terms") or {}
    energy = _annual_energy_mwh(n, meter.name)
    p_nom = float(n.generators.at[meter.name, "p_nom_opt"])
    peak = float(n.generators_t.p[meter.name].max())
    reference = reference_power_mw(n, meter)
    hourly = charges["hourly_fee"]
    # The import in each tariff period, for the rates by period (ESP).
    periods = run_periods(n, meter)
    weighted = n.generators_t.p[meter.name] * n.snapshot_weightings["objective"]
    energy_in = ({} if periods is None
                 else {str(period): float(mwh) for period, mwh in weighted.groupby(periods.to_numpy()).sum().items()})

    def per_period(rates: dict) -> float:
        """€/yr of rates by period on the import in each period's hours."""
        return sum(float(rate) * energy_in.get(period, 0.0) for period, rate in (rates or {}).items())

    # What the import cost at the market price, in all and by period, for the
    # shares of the price (ESP's losses and the excise on them).
    paid = weighted * meter.price.reindex(n.snapshots)
    paid_total = float(paid.sum())
    paid_in = ({} if periods is None
               else {str(period): float(eur) for period, eur in paid.groupby(periods.to_numpy()).sum().items()})

    def on_price(parts: dict) -> float:
        """€/yr of a component's shares of the price on what the import cost at it."""
        return (float(parts.get(_tariff.PRICE_SHARE, 0.0)) * paid_total
                + sum(float(share) * paid_in.get(period, 0.0)
                      for period, share in (parts.get(_tariff.PRICE_SHARE_BY_PERIOD) or {}).items()))

    # The power contracted for each tariff period (ESP), and what its rates
    # came to: the top period's on p_nom, in the network's capital cost; the
    # others' in no network cost, for the report.
    contracted = contracted_power_mw(n, meter)

    def on_contracted(rates: dict) -> float:
        """€/yr of power rates by period on the power contracted for each period."""
        return sum(float(rate) * contracted[period] for period, rate in (rates or {}).items())

    top = meter.area.contracted_power_order[-1] if contracted else None
    capacity_by_period = regime.get("capacity_by_period_eur_per_mw_per_year") or {}
    outside_contracted = (on_contracted({p: r for p, r in capacity_by_period.items() if p != top})
                          if contracted else 0.0)

    # The bill line by line, each component at its own rates: the hourly fee's
    # components on every imported MWh (by period where they differ by
    # period), then the regime's. The lines add up to the bill.
    lines = [{"component": name, "national_term": terms.get(name),
              "eur_per_year": per_period(rate) if isinstance(rate, dict) else float(rate) * energy}
             for name, rate in hourly["components"].items()]
    for name, parts in regime["components"].items():
        lines.append({"component": name, "national_term": terms.get(name),
                      "eur_per_year": (parts.get("capacity_eur_per_mw_per_year", 0.0) * p_nom
                                       + parts.get("energy_eur_per_mwh", 0.0) * energy
                                       + per_period(parts.get(_tariff.BY_PERIOD))
                                       + (on_contracted(parts.get(_tariff.CAPACITY_BY_PERIOD))
                                          if contracted else 0.0)
                                       + on_price(parts)
                                       + parts.get("fixed_eur_per_year", 0.0))})
    # The floors (ESP: the cargos after the discount and the steel excise at
    # least 0.5 €/MWh each): each top-up on a line of its own, under the
    # charge it tops up, and the shares charged on it under theirs.
    amounts: dict[str, float] = {}
    for line in lines:
        amounts[line["component"]] = amounts.get(line["component"], 0.0) + line["eur_per_year"]
    floors = floor_top_ups(regime.get("floors") or [], amounts, energy)
    for floor in floors:
        if floor["top_up_eur_per_year"] > 0:
            lines.append({"component": floor["name"], "national_term": terms.get(floor["name"]),
                          "eur_per_year": floor["top_up_eur_per_year"], "floor_top_up": True})
            for name, share in floor["surcharges"].items():
                lines.append({"component": name, "national_term": terms.get(name),
                              "eur_per_year": share * floor["top_up_eur_per_year"], "floor_top_up": True})
    floor_total = sum(floor["top_up_eur_per_year"] * (1.0 + sum(floor["surcharges"].values())) for floor in floors)
    # The €/MWh on top of the market price, averaged over what the plant
    # imported: a time-of-use rate weighs each period by the energy drawn in it.
    hourly_mean = float(hourly["eur_per_mwh"]) + (
        per_period(hourly.get("eur_per_mwh_by_period")) / energy if energy > 0 else 0.0)
    # The shares of the price are part of the regime's own €/MWh on top.
    # So are the floors' top-ups, charged per MWh imported.
    regime_mean = float(regime["energy_eur_per_mwh"]) + (
        (per_period(regime.get("energy_by_period_eur_per_mwh")) + on_price(regime) + floor_total) / energy
        if energy > 0 else 0.0)
    connection = charges["connection"]
    annuity = connection_annuity(connection_cfg, meter.wacc)
    # The capacity tax: rate × the average import over the peak hours, the
    # reference power. In the network's costs already, as a €/MWh in those hours.
    peak_hours = meter.capacity_peak_hours(n.snapshots)
    tax_rate = meter.area.capacity_tax_eur_per_mw_per_year
    reference_mw = float(n.generators_t.p[meter.name][peak_hours].mean()) if peak_hours.any() else 0.0
    for name, rate in ((charges.get("capacity_tax") or {}).get("components") or {}).items():
        lines.append({"component": name, "national_term": terms.get(name), "eur_per_year": float(rate) * reference_mw})
    # The off-peak share the plant reached, as the area's tariff counts it.
    offpeak_share = None
    if meter.area.offpeak_weight is not None and energy > 0:
        weighted = n.generators_t.p[meter.name] * n.snapshot_weightings["objective"]
        offpeak_share = float((weighted * offpeak_weights(n, meter)).sum()) / energy
    return {
        "area": meter.area.area,
        "source": charges["source"],
        "regime": regime["name"],
        "h_min": regime["h_min"], "h_max": regime["h_max"],
        "e_min_mwh": regime["e_min_mwh"], "e_max_mwh": regime["e_max_mwh"],
        "offpeak_min": regime.get("offpeak_min"), "offpeak_max": regime.get("offpeak_max"),
        # The €/MW/yr on p_nom, in the network's capital cost: the flat rate
        # and, with power rates by period, the top period's.
        "capacity_eur_per_mw_per_year": p_nom_capacity_eur_per_mw_per_year(meter, regime),
        # The power contracted for each tariff period, and the €/yr of the
        # other periods' rates, which no network cost carries.
        # Each floor, what its charge came to and what it was topped up by;
        # the top-ups (with the shares on them) are in no network cost.
        "floors": floors,
        "floor_top_up_eur_per_year": floor_total,
        "contracted_power": None if not contracted else {
            "order": meter.area.contracted_power_order, "mw": contracted,
            "capacity_by_period_eur_per_mw_per_year": capacity_by_period,
            "eur_per_year_outside_network": outside_contracted},
        # The regime's own rate and the hourly fee, each averaged over the
        # import, which together are the energy charge on top of the market
        # price. Without tariff periods, the flat rates themselves.
        "energy_eur_per_mwh": regime_mean,
        "hourly_fee_eur_per_mwh": hourly_mean,
        "energy_mwh_by_period": energy_in or None,
        "fixed_eur_per_year": float(regime["fixed_eur_per_year"]),
        "p_nom_mw": p_nom,
        "peak_mw": peak,
        "energy_mwh_per_year": energy,
        # h as the tariff counts it: against p_nom, or the highest W-hour average.
        "utilisation_window_h": meter.area.utilisation_window_h,
        "reference_power_mw": reference,
        "utilisation_hours": energy / reference if reference > 0 else None,
        "offpeak_share": offpeak_share,
        "capacity_tax": {"eur_per_mw_per_year": tax_rate, "peak_hours": int(peak_hours.sum()),
                         "peak_days": sorted({str(day) for day in peak_hours[peak_hours].index.date}),
                         "reference_mw": reference_mw, "eur_per_year": tax_rate * reference_mw},
        "charges": lines,
        "bill_eur_per_year": sum(line["eur_per_year"] for line in lines),
        "connection": {
            "capex_eur_per_mw": float(connection["capex_eur_per_mw"]),
            "capex_eur": float(connection["capex_eur"]),
            "annuity_factor": annuity,
            "capex_eur_per_year": annuity * float(connection["capex_eur_per_mw"]) * p_nom,
            "lump_sum_eur_per_year": lump_sum_eur_per_year(meter, connection_cfg),
            "charges": [{"component": name, "national_term": terms.get(name),
                         "eur_per_year": annuity * (float(parts.get("capex_eur_per_mw", 0.0)) * p_nom
                                                    + float(parts.get("capex_eur", 0.0)))}
                        for name, parts in connection["components"].items()],
        },
    }


def _consumption_outcome(n: pypsa.Network, rates: dict[str, float], areas: dict[str, Area],
                         area: str | None, buses: set[str]) -> dict:
    """What one side's consumption was charged, for n.meta and the report."""
    weights = n.snapshot_weightings["objective"]
    mwh = 0.0
    for link, port, bus in electricity_draw_ports(n):
        if bus in buses:
            mwh += float((n.links_t[f"p{port}"][link] * weights).sum())
    rate = rates.get(next(iter(buses)), 0.0) if buses else 0.0
    components = (areas[area].charges.get("consumption") or {}).get("components", {}) if area in areas else {}
    return {"area": area, "eur_per_mwh": rate, "components": components,
            "consumption_mwh_per_year": mwh, "eur_per_year": rate * mwh}


def record(n: pypsa.Network, meters: list[Meter], combo: dict[str, dict], tried: list[dict],
           connection_cfg: dict, areas: dict[str, Area], origin: str, destination: str,
           rates: dict[str, float]) -> dict:
    """What the kept solve was charged, for n.meta["national_charges"] and the report.

    The kept network is priced at its regimes' rates already (`apply_regime`),
    so its own costs are what its LP minimised. What no network cost carries is
    here: each meter's bill with its regime's fixed €/yr and the connection's
    fixed sum, and each side's charge on consumption, which was in the LP's
    objective.
    """
    by_name = {meter.name: meter for meter in meters}
    # How each side's electricity was charged: on its own tariff or at the proxy fees.
    charged_as = {side: areas[area].charged_as for side, area in (("origin", origin), ("destination", destination))}
    outcome = {"charged_as": charged_as, "meters": {}, "consumption": {}, "candidates": tried}
    for name, regime in combo.items():
        meter = by_name[name]
        bill = _meter_outcome(n, meter, regime, connection_cfg)
        log.info(f"{name} ({meter.area.area}): regime {bill['regime']}, {bill['p_nom_mw']:,.1f} MW, "
                 f"{bill['energy_mwh_per_year']:,.0f} MWh/yr, bill {bill['bill_eur_per_year']:,.0f} EUR/yr")
        # Every MW of p_nom is charged, so the optimum normally builds exactly its
        # highest hourly import and h = E / p_nom is the real utilisation. A regime
        # with an upper h bound can instead be met by building more connection than
        # the plant ever draws: h falls on paper and the cheaper low-h band applies,
        # which a real bill, on the measured peak, would not allow. Flagged, not
        # forbidden: for DEU the extra MW pay connection capex and a Leistungspreis.
        if bill["p_nom_mw"] > bill["peak_mw"] * (1 + 1e-3) + 1e-3:
            log.warning(f"{name} is built at {bill['p_nom_mw']:.1f} MW but imports at most "
                        f"{bill['peak_mw']:.1f} MW, so regime {bill['regime']} rests on a peak the plant never draws")
        outcome["meters"][name] = bill

    destination_bus = (supply_chain(n, DESTINATION_SUPPLY)[-1]
                       if DESTINATION_SUPPLY in n.generators.index else None)
    draw_buses = {bus for _, _, bus in electricity_draw_ports(n)}
    outcome["consumption"]["origin"] = _consumption_outcome(
        n, rates, areas, origin, draw_buses - {destination_bus})
    if destination_bus is not None:
        outcome["consumption"]["destination"] = _consumption_outcome(
            n, rates, areas, destination, draw_buses & {destination_bus})
    for side, entry in outcome["consumption"].items():
        if entry["eur_per_mwh"]:
            log.info(f"consumption ({side}, {entry['area']}): {entry['consumption_mwh_per_year']:,.0f} MWh/yr "
                     f"at {entry['eur_per_mwh']} EUR/MWh = {entry['eur_per_year']:,.0f} EUR/yr")
    return outcome


def contracted_outside_network(bill: dict) -> float:
    """What a meter's power rates by period came to below the top period, €/yr: in no network cost."""
    return float((bill.get("contracted_power") or {}).get("eur_per_year_outside_network") or 0.0)


def outside_network_costs_eur_per_year(outcome: dict) -> float:
    """What the run was charged that no network cost carries: each meter's fixed
    €/yr, connection lump sum, power contracted below the top tariff period and
    floors' top-ups, and the charges on consumption."""
    meters = sum(bill["fixed_eur_per_year"] + bill["connection"]["lump_sum_eur_per_year"]
                 + contracted_outside_network(bill) + float(bill.get("floor_top_up_eur_per_year") or 0.0)
                 for bill in outcome["meters"].values())
    consumption = sum(entry["eur_per_year"] for entry in outcome["consumption"].values())
    return meters + consumption
