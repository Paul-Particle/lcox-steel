"""The plant's grid connection and the lines from its renewables, built from their parts.

Where the area has a charges workbook (DEU, ESP, FRA: the scenario's overlay
lists it under `electricity_charges.areas`), the connection is built from the
components of the assumptions' `network` block (the parts both sides use),
`grid` block (the grid line's length) and `transmission` block (the RES lines'
other voltages and the 220/110 kV transformers), whose costs are
European (`parts` merges the line types and transformers of `network` and
`transmission`). Elsewhere (AUS, BRA) it keeps the proxies:
`grid.connection_capex_eur_per_mw` per MW of the grid connection, and
`transmission.capex_eur_per_mw_per_km` per MW and km of a line from a RES site,
with the 220 kV line type's losses.

A European plant is built from:

* **The grid side**, where the plant draws on the grid: per line, 2 bays at the
  TSO's substation, a 400 kV double circuit `grid.line_length_km` long and 2 incoming
  bays at the plant; as many lines as the peak import needs, each good for one
  circuit's thermal rating (n-1). 400/110 kV transformers for the peak through
  the 400 kV busbar, plus one for n-1, each with a bay at either voltage. The
  tariff pays its `covered_share` of the grid side (FRA: TURPE, 30 %).
* **The RES side**, the plant's own: per candidate site a double circuit of 110,
  220 or 400 kV, whichever is cheapest, as many as the site's peak needs, each
  with 2 bays at the plant. A 220 kV line lands on a 220 kV busbar with pooled
  220/110 kV transformers (n-1); a 400 kV one on the 400 kV busbar, whose
  transformers it shares with the grid. In a plant without a grid connection
  the 400/110 kV transformers and the couplers are the RES side's too.
* **Couplers**: one bay per busbar voltage the plant has: 110 kV in any plant
  with a substation, 400 kV with a grid connection or a 400 kV line, 220 kV with
  a 220 kV line (the RES side's).

A component costs its capex times the annuity over
`network.financing_period`, plus a yearly share of it for FOM.

An LP prices per MW, and none of this does: a line costs per km whatever it
carries, a transformer comes in units, a coupler is there or not. So:

1. **Pass 1** prices each part per MW (`add_grid_supply`, `add_res_lines`): the
   grid line and the 400/110 kV transformers each spread over one unit's
   rating, a RES line as a double circuit of `pass1_reference_kv` with its bays
   and, for 220 kV, a 220/110 kV transformer (`pass1_rates`). The spare
   transformer and the couplers are not in it. Each tariff regime is solved so
   (scripts/solve/national_fees.py).
2. **Rounding** (`round_connection`) counts the whole units each regime's
   solution needs from its hourly flows, and the regimes are compared with
   their whole units' cost in place of the LP's per-MW price of them
   (`whole_units_adjustment`).
3. **Pass 2** (`fix_and_resolve`) solves the cheapest regime once more with
   those units fixed: each RES line at its voltage's rating, losses and busbar,
   the grid lines at their rating, the transformers at their firm capacity,
   (n-1) units. What the units cost is a constant of that solve, so the fixed
   links carry no capital cost and it is recorded in `n.meta["connection"]`.
"""

from __future__ import annotations

import itertools
import logging
import math
from collections.abc import Callable
from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd
import pypsa

from scripts.solve._helpers_solve import (GRID_LINE_CARRIER, LINE_CARRIER, TRANSFORMER_CARRIER,
                                          annuity_factor, haversine_km)

log = logging.getLogger(__name__)

LINE_KV = ("110", "220", "400")
# The plant's own busbar, which its processes draw on, and the grid's voltage.
PLANT_KV, GRID_KV = "110", "400"
# The transformer each busbar above the plant's needs, and the voltages at its two ends.
TRANSFORMER_OF = {"220": "220_110", "400": "400_110"}
TRANSFORMER_KV = {"220_110": ("220", PLANT_KV), "400_110": ("400", PLANT_KV)}
# The line type whose losses a proxy line has.
PROXY_LOSSES_KV = "220"
# A RES line whose peak is below this carries nothing worth a line: the solve
# left it unbuilt (an interior-point solve leaves crumbs on unbuilt links).
BUILT_LINE_MIN_MW = 1.0
# Every tariff regime imports at least 1 GWh a year (common/_tariff.py), so any
# import above solver noise is a grid connection.
BUILT_GRID_MIN_MW = 1e-3
# A peak at exactly a whole number of units reads a hair above it from the solver.
UNIT_TOLERANCE = 1e-6
# Up to this many built RES lines at a plant, every combination of voltages is
# tried; above it, each line's voltage is improved in turn until none improves.
EXHAUSTIVE_MAX_LINES = 8
SIDES = ("grid", "res")


@dataclass(frozen=True)
class Plant:
    """One plant's connection: the origin's, or on an export the destination furnace's."""

    side: str  # "origin" or "destination"
    area: str
    bus: str  # the plant's 110 kV busbar, which its processes draw on
    supply: str  # its grid generator, if it has one: grid_import or destination_supply
    wacc: float
    european: bool  # built from the `network` and `transmission` blocks' parts; else the proxies
    covered_share: float  # the share of the grid side the tariff pays (FRA's TURPE)

    @property
    def suffix(self) -> str:
        return "" if self.side == "origin" else "_destination"

    @property
    def tso_bus(self) -> str:
        return f"{self.bus}_tso"

    def busbar(self, kv: str) -> str:
        return self.bus if kv == PLANT_KV else f"{self.bus}_{kv}kV"

    @property
    def grid_line(self) -> str:
        return f"grid_line{self.suffix}"

    def transformer(self, kind: str) -> str:
        return f"transformer_{kind}{self.suffix}"


def plant_at(assumptions: dict, side: str, area: str | None, bus: str, supply: str, wacc: float) -> Plant:
    """The plant on `bus` in `area`: European where the area's charges are in the assumptions."""
    charges = ((assumptions.get("electricity_charges") or {}).get("areas") or {}).get(area)
    covered = float(((charges or {}).get("connection") or {}).get("covered_share") or 0.0)
    return Plant(side, str(area), bus, supply, float(wacc), charges is not None, covered)


def record_plants(n: pypsa.Network, plants: list[Plant], assumptions: dict) -> None:
    """Write the plants and the LP's rates into n.meta["connection"], for the solve and the report."""
    n.meta["connection"] = {
        "plants": {plant.side: asdict(plant) for plant in plants},
        "pass1_rates_eur": pass1_rates(parts(assumptions), grid_line_km(assumptions)),
    }


def plants_of(n: pypsa.Network) -> list[Plant]:
    """The plants build_network wrote into n.meta (`record_plants`)."""
    return [Plant(**fields) for fields in ((n.meta.get("connection") or {}).get("plants") or {}).values()]


# -- What the parts cost -------------------------------------------------------

def parts(assumptions: dict) -> dict:
    """The `network` block with the `transmission` block's line types,
    transformers and `pass1_reference_kv` merged in: every part's cost, rating
    and losses in one place (the 400 kV line type is `network`'s, the 110 and
    220 kV ones `transmission`'s)."""
    network, transmission = assumptions["network"], assumptions["transmission"]
    merged = {key: value for key, value in network.items() if key not in ("line_types", "transformers")}
    merged["pass1_reference_kv"] = transmission["pass1_reference_kv"]
    for block in ("line_types", "transformers"):
        merged[block] = {}
        for source in (network.get(block) or {}, transmission.get(block) or {}):
            for key, value in source.items():
                if isinstance(value, dict):
                    merged[block][str(key)] = {**merged[block].get(str(key), {}), **value}
                else:
                    merged[block][str(key)] = value
    return merged


def bay_eur(cfg: dict, kv: str) -> float:
    return float(cfg["bay"]["capex_eur_per_kv_eu"]) * float(kv)


def rating_mw(cfg: dict, kv: str) -> float:
    """One circuit's thermal rating: a double circuit's firm capacity under n-1."""
    return float(cfg["line_types"][kv]["rating_mw"])


def line_eur(cfg: dict, kv: str, km: float) -> float:
    """One double circuit of `km`, without its bays."""
    return float(cfg["line_types"][kv]["capex_eur_per_km_eu"]) * km


def line_efficiency(cfg: dict, kv: str, km: float) -> float:
    return max(0.0, 1.0 - float(cfg["line_types"][kv]["losses_share_per_100km"]) * km / 100.0)


def unit_mw(cfg: dict, kind: str) -> float:
    return float(cfg["transformers"][kind]["unit_mw"])


def transformer_eur(cfg: dict, kind: str) -> float:
    """One transformer unit with its bay at either voltage."""
    high, low = TRANSFORMER_KV[kind]
    return (unit_mw(cfg, kind) * float(cfg["transformers"][kind]["capex_eur_per_mw_eu"])
            + bay_eur(cfg, high) + bay_eur(cfg, low))


def transformer_efficiency(cfg: dict) -> float:
    return 1.0 - float(cfg["transformers"]["losses_share"])


def grid_line_km(assumptions: dict) -> float:
    """The grid line's length, the plant to the TSO's substation."""
    return float(assumptions["grid"]["line_length_km"])


def grid_line_eur(cfg: dict, km: float) -> float:
    """One grid line `km` long: the 400 kV double circuit, 2 bays at the TSO's substation and 2 incoming at the plant."""
    return line_eur(cfg, GRID_KV, km) + 4 * bay_eur(cfg, GRID_KV)


def per_eur_per_year(assumptions: dict, wacc: float) -> float:
    """What a € of connection capex, either side's, costs a year: the annuity
    over `network.financing_period` plus the FOM share."""
    cfg = assumptions["network"]
    return (annuity_factor(wacc, float(cfg["financing_period"]))
            + float(cfg["fom_share_of_capex_per_year_eu"]))


def pass1_rates(cfg: dict, grid_km: float) -> dict:
    """The LP's € of capex per MW of each part, each spread over one unit's rating.

    The grid line over one circuit's rating, the 400/110 kV transformer over one
    unit. A RES line as a double circuit of `pass1_reference_kv`: per km its
    cost over its rating, and per MW its 2 bays over its rating plus, if its
    voltage needs one, a transformer to 110 kV with its bays over one unit.
    """
    reference = str(cfg["pass1_reference_kv"])
    rating = rating_mw(cfg, reference)
    kind = TRANSFORMER_OF.get(reference)
    return {
        "grid_line_eur_per_mw": grid_line_eur(cfg, grid_km) / rating_mw(cfg, GRID_KV),
        "transformer_400_110_eur_per_mw": transformer_eur(cfg, "400_110") / unit_mw(cfg, "400_110"),
        "res_line_reference_kv": reference,
        "res_line_eur_per_mw_per_km": float(cfg["line_types"][reference]["capex_eur_per_km_eu"]) / rating,
        "res_line_eur_per_mw": (2 * bay_eur(cfg, reference) / rating
                                + (transformer_eur(cfg, kind) / unit_mw(cfg, kind) if kind else 0.0)),
        "res_line_transformer_efficiency": transformer_efficiency(cfg) if kind else 1.0,
    }


# -- Pass 1: the parts priced per MW --------------------------------------------

def _ensure_carrier(n: pypsa.Network, carrier: str) -> None:
    if carrier not in n.carriers.index:
        n.add("Carrier", carrier)


def _ensure_bus(n: pypsa.Network, bus: str, like: str) -> None:
    """Add `bus` beside `like`, at its place, if it is not there yet."""
    if bus not in n.buses.index:
        n.add("Bus", bus, carrier="AC", x=n.buses.at[like, "x"], y=n.buses.at[like, "y"])


def add_grid_supply(n: pypsa.Network, plant: Plant, price: pd.Series, assumptions: dict) -> None:
    """The plant's grid connection: its generator, and where European its line and transformers.

    The generator pays the hourly price plus the volumetric fee on what it
    imports, and per MW the yearly capacity fee; a national run's tariff
    replaces both per regime (scripts/solve/national_fees.py, `apply_regime`).
    A proxy plant's generator sits on its busbar and pays the proxy connection
    per MW too. A European plant's sits at the TSO's substation, and the grid
    line and the 400/110 kV transformers take its power to the plant, priced
    per MW (`pass1_rates`) less the share the tariff covers.
    """
    grid = assumptions["grid"]
    marginal = price + float(grid["fee_eur_per_mwh"])
    if not plant.european:
        capital = (annuity_factor(plant.wacc, float(assumptions["network"]["financing_period"]))
                   * float(grid["connection_capex_eur_per_mw"]) + float(grid["fee_eur_per_mw_per_year"]))
        n.add("Generator", plant.supply, bus=plant.bus, carrier="AC", p_nom_extendable=True,
              capital_cost=capital, marginal_cost=marginal)
        return
    cfg, km = parts(assumptions), grid_line_km(assumptions)
    rates = pass1_rates(cfg, km)
    per_eur = per_eur_per_year(assumptions, plant.wacc) * (1.0 - plant.covered_share)
    high = plant.busbar(GRID_KV)
    for bus in (plant.tso_bus, high):
        _ensure_bus(n, bus, plant.bus)
    for carrier in (GRID_LINE_CARRIER, TRANSFORMER_CARRIER):
        _ensure_carrier(n, carrier)
    n.add("Generator", plant.supply, bus=plant.tso_bus, carrier="AC", p_nom_extendable=True,
          capital_cost=float(grid["fee_eur_per_mw_per_year"]), marginal_cost=marginal)
    n.add("Link", plant.grid_line, bus0=plant.tso_bus, bus1=high, carrier=GRID_LINE_CARRIER,
          p_nom_extendable=True, length=km,
          efficiency=line_efficiency(cfg, GRID_KV, km),
          capital_cost=per_eur * rates["grid_line_eur_per_mw"])
    n.add("Link", plant.transformer("400_110"), bus0=high, bus1=plant.bus, carrier=TRANSFORMER_CARRIER,
          p_nom_extendable=True, efficiency=transformer_efficiency(cfg),
          capital_cost=per_eur * rates["transformer_400_110_eur_per_mw"])


def add_res_lines(n: pypsa.Network, plant: Plant, sites: pd.DataFrame, demand_site: str,
                  assumptions: dict) -> None:
    """One extendable AC line from each candidate RES site to the plant, named `line_{site}`.

    Its length is the great-circle distance times the indirect-route factor, in
    the link's `length`. A European line is priced as a `pass1_reference_kv`
    double circuit (`pass1_rates`) and loses what that line type and its
    transformer lose; a proxy line costs `transmission.capex_eur_per_mw_per_km`
    and loses what a 220 kV line does.

    Unidirectional (p_min_pu 0): a candidate site is a pure source (generator
    only, no load or storage), so power only ever flows to the plant; a
    bidirectional line gave the same optimum. If a site ever gets a battery or
    a load of its own, this must become bidirectional again.
    """
    transmission, cfg = assumptions["transmission"], parts(assumptions)
    plant_site = sites.loc[demand_site]
    if plant.european:
        rates = pass1_rates(cfg, grid_line_km(assumptions))
        per_eur = per_eur_per_year(assumptions, plant.wacc)
        reference = rates["res_line_reference_kv"]
    else:
        per_eur = annuity_factor(plant.wacc, float(cfg["financing_period"]))
    _ensure_carrier(n, LINE_CARRIER)
    for site_id, row in sites.iterrows():
        if site_id == demand_site:
            continue
        km = (haversine_km(plant_site["x"], plant_site["y"], row["x"], row["y"])
              * float(transmission["indirect_route_factor"]))
        if plant.european:
            capital = per_eur * (rates["res_line_eur_per_mw_per_km"] * km + rates["res_line_eur_per_mw"])
            efficiency = line_efficiency(cfg, reference, km) * rates["res_line_transformer_efficiency"]
        else:
            capital = per_eur * float(transmission["capex_eur_per_mw_per_km"]) * km
            efficiency = line_efficiency(cfg, PROXY_LOSSES_KV, km)
        n.add("Link", f"line_{site_id}", bus0=f"electricity_{site_id}", bus1=plant.bus, carrier=LINE_CARRIER,
              p_nom_extendable=True, length=km, efficiency=efficiency, capital_cost=capital,
              marginal_cost=0.0)


def res_lines(n: pypsa.Network, plant: Plant) -> list[str]:
    """The lines from the plant's RES sites, wherever pass 2 landed them."""
    landing = {plant.busbar(kv) for kv in LINE_KV}
    return list(n.links.index[(n.links.carrier == LINE_CARRIER) & n.links.bus1.isin(landing)])


# -- Rounding: the whole units a solution needs ---------------------------------

def _units(peak_mw: float, unit: float) -> int:
    """How many units of `unit` MW carry `peak_mw`: at least one."""
    return max(1, math.ceil(peak_mw / unit - UNIT_TOLERANCE))


def _flow(n: pypsa.Network, link: str) -> np.ndarray:
    """A link's hourly flow at its input (p0); zero where the export dropped an all-zero column."""
    return (n.links_t.p0[link].to_numpy(dtype=float) if link in n.links_t.p0.columns
            else np.zeros(len(n.snapshots)))


def _plant_units(cfg: dict, grid_km: float, has_grid: bool, grid_peak: float, grid_into_high: np.ndarray,
                 lines: dict[str, dict], choice: dict[str, str]) -> dict:
    """The whole units of one plant with its RES lines at the voltages in `choice`,
    and their capex by side."""
    flows = {"220": np.zeros_like(grid_into_high), "400": grid_into_high}
    entries, res_line_eur = {}, 0.0
    bays = {kv: 0 for kv in LINE_KV}
    for link, kv in choice.items():
        line = lines[link]
        count = _units(line["peak_mw"], rating_mw(cfg, kv))
        res_line_eur += count * (line_eur(cfg, kv, line["km"]) + 2 * bay_eur(cfg, kv))
        bays[kv] += 2 * count
        if kv in flows:
            flows[kv] = flows[kv] + line["flow"] * line_efficiency(cfg, kv, line["km"])
        entries[link] = {"kv": int(kv), "lines": count, "km": line["km"], "peak_mw": line["peak_mw"]}
    kvs = set(choice.values())
    # n-1: one unit more than the peak needs.
    transformers = {
        "220_110": _units(float(flows["220"].max()), unit_mw(cfg, "220_110")) + 1 if "220" in kvs else 0,
        "400_110": (_units(float(flows["400"].max()), unit_mw(cfg, "400_110")) + 1
                    if has_grid or "400" in kvs else 0),
    }
    for kind, count in transformers.items():
        for kv in TRANSFORMER_KV[kind]:
            bays[kv] += count
    busbars = sorted({*([PLANT_KV] if has_grid or choice else []), *(["400"] if transformers["400_110"] else []),
                      *(["220"] if transformers["220_110"] else [])}, key=float)
    for kv in busbars:
        bays[kv] += 1  # its coupler
    grid_lines = _units(grid_peak, rating_mw(cfg, GRID_KV)) if has_grid else 0
    bays[GRID_KV] += 2 * grid_lines  # the incoming bays at the plant
    high_eur = transformers["400_110"] * transformer_eur(cfg, "400_110")
    couplers = {kv: bay_eur(cfg, kv) for kv in busbars}
    # The 220 kV busbar is there for the RES lines alone; the 110 and 400 kV
    # ones are the grid's where the plant has a grid connection.
    res_eur = (res_line_eur + transformers["220_110"] * transformer_eur(cfg, "220_110")
               + couplers.pop("220", 0.0))
    grid_eur = grid_lines * grid_line_eur(cfg, grid_km)
    if has_grid:
        grid_eur += high_eur + sum(couplers.values())
    else:
        res_eur += high_eur + sum(couplers.values())
    return {
        "grid_peak_mw": grid_peak if has_grid else 0.0,
        "grid_lines": grid_lines,
        "transformers_400_110": transformers["400_110"],
        "transformers_220_110": transformers["220_110"],
        "busbars_kv": [int(kv) for kv in busbars],
        "couplers": len(busbars),
        "tso_bays": 2 * grid_lines,
        "plant_bays": {kv: count for kv, count in bays.items()},
        "lines": entries,
        "capex_eur": {"grid": grid_eur, "res": res_eur},
    }


def _annual(units: dict, plant: Plant, assumptions: dict) -> dict[str, float]:
    """What the units cost a year by side, the grid side less the share the tariff covers."""
    capex = units["capex_eur"]
    per_eur = per_eur_per_year(assumptions, plant.wacc)
    return {"grid": capex["grid"] * per_eur * (1.0 - plant.covered_share), "res": capex["res"] * per_eur}


def _round_plant(n: pypsa.Network, plant: Plant, assumptions: dict) -> dict:
    cfg = parts(assumptions)
    grid_flow = (_flow(n, plant.grid_line) if plant.grid_line in n.links.index
                 else np.zeros(len(n.snapshots)))
    grid_peak = float(grid_flow.max())
    has_grid = grid_peak > BUILT_GRID_MIN_MW
    grid_into_high = (grid_flow * float(n.links.at[plant.grid_line, "efficiency"]) if has_grid
                      else np.zeros(len(n.snapshots)))
    lines = {}
    for link in res_lines(n, plant):
        flow = _flow(n, link)
        if float(flow.max()) > BUILT_LINE_MIN_MW:
            lines[link] = {"flow": flow, "peak_mw": float(flow.max()), "km": float(n.links.at[link, "length"])}

    def total(choice: dict[str, str]) -> tuple[float, dict]:
        units = _plant_units(cfg, grid_line_km(assumptions), has_grid, grid_peak, grid_into_high, lines, choice)
        return sum(_annual(units, plant, assumptions).values()), units

    names = list(lines)
    if len(names) <= EXHAUSTIVE_MAX_LINES:
        best = min((total(dict(zip(names, kvs))) + (kvs,) for kvs in itertools.product(LINE_KV, repeat=len(names))),
                   key=lambda candidate: candidate[0])
        cost, units = best[0], best[1]
    else:
        # Each line on its own cheapest first, its transformer spread over its
        # peak, then each line's voltage changed while that saves.
        def alone(line: dict, kv: str) -> float:
            kind = TRANSFORMER_OF.get(kv)
            return (_units(line["peak_mw"], rating_mw(cfg, kv)) * (line_eur(cfg, kv, line["km"]) + 2 * bay_eur(cfg, kv))
                    + (transformer_eur(cfg, kind) / unit_mw(cfg, kind) * line["peak_mw"] if kind else 0.0))
        choice = {link: min(LINE_KV, key=lambda kv: alone(lines[link], kv)) for link in names}
        cost, units = total(choice)
        improved = True
        while improved:
            improved = False
            for link, kv in itertools.product(names, LINE_KV):
                if kv == choice[link]:
                    continue
                trial = {**choice, link: kv}
                trial_cost, trial_units = total(trial)
                if trial_cost < cost - 1e-6:
                    choice, cost, units, improved = trial, trial_cost, trial_units, True
    return {**units, "eur_per_year": _annual(units, plant, assumptions)}


def _linear_eur_per_year(n: pypsa.Network, plant: Plant) -> dict[str, float]:
    """What the solve paid for the plant's connection per MW, by side: the
    extendable grid line and transformers, and its RES lines."""
    def capital(links) -> float:
        links = [link for link in links if link in n.links.index and bool(n.links.at[link, "p_nom_extendable"])]
        return float((n.links.loc[links, "capital_cost"] * n.links.loc[links, "p_nom_opt"]).sum())
    return {"grid": capital([plant.grid_line, plant.transformer("400_110")]),
            "res": capital([*res_lines(n, plant), plant.transformer("220_110")])}


def round_connection(n: pypsa.Network, plants: list[Plant], assumptions: dict) -> dict[str, dict]:
    """Each European plant's whole units, by its side (origin, destination), from
    the solved network's hourly flows.

    Grid lines for the peak import, each good for one circuit's rating. Each
    built RES line at the voltage, and in the number, that makes the plant's
    connection cheapest a year, pooled transformers and couplers included: every
    combination where the plant has a few lines. The 400/110 kV transformers for
    the peak of the grid's and the 400 kV lines' power into the 400 kV busbar,
    the 220/110 kV ones for the 220 kV lines', each one more than the peak needs.
    With each the yearly cost by side (`eur_per_year`) and what the solve paid
    for the same per MW (`linear_eur_per_year`).
    """
    plans = {}
    for plant in plants:
        if not plant.european:
            continue
        plans[plant.side] = {**_round_plant(n, plant, assumptions),
                             "linear_eur_per_year": _linear_eur_per_year(n, plant),
                             "area": plant.area, "covered_share": plant.covered_share}
    return plans


def whole_units_adjustment(plants: list[Plant], assumptions: dict) -> Callable[[pypsa.Network], float] | None:
    """For solve_cheapest: what a solved network's whole units cost a year more than
    the LP's per-MW price of them. None where no plant is European."""
    if not any(plant.european for plant in plants):
        return None

    def adjustment(n: pypsa.Network) -> float:
        plans = round_connection(n, plants, assumptions)
        return sum(sum(plan["eur_per_year"].values()) - sum(plan["linear_eur_per_year"].values())
                   for plan in plans.values())
    return adjustment


# -- Pass 2: the whole units fixed ----------------------------------------------

def _fix(n: pypsa.Network, link: str, p_nom: float) -> None:
    """Fix a link at `p_nom`, its cost a constant of the solve and recorded elsewhere."""
    n.links.at[link, "p_nom_extendable"] = False
    n.links.at[link, "p_nom"] = float(p_nom)
    n.links.at[link, "p_nom_min"] = 0.0
    n.links.at[link, "capital_cost"] = 0.0


def fix_connection(n: pypsa.Network, plants: list[Plant], plans: dict[str, dict], assumptions: dict) -> None:
    """Fix each European plant's connection at its whole units (`round_connection`).

    The grid line at its lines' rating, each transformer link at its firm
    capacity, (n-1) units, added with its busbar where pass 1 had none. Each RES
    line at its count of its voltage's rating, with that line type's losses,
    landing on that voltage's busbar; an unbuilt one at zero.
    """
    cfg = parts(assumptions)
    for plant in plants:
        if not plant.european:
            continue
        plan = plans[plant.side]
        if plant.grid_line in n.links.index:
            _fix(n, plant.grid_line, plan["grid_lines"] * rating_mw(cfg, GRID_KV))
        for kind, (high, _) in TRANSFORMER_KV.items():
            name, count = plant.transformer(kind), plan[f"transformers_{kind}"]
            if count and name not in n.links.index:
                _ensure_bus(n, plant.busbar(high), plant.bus)
                _ensure_carrier(n, TRANSFORMER_CARRIER)
                n.add("Link", name, bus0=plant.busbar(high), bus1=plant.bus, carrier=TRANSFORMER_CARRIER,
                      efficiency=transformer_efficiency(cfg))
            if name in n.links.index:
                _fix(n, name, (count - 1) * unit_mw(cfg, kind) if count else 0.0)
        for link in res_lines(n, plant):
            entry = plan["lines"].get(link)
            if entry is None:
                _fix(n, link, 0.0)
                continue
            kv = str(entry["kv"])
            n.links.at[link, "bus1"] = plant.busbar(kv)
            n.links.at[link, "efficiency"] = line_efficiency(cfg, kv, entry["km"])
            _fix(n, link, entry["lines"] * rating_mw(cfg, kv))


def fix_and_resolve(n: pypsa.Network, run: str, assumptions: dict,
                    solve: Callable[[pypsa.Network, Callable], tuple[str, str]], extra: Callable) -> None:
    """Pass 2: round the cheapest regime's solution to whole units, fix them and solve it again.

    `extra` is the regime's extra_functionality (national_fees.regime_extra).
    Records the units, their yearly cost by side and both objectives in
    n.meta["connection"]. A run with nothing European to build is left as it is.
    """
    plants = plants_of(n)
    plans = round_connection(n, plants, assumptions)
    meta = n.meta.setdefault("connection", {})
    meta["plants_built"] = plans
    if not any(plan["grid_lines"] or plan["lines"] for plan in plans.values()):
        return
    pass1 = float(n.objective)
    fix_connection(n, plants, plans, assumptions)
    status, condition = solve(n, extra)
    if condition != "optimal":
        raise RuntimeError(f"{run}: the solve with the connection's whole units ended with status "
                           f"{status!r}, condition {condition!r}")
    whole = sum(sum(plan["eur_per_year"].values()) for plan in plans.values())
    linear = sum(sum(plan["linear_eur_per_year"].values()) for plan in plans.values())
    meta.update({"pass1_objective_eur_per_year": pass1, "pass2_objective_eur_per_year": float(n.objective),
                 "whole_units_eur_per_year": whole, "pass1_linear_eur_per_year": linear})
    for side, plan in plans.items():
        log.info(f"{run}: {side} connection in whole units: {plan['grid_lines']} grid lines, "
                 f"{plan['transformers_400_110']} x 400/110 kV and {plan['transformers_220_110']} x 220/110 kV "
                 f"transformers, busbars {plan['busbars_kv']} kV, RES lines "
                 + (", ".join(f"{link} {entry['lines']} x {entry['kv']} kV" for link, entry in plan["lines"].items())
                    or "none")
                 + f"; {plan['eur_per_year']['grid']:,.0f} EUR/yr grid side, "
                 f"{plan['eur_per_year']['res']:,.0f} EUR/yr RES side")
    log.info(f"{run}: pass 1 {pass1 - linear + whole:,.0f} EUR/yr with whole units in place of the per-MW "
             f"connection; pass 2 {float(n.objective) + whole:,.0f} EUR/yr")


def whole_units_eur_per_year(n: pypsa.Network, side: str) -> dict[str, float]:
    """What pass 2 fixed at a plant (`origin`, `destination`) costs a year, by
    grid and RES side; zeros where nothing was fixed. In no network cost."""
    plan = ((n.meta.get("connection") or {}).get("plants_built") or {}).get(side)
    fixed = plan is not None and "pass2_objective_eur_per_year" in (n.meta.get("connection") or {})
    return {key: float(plan["eur_per_year"][key]) if fixed else 0.0 for key in SIDES}
