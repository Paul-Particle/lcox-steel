"""A run's electricity charges in the optimisation (scripts/solve/national_fees.py).

On small synthetic networks with the synthetic German tariff of
test_electricity_charges, so no workbook and no download is needed. What
matters: the regime kept is the cheapest solve, and bills what the tariff says
for the plant it built; the solved network's costs plus what the meta records
come to that cost, and so to the report's total; the charge on consumption
reaches RES-only runs and counts the MWh the report's electricity rows count.
"""

import hashlib

import numpy as np
import pandas as pd
import pytest
import yaml

from conftest import REPO_ROOT
from common import _tariff
from scripts.solve import national_fees
from scripts.solve.build_network import build_network
from scripts.solve.solve_network import _tie_battery_inverter
from scripts.viz.compile_report import extract_summary
from test_electricity_charges import GERMAN, _german_bill, _row, _sheet

# As solve_network sets it: xarray, under PyPSA's optimise, cannot index pandas 3's Arrow strings.
pd.options.mode.string_storage = "python"
TEMPLATE = yaml.safe_load((REPO_ROOT / "config" / ".template.yaml").read_text())
INDEX = pd.date_range("2025-03-01", periods=48, freq="h")
PRICE = pd.Series(np.where(INDEX.hour < 12, 30.0, 120.0), index=INDEX)
SOLVER = {"output_flag": False}


def _area(name="DEU", consumer="iron_steel") -> national_fees.Area:
    """The synthetic German tariff on the test's hours, as areas_from_assumptions builds it."""
    charges = {"area": name, "source": "test", "consumer": consumer, "national_terms": {},
               **_tariff._consumer_charges(GERMAN, consumer, "test")}
    table, metadata = _tariff.charges_frame(charges, INDEX)
    return national_fees.Area(name, metadata, table[_tariff.FEE_COLUMN])


def _solve(route="h2-dri-eaf", cf=None, price=PRICE, destination_price=None, area=None):
    """Build a run, charge it as national in DEU at both ends, and solve it as solve_network does."""
    legs = {"sea": 17_965} if route.endswith("-export") else None
    n = build_network(route, TEMPLATE, cf if cf is not None else pd.DataFrame(index=INDEX),
                      price_series=price, transport_legs=legs, destination_price=destination_price)
    grid_cfg = TEMPLATE["grid"]
    areas = {"DEU": area or _area()}
    wacc = TEMPLATE["finance"]["origin_wacc"]
    meters = [national_fees.Meter(name, areas["DEU"], series, wacc)
              for name, series in (("grid_import", price), ("destination_supply", destination_price))
              if name in n.generators.index]
    rates = national_fees.consumption_rates(n, areas, "DEU", "DEU")

    def extra(n, snapshots):
        _tie_battery_inverter(n, snapshots)
        national_fees.add_consumption_charges(n, rates)

    def solve(n, extra_functionality):
        return n.optimize(solver_name="highs", solver_options=SOLVER, extra_functionality=extra_functionality)

    n, combo, tried = national_fees.solve_cheapest(n, "test", meters, grid_cfg, solve, extra)
    outcome = national_fees.record(n, meters, combo, tried, grid_cfg, areas, "DEU", "DEU", rates)
    n.meta["national_charges"] = outcome
    return n, outcome


def _network_costs(n) -> float:
    """What the solved network's own costs come to a year: capital on what was
    built, marginal on what ran, weighted as the objective is."""
    weights = n.snapshot_weightings["objective"]
    total = 0.0
    for component, size, flow in (("generators", "p_nom", "p"), ("links", "p_nom", "p0"),
                                  ("stores", "e_nom", "p")):
        static, dynamic = getattr(n, component), getattr(n, f"{component}_t")
        built = static[f"{size}_extendable"]
        total += float((static.capital_cost * static[f"{size}_opt"])[built].sum())
        for name in static.index:
            rate = (dynamic.marginal_cost[name] if name in dynamic.marginal_cost
                    else static.at[name, "marginal_cost"])
            total += float((dynamic[flow][name] * rate * weights).sum())
    return total


def test_the_hourly_charges_move_only_what_every_regime_charges_alike():
    """The surcharges above the first GWh are the same in every regime, so they
    are the hourly fee; the Arbeitspreis differs and stays in the regimes. A
    regime's rate on top of the fee is what it charged before the split."""
    charges = {"area": "DEU", "source": "test", **_tariff._consumer_charges(GERMAN, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, INDEX)
    assert np.allclose(table[_tariff.FEE_COLUMN], 0.669 + 0.25)
    assert metadata["hourly_fee"]["components"] == {"kwkg_surcharge": 0.669, "s19_surcharge": 0.25}
    for before, after in zip(charges["grid"]["regimes"], metadata["grid"]["regimes"]):
        assert after["energy_eur_per_mwh"] + 0.669 + 0.25 == pytest.approx(before["energy_eur_per_mwh"])
        assert after["fixed_eur_per_year"] == before["fixed_eur_per_year"]
        assert "energy_eur_per_mwh" not in after["components"].get("kwkg_surcharge", {})


def _kept_total(outcome) -> float:
    return min(entry["total_eur_per_year"] for entry in outcome["candidates"]
               if entry["total_eur_per_year"] is not None)


def test_every_regime_is_solved_and_the_cheapest_kept():
    n, outcome = _solve()
    assert len(outcome["candidates"]) == len(_area().regimes) == 5
    kept = min(outcome["candidates"], key=lambda entry: entry["total_eur_per_year"])
    assert kept["regimes"] == f"grid_import={outcome['meters']['grid_import']['regime']}"


def test_the_kept_regime_bills_what_the_tariff_says_for_the_plant_it_built():
    """A cheaper regime that also fit the plant would have been the cheaper
    solve, so the kept one bills the tariff's own amount for its MW and MWh."""
    _, outcome = _solve()
    bill = outcome["meters"]["grid_import"]
    assert bill["bill_eur_per_year"] == pytest.approx(_german_bill(bill["p_nom_mw"], bill["energy_mwh_per_year"]))
    assert bill["bill_eur_per_year"] == pytest.approx(sum(line["eur_per_year"] for line in bill["charges"]))


def test_the_network_costs_and_what_the_meta_records_come_to_the_kept_cost():
    """The kept network is priced at its regime's rates, so its own costs are
    what its LP minimised; the fixed €/yr, the lump sum and the charge on
    consumption are in the meta."""
    n, outcome = _solve()
    outside = national_fees.outside_network_costs_eur_per_year(outcome)
    assert _network_costs(n) + outside == pytest.approx(_kept_total(outcome), rel=1e-9)
    assert outcome["meters"]["grid_import"]["connection"]["lump_sum_eur_per_year"] > 0


def test_the_report_totals_what_the_solve_minimised():
    n, _ = _solve()
    run = {"run": "DEU", "origin": "DEU", "destination": "DEU", "route": "h2-dri-eaf",
           "start_date": "20250301", "end_date": "20250302"}
    summary = extract_summary(n, "national", run, TEMPLATE)
    assert summary["total_annual_cost_meur"] * 1e6 == pytest.approx(_kept_total(n.meta["national_charges"]), rel=1e-9)
    assert summary["origin_electricity_charges"] == summary["destination_electricity_charges"] == "national"
    assert summary["grid_tariff_regime"] == n.meta["national_charges"]["meters"]["grid_import"]["regime"]
    consumption = n.meta["national_charges"]["consumption"]["origin"]
    assert summary["cost_consumption_charges_meur"] * 1e6 == pytest.approx(consumption["eur_per_year"])
    assert consumption["eur_per_year"] < 0


def test_a_res_only_run_is_charged_on_what_its_processes_draw():
    """No connection, but the subsidy on consumption all the same, on the MWh the
    report counts as drawn."""
    cf = pd.DataFrame({"solar": np.clip(np.sin((INDEX.hour - 6) / 12 * np.pi), 0, None),
                       "wind-onshore": 0.4 + 0.2 * np.cos(INDEX.hour / 24 * 2 * np.pi)}, index=INDEX)
    n, outcome = _solve(cf=cf, price=None)
    assert "grid_import" not in n.generators.index and not outcome["meters"]
    consumption = outcome["consumption"]["origin"]
    assert consumption["eur_per_mwh"] == pytest.approx(-30.79)
    run = {"run": "DEU", "origin": "DEU", "destination": "DEU", "route": "h2-dri-eaf",
           "start_date": "20250301", "end_date": "20250302"}
    summary = extract_summary(n, "res-only", run, TEMPLATE)
    assert consumption["consumption_mwh_per_year"] == pytest.approx(summary["el_users_gwh"] * 1e3, rel=1e-6)
    assert _network_costs(n) + consumption["eur_per_year"] == pytest.approx(n.objective, rel=1e-9)


def test_an_export_bills_each_end_on_its_own_connection():
    """Every pair of the two ends' regimes is solved: 5 × 5."""
    n, outcome = _solve(route="moe-eaf-export", destination_price=PRICE * 1.1)
    assert set(outcome["meters"]) == {"grid_import", "destination_supply"}
    assert len(outcome["candidates"]) == 25
    assert outcome["consumption"]["destination"]["consumption_mwh_per_year"] > 0
    outside = national_fees.outside_network_costs_eur_per_year(outcome)
    assert _network_costs(n) + outside == pytest.approx(_kept_total(outcome), rel=1e-9)



# Off-peak are the afternoons and evenings, which PRICE makes the dear half of
# the day: a plant left to itself imports in the cheap mornings.
AFTERNOONS = {
    "timezone": "UTC", "holidays": ["2025-01-01"],
    "periods": [
        {"period": "day", "months": list(range(1, 13)), "daytypes": ["weekday", "weekend", "holiday"],
         "hour_from": 0, "hour_to": 12, "offpeak_weight": 0.0},
        {"period": "offpeak", "months": list(range(1, 13)), "daytypes": ["weekday", "weekend", "holiday"],
         "hour_from": 12, "hour_to": 24, "offpeak_weight": 1.0},
    ],
}


def _offpeak_area(keep: str) -> national_fees.Area:
    """The German tariff with a discount from 60 % off-peak, and only the regimes whose name starts with `keep`."""
    sheet = pd.concat([GERMAN, _sheet(_row("anticyclical", "multiplier", 0.5, offpeak=(0.6, float("nan")),
                                           applies_to="leistungspreis, arbeitspreis"))], ignore_index=True)
    charges = {"area": "DEU", "source": "test", "consumer": "iron_steel", "national_terms": {},
               "offpeak_calendar": AFTERNOONS, **_tariff._consumer_charges(sheet, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, INDEX)
    regimes = [regime for regime in metadata["grid"]["regimes"] if regime["name"].startswith(keep)]
    metadata = {**metadata, "grid": {"regimes": regimes}}
    return national_fees.Area("DEU", metadata, table[_tariff.FEE_COLUMN], table[_tariff.OFFPEAK_COLUMN])


def test_a_regime_for_an_off_peak_share_makes_the_plant_reach_it():
    """Unbound, the plant draws in the cheap mornings, far below 60 % off-peak;
    in the anti-cyclical regime it shifts its import until it is at 60 %."""
    _, free = _solve(area=_offpeak_area("h2500-"))
    _, bound = _solve(area=_offpeak_area("anticyclical"))
    assert free["meters"]["grid_import"]["offpeak_share"] < 0.6
    bill = bound["meters"]["grid_import"]
    assert bill["regime"].endswith("_op0.6-")
    assert bill["offpeak_share"] >= 0.6 - 1e-6
    assert bill["offpeak_min"] == 0.6


# A capacity tax on the import in the peak hours of the dearest weekend day of
# March: the test's two days are a weekend.
WEEKEND_PEAK = {
    "timezone": "UTC", "holidays": ["2025-01-01"],
    "seasons": [{"months": [3], "peak_days": 1, "hours": [
        {"daytypes": ["weekend"], "hour_from": 7, "hour_to": 10},
        {"daytypes": ["weekend"], "hour_from": 17, "hour_to": 20}]}],
}
TAX = 18646.63


def _taxed_area() -> national_fees.Area:
    sheet = pd.concat([GERMAN, _sheet(_row("capacity_tax", "peak_import_eur_per_mw_per_year", TAX))],
                      ignore_index=True)
    charges = {"area": "DEU", "source": "test", "consumer": "iron_steel", "national_terms": {},
               "peak_calendar": WEEKEND_PEAK, **_tariff._consumer_charges(sheet, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, INDEX)
    return national_fees.Area("DEU", metadata, table[_tariff.FEE_COLUMN])


def test_the_capacity_tax_bills_its_rate_on_the_average_import_in_the_peak_hours():
    n, outcome = _solve(area=_taxed_area())
    bill = outcome["meters"]["grid_import"]
    tax = bill["capacity_tax"]
    assert tax["peak_hours"] == 6 and tax["peak_days"] == ["2025-03-01"]
    peak = national_fees.Meter("grid_import", _taxed_area(), PRICE, 0.0).capacity_peak_hours(n.snapshots)
    reference = float(n.generators_t.p["grid_import"][peak].mean())
    assert tax["reference_mw"] == pytest.approx(reference)
    line = next(line for line in bill["charges"] if line["component"] == "capacity_tax")
    assert line["eur_per_year"] == pytest.approx(TAX * reference)
    # The tax is a network cost (a €/MWh in the peak hours), so the kept cost
    # still adds up, and the report's leaves to its total.
    outside = national_fees.outside_network_costs_eur_per_year(outcome)
    assert _network_costs(n) + outside == pytest.approx(_kept_total(outcome), rel=1e-9)
    assert bill["bill_eur_per_year"] == pytest.approx(sum(line["eur_per_year"] for line in bill["charges"]))
    run = {"run": "DEU", "origin": "DEU", "destination": "DEU", "route": "h2-dri-eaf",
           "start_date": "20250301", "end_date": "20250302"}
    summary = extract_summary(n, "national", run, TEMPLATE)
    assert summary["total_annual_cost_meur"] * 1e6 == pytest.approx(_kept_total(outcome), rel=1e-9)


def test_the_capacity_tax_moves_the_import_out_of_the_peak_hours():
    untaxed, _ = _solve()
    taxed, outcome = _solve(area=_taxed_area())
    peak = national_fees.Meter("grid_import", _taxed_area(), PRICE, 0.0).capacity_peak_hours(taxed.snapshots)
    assert (taxed.generators_t.p["grid_import"][peak].sum()
            < untaxed.generators_t.p["grid_import"][peak].sum())


# France measures utilisation hours against the highest 24-hour rolling
# average of the import, not the connection's size.
def _windowed_area(window, keep="s19_discount_h8000-") -> national_fees.Area:
    """The German tariff measuring h over `window` hours, with only the regimes whose name starts with `keep`."""
    charges = {"area": "DEU", "source": "test", "consumer": "iron_steel", "national_terms": {},
               _tariff.UTILISATION_WINDOW: window, **_tariff._consumer_charges(GERMAN, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, INDEX)
    regimes = [regime for regime in metadata["grid"]["regimes"] if regime["name"].startswith(keep)]
    metadata = {**metadata, "grid": {"regimes": regimes}}
    return national_fees.Area("DEU", metadata, table[_tariff.FEE_COLUMN])


def test_a_rolling_window_bounds_h_by_the_highest_window_average_not_p_nom():
    """At 8000 h against p_nom the plant must import almost flat; against the
    highest 24-hour average it may still follow the cheap mornings within a day."""
    n, outcome = _solve(area=_windowed_area(24))
    bill = outcome["meters"]["grid_import"]
    flow = n.generators_t.p["grid_import"]
    reference = float(flow.rolling(24).mean().max())
    assert bill["utilisation_window_h"] == 24
    assert bill["reference_power_mw"] == pytest.approx(reference)
    assert bill["utilisation_hours"] == pytest.approx(bill["energy_mwh_per_year"] / reference)
    assert bill["utilisation_hours"] >= 8000 * (1 - 1e-6)
    # Against p_nom the same plant would be far below the band.
    assert bill["energy_mwh_per_year"] / bill["p_nom_mw"] < 8000

    _, flat = _solve(area=_windowed_area(None))
    flat_bill = flat["meters"]["grid_import"]
    assert flat_bill["utilisation_hours"] == pytest.approx(flat_bill["energy_mwh_per_year"] / flat_bill["p_nom_mw"])
    assert flat_bill["utilisation_hours"] >= 8000 * (1 - 1e-6)
    # The looser bound can only make the kept solve cheaper.
    assert _kept_total(outcome) <= _kept_total(flat) * (1 + 1e-9)


def test_a_rolling_window_refuses_an_upper_h_bound():
    with pytest.raises(ValueError, match="rolling average"):
        _solve(area=_windowed_area(24, keep="h0-2500"))


# Tariff periods, as Spain's P1 to P6, on the test's own clock: mornings and
# afternoons. A peaje by period the same in every regime, which goes into the
# hourly fee, and a cargo by period that a discount from 10 GWh scales, which
# stays in the regimes and is priced hour by hour from the period column (from
# 1 GWh, the import every regime assumes, it would replace the base regime).
HALVES = {
    "timezone": "UTC", "holidays": ["2025-01-01"],
    "periods": [
        {"period": "morning", "months": list(range(1, 13)), "daytypes": ["weekday", "weekend", "holiday"],
         "hour_from": 0, "hour_to": 12},
        {"period": "afternoon", "months": list(range(1, 13)), "daytypes": ["weekday", "weekend", "holiday"],
         "hour_from": 12, "hour_to": 24},
    ],
}
PEAJE = {"morning": 4.0, "afternoon": 1.0}
CARGO = {"morning": 2.0, "afternoon": 0.5}
CARGO_FACTOR = 0.5


def _period_area(peaje=PEAJE) -> national_fees.Area:
    sheet = _sheet(
        *[_row("electricity_fee", "fee_eur_per_mwh", rate, period=period) for period, rate in peaje.items()],
        *[_row("system_charges_electricity_fee", "fee_eur_per_mwh", rate, period=period)
          for period, rate in CARGO.items()],
        _row("power_fee", "fee_eur_per_mw_per_year", 5000.0),
        _row("system_charges_discount", "multiplier", CARGO_FACTOR, e_min=10_000, consumer="iron_steel",
             applies_to="system_charges_electricity_fee"),
    )
    charges = {"area": "DEU", "source": "test", "consumer": "iron_steel", "national_terms": {},
               "period_calendar": HALVES, **_tariff._consumer_charges(sheet, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, INDEX)
    return national_fees.Area("DEU", metadata, table[_tariff.FEE_COLUMN], None, table[_tariff.PERIOD_COLUMN])


def test_rates_by_period_bill_the_import_in_each_periods_hours():
    n, outcome = _solve(area=_period_area())
    bill = outcome["meters"]["grid_import"]
    by_period = bill["energy_mwh_by_period"]
    flow = n.generators_t.p["grid_import"] * n.snapshot_weightings["objective"]
    assert by_period["morning"] == pytest.approx(float(flow[INDEX.hour < 12].sum()))
    assert sum(by_period.values()) == pytest.approx(bill["energy_mwh_per_year"])
    # The plant imports well over 10 GWh a year, so the discounted regime wins.
    assert bill["regime"].startswith("system_charges_discount")
    expected = (5000.0 * bill["p_nom_mw"]
                + sum((PEAJE[p] + CARGO_FACTOR * CARGO[p]) * mwh for p, mwh in by_period.items()))
    assert bill["bill_eur_per_year"] == pytest.approx(expected)
    assert bill["bill_eur_per_year"] == pytest.approx(sum(line["eur_per_year"] for line in bill["charges"]))
    # The averages the report adds up are the energy-weighted rates.
    energy_part = sum((PEAJE[p] + CARGO_FACTOR * CARGO[p]) * mwh for p, mwh in by_period.items())
    assert (bill["hourly_fee_eur_per_mwh"] + bill["energy_eur_per_mwh"]) * bill["energy_mwh_per_year"] \
        == pytest.approx(energy_part)
    outside = national_fees.outside_network_costs_eur_per_year(outcome)
    assert _network_costs(n) + outside == pytest.approx(_kept_total(outcome), rel=1e-9)
    run = {"run": "DEU", "origin": "DEU", "destination": "DEU", "route": "h2-dri-eaf",
           "start_date": "20250301", "end_date": "20250302"}
    summary = extract_summary(n, "national", run, TEMPLATE)
    assert summary["total_annual_cost_meur"] * 1e6 == pytest.approx(_kept_total(outcome), rel=1e-9)


def test_a_dear_period_moves_the_import_out_of_its_hours():
    """The mornings are the cheap half of PRICE; a peaje that makes them dear
    pushes the import into the afternoons."""
    cheap, _ = _solve(area=_period_area({"morning": 0.0, "afternoon": 0.0}))
    dear, _ = _solve(area=_period_area({"morning": 200.0, "afternoon": 0.0}))
    mornings = INDEX.hour < 12
    assert dear.generators_t.p["grid_import"][mornings].sum() < cheap.generators_t.p["grid_import"][mornings].sum()


# Power rates by period, as Spain's peajes and cargos power rates: a power
# contracted for each period, mornings ≤ afternoons, the afternoons' the
# connection's size. PRICE makes the mornings cheap, so a plant left alone
# imports most in them; a dear morning power rate makes it contract less there.
AFTERNOON_POWER = 5_000.0


def _contracted_area(morning_power: float) -> national_fees.Area:
    sheet = _sheet(
        _row("power_fee", "fee_eur_per_mw_per_year", morning_power, period="morning"),
        _row("power_fee", "fee_eur_per_mw_per_year", AFTERNOON_POWER, period="afternoon"),
        _row("electricity_fee", "fee_eur_per_mwh", 1.0),
    )
    charges = {"area": "DEU", "source": "test", "consumer": "iron_steel", "national_terms": {},
               "period_calendar": HALVES, _tariff.CONTRACTED_POWER_ORDER: ["morning", "afternoon"],
               **_tariff._consumer_charges(sheet, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, INDEX)
    return national_fees.Area("DEU", metadata, table[_tariff.FEE_COLUMN], None, table[_tariff.PERIOD_COLUMN])


def test_power_rates_by_period_bill_the_power_contracted_for_each_period():
    morning_power = 200_000.0
    n, outcome = _solve(area=_contracted_area(morning_power))
    bill = outcome["meters"]["grid_import"]
    flow = n.generators_t.p["grid_import"]
    contracted = bill["contracted_power"]["mw"]
    # The mornings' contracted power is their highest import; the afternoons'
    # is the connection's size, which carries their rate as a capital cost.
    assert contracted["morning"] == pytest.approx(float(flow[INDEX.hour < 12].max()))
    assert contracted["afternoon"] == pytest.approx(bill["p_nom_mw"])
    assert contracted["morning"] <= contracted["afternoon"] * (1 + 1e-9)
    assert bill["capacity_eur_per_mw_per_year"] == AFTERNOON_POWER
    assert bill["contracted_power"]["eur_per_year_outside_network"] == pytest.approx(
        morning_power * contracted["morning"])
    line = next(line for line in bill["charges"] if line["component"] == "power_fee")
    assert line["eur_per_year"] == pytest.approx(morning_power * contracted["morning"]
                                                 + AFTERNOON_POWER * contracted["afternoon"])
    assert bill["bill_eur_per_year"] == pytest.approx(sum(line["eur_per_year"] for line in bill["charges"]))
    # The mornings' power is in the objective, not in a network cost: the meta
    # carries it, and the kept cost and the report's total still add up.
    outside = national_fees.outside_network_costs_eur_per_year(outcome)
    assert _network_costs(n) + outside == pytest.approx(_kept_total(outcome), rel=1e-9)
    run = {"run": "DEU", "origin": "DEU", "destination": "DEU", "route": "h2-dri-eaf",
           "start_date": "20250301", "end_date": "20250302"}
    summary = extract_summary(n, "national", run, TEMPLATE)
    assert summary["total_annual_cost_meur"] * 1e6 == pytest.approx(_kept_total(outcome), rel=1e-9)


def test_a_dear_periods_power_rate_lowers_the_power_contracted_for_it():
    cheap, cheap_outcome = _solve(area=_contracted_area(0.0))
    # Dear enough to outweigh what moving the import out of the cheap mornings
    # costs: 90 €/MWh more for each MWh moved, in each of the 12 hours a day.
    dear, dear_outcome = _solve(area=_contracted_area(2_000_000.0))
    mornings = INDEX.hour < 12
    assert (dear.generators_t.p["grid_import"][mornings].max()
            < cheap.generators_t.p["grid_import"][mornings].max())
    dear_power = dear_outcome["meters"]["grid_import"]["contracted_power"]["mw"]
    assert dear_power["morning"] < dear_power["afternoon"]


# Shares of the market price, as Spain's network losses (a percentage by
# period) and the excise on the price, the losses and a tariff rate.
LOSS = {"morning": 1.6, "afternoon": 1.7}
EXCISE_SHARE = 0.766904448


def _price_share_area() -> national_fees.Area:
    sheet = _sheet(
        *[_row("network_losses", "percent_of", loss, period=period, applies_to="wholesale")
          for period, loss in LOSS.items()],
        _row("electricity_fee", "fee_eur_per_mwh", 2.0),
        _row("excise", "percent_of", EXCISE_SHARE, applies_to="wholesale, network_losses, electricity_fee"),
    )
    charges = {"area": "DEU", "source": "test", "consumer": "iron_steel", "national_terms": {},
               "period_calendar": HALVES, **_tariff._consumer_charges(sheet, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, INDEX)
    return national_fees.Area("DEU", metadata, table[_tariff.FEE_COLUMN], None, table[_tariff.PERIOD_COLUMN])


def test_shares_of_the_price_bill_each_hours_price_on_its_import():
    n, outcome = _solve(area=_price_share_area())
    bill = outcome["meters"]["grid_import"]
    weighted = n.generators_t.p["grid_import"] * n.snapshot_weightings["objective"]
    loss = pd.Series(np.where(INDEX.hour < 12, LOSS["morning"], LOSS["afternoon"]) / 100, index=INDEX)
    share = EXCISE_SHARE / 100
    # A component can have two lines: the excise on the flat rate is charged
    # alike in every regime and is in the hourly fee, its share of the price in the regime.
    lines = {}
    for line in bill["charges"]:
        lines[line["component"]] = lines.get(line["component"], 0.0) + line["eur_per_year"]
    assert lines["network_losses"] == pytest.approx(float((weighted * PRICE * loss).sum()))
    assert lines["excise"] == pytest.approx(float((weighted * share * (PRICE * (1 + loss) + 2.0)).sum()))
    assert bill["bill_eur_per_year"] == pytest.approx(sum(lines.values()))
    # The shares are in the import's hourly cost, so the kept cost and the
    # report's total add up, and the report's €/MWh on top of the price holds them.
    outside = national_fees.outside_network_costs_eur_per_year(outcome)
    assert _network_costs(n) + outside == pytest.approx(_kept_total(outcome), rel=1e-9)
    on_top = (bill["hourly_fee_eur_per_mwh"] + bill["energy_eur_per_mwh"]) * bill["energy_mwh_per_year"]
    assert on_top == pytest.approx(bill["bill_eur_per_year"])
    run = {"run": "DEU", "origin": "DEU", "destination": "DEU", "route": "h2-dri-eaf",
           "start_date": "20250301", "end_date": "20250302"}
    summary = extract_summary(n, "national", run, TEMPLATE)
    assert summary["total_annual_cost_meur"] * 1e6 == pytest.approx(_kept_total(outcome), rel=1e-9)


# Floors: what a charge comes to a year is at least so much per MWh imported.
FEE = 10.0


def _floored_area(rebate_floor=None, tax_floor=None, rebate=0.1, tax=1.0) -> national_fees.Area:
    """A €/MWh fee, a discount to 10 % of it with a floor, and a 1 % tax on the
    fee with a floor of its own; no conditions, so both regimes always fit."""
    def params(floor):
        return float("nan") if floor is None else f"min_eur_per_mwh={floor}"
    sheet = _sheet(
        _row("fee", "fee_eur_per_mwh", FEE),
        _row("rebate", "multiplier", rebate, applies_to="fee", params=params(rebate_floor)),
        _row("tax", "percent_of", tax, applies_to="fee", params=params(tax_floor)),
    )
    sheet["params"] = sheet["params"].astype(object)
    charges = {"area": "DEU", "source": "test", "consumer": "iron_steel", "national_terms": {},
               **_tariff._consumer_charges(sheet, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, INDEX)
    return national_fees.Area("DEU", metadata, table[_tariff.FEE_COLUMN])


def _lines(bill) -> dict:
    lines = {}
    for line in bill["charges"]:
        lines[line["component"]] = lines.get(line["component"], 0.0) + line["eur_per_year"]
    return lines


def _closes(n, outcome):
    outside = national_fees.outside_network_costs_eur_per_year(outcome)
    assert _network_costs(n) + outside == pytest.approx(_kept_total(outcome), rel=1e-9)
    run = {"run": "DEU", "origin": "DEU", "destination": "DEU", "route": "h2-dri-eaf",
           "start_date": "20250301", "end_date": "20250302"}
    summary = extract_summary(n, "national", run, TEMPLATE)
    assert summary["total_annual_cost_meur"] * 1e6 == pytest.approx(_kept_total(outcome), rel=1e-9)


def test_a_floor_tops_a_share_up_to_its_minimum_per_mwh():
    """1 % of the discounted fee is 0.01 €/MWh; the tax's floor makes it 0.5."""
    n, outcome = _solve(area=_floored_area(tax_floor=0.5))
    bill = outcome["meters"]["grid_import"]
    energy = bill["energy_mwh_per_year"]
    assert bill["regime"] == "rebate_h0-_e1000-"
    assert _lines(bill)["tax"] == pytest.approx(0.5 * energy)
    (floor,) = bill["floors"]
    assert floor["top_up_eur_per_year"] == pytest.approx((0.5 - 0.01 * FEE * 0.1) * energy)
    assert bill["bill_eur_per_year"] == pytest.approx((FEE * 0.1 + 0.5) * energy)
    _closes(n, outcome)


def test_a_floor_below_the_charge_tops_nothing_up():
    n, outcome = _solve(area=_floored_area(tax_floor=0.001))
    bill = outcome["meters"]["grid_import"]
    assert bill["floor_top_up_eur_per_year"] == 0
    assert _lines(bill)["tax"] == pytest.approx(0.01 * FEE * 0.1 * bill["energy_mwh_per_year"])
    _closes(n, outcome)


def test_a_discounts_floor_is_topped_up_and_the_share_on_it_charged_on_the_top_up():
    """The discount leaves 1 €/MWh of the fee, its floor makes it 3; the 1 % tax
    is charged on the 3. Still cheaper than the 10 €/MWh without the discount."""
    n, outcome = _solve(area=_floored_area(rebate_floor=3.0))
    bill = outcome["meters"]["grid_import"]
    energy = bill["energy_mwh_per_year"]
    assert bill["regime"] == "rebate_h0-_e1000-"
    lines = _lines(bill)
    assert lines["fee"] == pytest.approx(FEE * 0.1 * energy)
    assert lines["rebate"] == pytest.approx((3.0 - FEE * 0.1) * energy)
    assert lines["tax"] == pytest.approx(0.01 * 3.0 * energy)
    assert bill["bill_eur_per_year"] == pytest.approx(3.0 * 1.01 * energy)
    _closes(n, outcome)


def test_a_discount_whose_floor_outweighs_it_loses_to_the_base_regime():
    """A floor of 20 €/MWh on a 10 €/MWh fee: the discount is dearer and the base regime is kept."""
    _, outcome = _solve(area=_floored_area(rebate_floor=20.0))
    assert outcome["meters"]["grid_import"]["regime"] == "h0-"



def _grant_area(floor: float) -> national_fees.Area:
    """A 10 €/MWh fee of which 60 % is eligible for a grant of 85 %, paid after
    the bill and leaving at least `floor` €/MWh of the eligible part, and a 1 %
    tax on the bill."""
    sheet = _sheet(
        _row("fee", "fee_eur_per_mwh", FEE),
        _row("rebate", "multiplier", 1 - 0.6 * 0.85, applies_to="fee",
             params=f"min_eur_per_mwh={floor}; eligible_share=0.6; grant=true"),
        _row("tax", "percent_of", 1.0, applies_to="fee"),
    )
    sheet["params"] = sheet["params"].astype(object)
    charges = {"area": "DEU", "source": "test", "consumer": "iron_steel", "national_terms": {},
               **_tariff._consumer_charges(sheet, "iron_steel", "test")}
    table, metadata = _tariff.charges_frame(charges, INDEX)
    return national_fees.Area("DEU", metadata, table[_tariff.FEE_COLUMN])


def test_a_grants_floor_leaves_the_eligible_part_at_its_minimum_and_the_rest_in_full():
    """Of the 10 €/MWh, 4 are not eligible and paid in full; the grant would
    leave 0.9 of the eligible 6, its floor makes it 2: 6 €/MWh in all, as the
    law's 0.4 × fee + floor. The tax is on the full fee, not on the top-up."""
    n, outcome = _solve(area=_grant_area(2.0))
    bill = outcome["meters"]["grid_import"]
    energy = bill["energy_mwh_per_year"]
    assert bill["regime"] == "rebate_h0-_e1000-"
    lines = _lines(bill)
    assert lines["fee"] + lines["rebate"] == pytest.approx((0.4 * FEE + 2.0) * energy)
    assert lines["tax"] == pytest.approx(0.01 * FEE * energy)
    assert bill["bill_eur_per_year"] == pytest.approx((0.4 * FEE + 2.0 + 0.01 * FEE) * energy)
    _closes(n, outcome)


def test_a_grant_whose_eligible_part_stays_above_its_floor_is_taken_in_full():
    n, outcome = _solve(area=_grant_area(0.5))
    bill = outcome["meters"]["grid_import"]
    assert bill["floor_top_up_eur_per_year"] == 0
    assert _lines(bill)["fee"] == pytest.approx((1 - 0.6 * 0.85) * FEE * bill["energy_mwh_per_year"])
    _closes(n, outcome)


def _workbook_block(tmp_path, connection: dict | None = None) -> dict:
    """The synthetic German tariff as a scenario's overlay holds it, written from a
    stand-in workbook file whose hash the solve checks."""
    workbook = tmp_path / "DEU.xlsx"
    workbook.write_bytes(b"stand-in for the DEU charges workbook")
    consumer = _tariff._consumer_charges(GERMAN, "iron_steel", "test")
    if connection is not None:
        consumer["connection"] = connection
    return {"area": "DEU", "source": str(workbook),
            "workbook_sha256": hashlib.sha256(workbook.read_bytes()).hexdigest(),
            "national_terms": {}, "offpeak_calendar": None, "peak_calendar": None, "period_calendar": None,
            _tariff.CONTRACTED_POWER_ORDER: None, _tariff.UTILISATION_WINDOW: None,
            "consumers": {"iron_steel": consumer}}


def _assumptions(areas: dict) -> dict:
    return {**TEMPLATE, "electricity_charges": {"consumer": "iron_steel", "areas": areas}}


def test_an_area_in_the_overlay_is_charged_on_its_tariff_and_any_other_at_the_proxy_fees(tmp_path):
    areas = national_fees.areas_from_assumptions(_assumptions({"DEU": _workbook_block(tmp_path)}),
                                                 ["AUS", "DEU", "DEU"], INDEX)
    assert list(areas) == ["AUS", "DEU"]
    assert areas["DEU"].charged_as == "national"
    assert len(areas["DEU"].regimes) == len(_area().regimes)
    assert np.allclose(areas["DEU"].fee, _area().fee)
    assert areas["AUS"].charged_as == "proxy"
    assert areas["AUS"].regimes is None
    assert areas["AUS"].consumption_eur_per_mwh == 0.0


def test_a_workbook_without_connection_costs_is_charged_the_grid_block_s_per_mw(tmp_path):
    no_connection = {"capex_eur_per_mw": 0, "capex_eur": 0, "components": {}}
    block = _workbook_block(tmp_path, connection=no_connection)
    area = national_fees.areas_from_assumptions(_assumptions({"DEU": block}), ["DEU"], INDEX)["DEU"]
    assert area.charges["connection"]["capex_eur_per_mw"] == TEMPLATE["grid"]["connection_capex_eur_per_mw"]
    assert area.charges["connection"]["capex_eur"] == 0


def test_a_workbook_changed_since_its_charges_were_written_stops_the_run(tmp_path):
    block = _workbook_block(tmp_path)
    (tmp_path / "DEU.xlsx").write_bytes(b"the workbook, saved again with another rate")
    with pytest.raises(RuntimeError, match=r"has changed since .* rerun `python -m common.generate_inputs`"):
        national_fees.areas_from_assumptions(_assumptions({"DEU": block}), ["DEU"], INDEX)


def test_the_report_says_how_each_side_was_charged(tmp_path):
    """An export from AUS, which has no workbook, to DEU: the origin at the proxy
    fees, the destination on DEU's tariff, as solve_network charges it."""
    assumptions = _assumptions({"DEU": _workbook_block(tmp_path)})
    destination_price = PRICE * 1.1
    n = build_network("moe-eaf-export", assumptions, pd.DataFrame(index=INDEX), price_series=PRICE,
                      transport_legs={"sea": 17_965}, destination_price=destination_price)
    areas = national_fees.areas_from_assumptions(assumptions, ["AUS", "DEU"], n.snapshots)
    wacc = TEMPLATE["finance"]["origin_wacc"]
    meters = [national_fees.Meter("grid_import", areas["AUS"], PRICE, wacc),
              national_fees.Meter("destination_supply", areas["DEU"], destination_price, wacc)]
    rates = national_fees.consumption_rates(n, areas, "AUS", "DEU")

    def solve(n, extra_functionality):
        return n.optimize(solver_name="highs", solver_options=SOLVER, extra_functionality=extra_functionality)

    n, combo, tried = national_fees.solve_cheapest(n, "test", meters, assumptions["grid"], solve,
                                                   lambda n, snapshots: _tie_battery_inverter(n, snapshots))
    n.meta["national_charges"] = national_fees.record(n, meters, combo, tried, assumptions["grid"], areas,
                                                      "AUS", "DEU", rates)
    assert list(combo) == ["destination_supply"]
    run = {"run": "AUS-DEU", "origin": "AUS", "destination": "DEU", "route": "moe-eaf-export",
           "start_date": "20250301", "end_date": "20250302"}
    mix = pd.DataFrame({"price": PRICE, "gas": 100.0, "wind_onshore": 100.0}, index=INDEX)
    summary = extract_summary(n, "export", run, assumptions, {"sea": 17_965}, mix,
                              mix.assign(price=destination_price))
    assert summary["origin_electricity_charges"] == "proxy"
    assert summary["destination_electricity_charges"] == "national"
    assert "grid_tariff_regime" not in summary
    assert summary["destination_grid_tariff_regime"] == combo["destination_supply"]["name"]
