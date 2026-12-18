"""The grid connection and the lines from the renewables, built from their parts
(scripts/solve/connection.py).

On synthetic networks whose hourly flows are set by hand, so the rounding is
checked against counts worked out here, and on small solves, so the two passes
and the report are checked to agree on what the run cost.
"""

import numpy as np
import pandas as pd
import pypsa
import pytest
import yaml

from conftest import REPO_ROOT
from scripts.solve import connection, national_fees
from scripts.solve._helpers_solve import LINE_CARRIER, annuity_factor
from scripts.solve.build_network import build_network
from scripts.solve.solve_network import _tie_battery_inverter
from scripts.viz.compile_report import extract_summary
from test_national_fees import _workbook_block

# As solve_network sets it: xarray, under PyPSA's optimise, cannot index pandas 3's Arrow strings.
pd.options.mode.string_storage = "python"
TEMPLATE = yaml.safe_load((REPO_ROOT / "config" / ".template.yaml").read_text())
CFG = connection.parts(TEMPLATE)
WACC = 0.075
INDEX = pd.date_range("2025-03-01", periods=4, freq="h")
SOLVER = {"output_flag": False}
BAY = lambda kv: 6050 * kv


def _assumptions(covered: float = 0.0, area: str = "DEU") -> dict:
    return {**TEMPLATE, "electricity_charges": {"areas": {area: {"connection": {"covered_share": covered}}}}}


def _plant(assumptions: dict, area: str = "DEU") -> connection.Plant:
    return connection.plant_at(assumptions, "origin", area, "electricity", "grid_import", WACC)


def _pass1(grid_mw: list[float] | None = None, lines: dict[str, tuple[list[float], float]] | None = None,
           covered: float = 0.0) -> tuple[pypsa.Network, connection.Plant, dict]:
    """A network as pass 1 leaves it: the plant's grid supply carrying `grid_mw` each
    hour, and a line per site carrying its flows over its km."""
    assumptions = _assumptions(covered)
    plant = _plant(assumptions)
    n = pypsa.Network()
    n.set_snapshots(INDEX)
    n.add("Bus", "electricity", carrier="AC")
    if grid_mw is not None:
        connection.add_grid_supply(n, plant, pd.Series(50.0, index=INDEX), assumptions)
        n.links_t.p0[plant.grid_line] = grid_mw
    for site, (flows, km) in (lines or {}).items():
        n.add("Bus", f"electricity_{site}", carrier="AC")
        n.add("Link", f"line_{site}", bus0=f"electricity_{site}", bus1="electricity", carrier=LINE_CARRIER,
              p_nom_extendable=True, length=km, capital_cost=1.0)
        n.links_t.p0[f"line_{site}"] = flows
    for link in n.links.index:
        n.links.at[link, "p_nom_opt"] = float(n.links_t.p0[link].max()) if link in n.links_t.p0 else 0.0
    return n, plant, assumptions


def test_the_lp_rates_are_the_parts_spread_over_one_unit_s_rating():
    """The grid line with its 4 bays over one circuit, the 400/110 kV transformer
    with its bays over one unit, and a RES line as a 220 kV double circuit: per km
    over its rating, its 2 bays over its rating plus a 220/110 kV transformer."""
    rates = connection.pass1_rates(CFG, TEMPLATE["grid"]["line_length_km"])
    assert rates["grid_line_eur_per_mw"] == pytest.approx((10 * 1_460_000 + 4 * BAY(400)) / 1698.1026, rel=1e-6)
    assert rates["transformer_400_110_eur_per_mw"] == pytest.approx(
        (300 * 20_800 + BAY(400) + BAY(110)) / 300, rel=1e-9)
    assert rates["res_line_eur_per_mw_per_km"] == pytest.approx(580_000 / 491.556, rel=1e-6)
    assert rates["res_line_eur_per_mw"] == pytest.approx(
        2 * BAY(220) / 491.556 + (200 * 20_900 + BAY(220) + BAY(110)) / 200, rel=1e-6)
    assert [round(rates[key], -2) for key in ("grid_line_eur_per_mw", "transformer_400_110_eur_per_mw",
                                              "res_line_eur_per_mw")] == [14_300, 31_100, 36_300]
    assert round(rates["res_line_eur_per_mw_per_km"]) == 1_180


def test_a_european_plant_draws_through_its_grid_line_and_transformers_priced_per_mw_less_the_covered_share():
    """FRA's tariff covers 30 % of the grid side; the generator pays the fees alone."""
    n, plant, assumptions = _pass1(grid_mw=[100.0] * 4, covered=0.3)
    per_eur = (annuity_factor(WACC, 40) + 0.015) * 0.7
    rates = connection.pass1_rates(CFG, TEMPLATE["grid"]["line_length_km"])
    assert n.generators.at["grid_import", "bus"] == "electricity_tso"
    assert n.generators.at["grid_import", "capital_cost"] == TEMPLATE["grid"]["fee_eur_per_mw_per_year"]
    assert (n.links.at["grid_line", "bus0"], n.links.at["grid_line", "bus1"]) == ("electricity_tso", "electricity_400kV")
    assert n.links.at["grid_line", "capital_cost"] == pytest.approx(per_eur * rates["grid_line_eur_per_mw"])
    assert n.links.at["grid_line", "efficiency"] == pytest.approx(1 - 0.0131271 * 10 / 100)
    assert n.links.at["transformer_400_110", "bus1"] == "electricity"
    assert n.links.at["transformer_400_110", "capital_cost"] == pytest.approx(
        per_eur * rates["transformer_400_110_eur_per_mw"])
    assert n.links.at["transformer_400_110", "efficiency"] == pytest.approx(0.99)


def test_a_proxy_area_keeps_the_proxy_rates():
    """AUS has no charges workbook: the grid's €/MW on the plant's busbar, and a line
    at the transmission block's €/MW/km with a 220 kV line's losses."""
    cf = pd.DataFrame({("solar-c01", "solar"): 0.5, ("plant", "wind-onshore"): 0.4}, index=INDEX)
    cf.columns = pd.MultiIndex.from_tuples(cf.columns)
    sites = pd.DataFrame({"x": [150.0, 150.5], "y": [-33.0, -33.0]}, index=["plant", "solar-c01"])
    n = build_network("h2-dri-eaf", TEMPLATE, cf, price_series=pd.Series(50.0, index=INDEX), sites=sites,
                      demand_site="plant", origin_area="AUS")
    km = float(n.links.at["line_solar-c01", "length"])
    assert n.generators.at["grid_import", "bus"] == "electricity_plant"
    assert n.generators.at["grid_import", "capital_cost"] == pytest.approx(
        annuity_factor(TEMPLATE["finance"]["origin_wacc"], 40) * 150_000 + TEMPLATE["grid"]["fee_eur_per_mw_per_year"])
    assert n.links.at["line_solar-c01", "capital_cost"] == pytest.approx(
        annuity_factor(TEMPLATE["finance"]["origin_wacc"], 40) * 400 * km)
    assert n.links.at["line_solar-c01", "efficiency"] == pytest.approx(1 - 0.0226741 * km / 100)
    assert "grid_line" not in n.links.index
    assert connection.plants_of(n)[0].european is False


def test_each_line_takes_the_voltage_and_count_that_make_the_plant_cheapest():
    """A RES-only plant: 100 MW over 50 km on one 110 kV line; 600 MW over 80 km on
    two 220 kV ones, with 220/110 kV transformers for its peak and one spare; 1500 MW
    over 100 km on one 400 kV line, which brings the 400 kV busbar and its
    transformers. A coupler per busbar, and every bay counted where it stands."""
    n, plant, assumptions = _pass1(lines={"small": ([100.0, 50, 0, 0], 50.0),
                                          "medium": ([600.0, 300, 0, 0], 80.0),
                                          "big": ([1500.0, 0, 0, 0], 100.0)})
    plan = connection.round_connection(n, [plant], assumptions)["origin"]
    assert {link: (entry["kv"], entry["lines"]) for link, entry in plan["lines"].items()} == {
        "line_small": (110, 1), "line_medium": (220, 2), "line_big": (400, 1)}
    # 600 MW less the 220 kV line's losses over 80 km on 200 MW units: 3, and a spare.
    assert plan["transformers_220_110"] == 4
    # 1500 MW less a 400 kV line's losses over 100 km on 300 MW units: 5, and a spare.
    assert plan["transformers_400_110"] == 6
    assert (plan["busbars_kv"], plan["couplers"], plan["grid_lines"], plan["tso_bays"]) == ([110, 220, 400], 3, 0, 0)
    assert plan["plant_bays"] == {"110": 2 + 4 + 6 + 1, "220": 4 + 4 + 1, "400": 2 + 6 + 1}
    res_capex = (360_000 * 50 + 2 * BAY(110) + 2 * (580_000 * 80 + 2 * BAY(220)) + 1_460_000 * 100 + 2 * BAY(400)
                 + 4 * (200 * 20_900 + BAY(220) + BAY(110)) + 6 * (300 * 20_800 + BAY(400) + BAY(110))
                 + BAY(110) + BAY(220) + BAY(400))
    assert plan["capex_eur"] == {"grid": 0.0, "res": pytest.approx(res_capex)}
    assert plan["eur_per_year"]["res"] == pytest.approx(res_capex * (annuity_factor(WACC, 40) + 0.015))


def test_the_grid_takes_a_line_per_circuit_rating_of_its_peak_and_transformers_with_one_spare():
    n, plant, assumptions = _pass1(grid_mw=[2000.0, 1000.0, 0.0, 500.0])
    plan = connection.round_connection(n, [plant], assumptions)["origin"]
    # 2000 MW less the grid line's losses on 300 MW units: 7, and a spare.
    assert (plan["grid_lines"], plan["transformers_400_110"], plan["transformers_220_110"]) == (2, 8, 0)
    assert (plan["busbars_kv"], plan["couplers"], plan["tso_bays"]) == ([110, 400], 2, 4)
    assert plan["plant_bays"] == {"110": 8 + 1, "220": 0, "400": 4 + 8 + 1}
    grid_capex = (2 * (10 * 1_460_000 + 4 * BAY(400)) + 8 * (300 * 20_800 + BAY(400) + BAY(110))
                  + BAY(110) + BAY(400))
    assert plan["capex_eur"] == {"grid": pytest.approx(grid_capex), "res": 0.0}


def test_a_peak_at_a_whole_number_of_units_needs_no_more():
    n, plant, assumptions = _pass1(grid_mw=[1698.1026117405272 * (1 + 1e-9), 0.0, 0.0, 0.0])
    assert connection.round_connection(n, [plant], assumptions)["origin"]["grid_lines"] == 1


def test_the_tariff_covers_its_share_of_the_grid_side_alone():
    """A grid plant with a line from its renewables: FRA's tariff pays 30 % of the
    grid line, the 400/110 kV transformers and the couplers, and nothing of the line."""
    plans = {}
    for share in (0.0, 0.3):
        n, plant, assumptions = _pass1(grid_mw=[800.0, 0, 0, 0], lines={"a": ([100.0, 0, 0, 0], 30.0)},
                                       covered=share)
        plans[share] = connection.round_connection(n, [plant], assumptions)["origin"]
    full, covered = plans[0.0], plans[0.3]
    assert covered["capex_eur"] == full["capex_eur"]
    assert covered["eur_per_year"]["grid"] == pytest.approx(0.7 * full["eur_per_year"]["grid"])
    assert covered["eur_per_year"]["res"] == pytest.approx(full["eur_per_year"]["res"])


def test_an_unbuilt_line_is_left_out_and_fixed_at_zero():
    """An interior-point solve leaves crumbs on a line it did not build."""
    n, plant, assumptions = _pass1(grid_mw=[300.0, 0, 0, 0], lines={"crumb": ([0.4, 0, 0, 0], 20.0)})
    plans = connection.round_connection(n, [plant], assumptions)
    assert plans["origin"]["lines"] == {}
    connection.fix_connection(n, [plant], plans, assumptions)
    assert (n.links.at["line_crumb", "p_nom"], bool(n.links.at["line_crumb", "p_nom_extendable"])) == (0.0, False)


def test_pass_two_fixes_each_part_at_its_units_on_its_busbar():
    """Each line at its count of its voltage's rating, with that type's losses, on
    that voltage's busbar; each transformer at its firm capacity, (n-1) units; all
    at no capital cost, which n.meta carries instead."""
    n, plant, assumptions = _pass1(grid_mw=[500.0, 0, 0, 0],
                                   lines={"medium": ([600.0, 0, 0, 0], 80.0), "big": ([1500.0, 0, 0, 0], 100.0),
                                          "small": ([100.0, 0, 0, 0], 50.0)})
    plans = connection.round_connection(n, [plant], assumptions)
    connection.fix_connection(n, [plant], plans, assumptions)
    links = n.links
    assert not links.p_nom_extendable.any() and (links.capital_cost == 0).all()
    assert links.at["grid_line", "p_nom"] == pytest.approx(1698.1026117405272)
    assert (links.at["line_medium", "bus1"], links.at["line_medium", "p_nom"]) == ("electricity_220kV",
                                                                                  pytest.approx(2 * 491.556, rel=1e-5))
    assert links.at["line_medium", "efficiency"] == pytest.approx(1 - 0.0226741 * 80 / 100, rel=1e-6)
    assert (links.at["line_big", "bus1"], links.at["line_small", "bus1"]) == ("electricity_400kV", "electricity")
    assert links.at["line_small", "efficiency"] == pytest.approx(1 - 0.0454559 * 50 / 100, rel=1e-6)
    plan = plans["origin"]
    assert (links.at["transformer_220_110", "bus0"], links.at["transformer_220_110", "p_nom"]) == (
        "electricity_220kV", (plan["transformers_220_110"] - 1) * 200)
    assert links.at["transformer_400_110", "p_nom"] == (plan["transformers_400_110"] - 1) * 300
    # The 400/110 kV transformers carry the grid's power and the 400 kV line's.
    assert plan["transformers_400_110"] == 1 + int(np.ceil((500 * (1 - 0.0131271 / 10)
                                                            + 1500 * (1 - 0.0131271)) / 300))


def _solve_european(route: str = "h2-dri-eaf", tmp_path=None) -> tuple[pypsa.Network, dict, float]:
    """A DEU grid run whose renewables stand 30 and 40 km off, solved as solve_network
    solves it: every regime with its whole units compared, the cheapest solved again
    with them."""
    index = pd.date_range("2025-03-01", periods=48, freq="h")
    price = pd.Series(np.where(index.hour < 12, 30.0, 120.0), index=index)
    assumptions = {**TEMPLATE, "electricity_charges": {"areas": {"DEU": _workbook_block(tmp_path)}}}
    solar = np.clip(np.sin((index.hour - 6) / 12 * np.pi), 0, None)
    wind = 0.45 + 0.3 * np.sin(index.hour / 7)
    cf = pd.DataFrame({("solar-c01", "solar"): solar, ("wind-onshore-c02", "wind-onshore"): wind}, index=index)
    cf.columns = pd.MultiIndex.from_tuples(cf.columns)
    sites = pd.DataFrame({"x": [10.0, 10.45, 10.0], "y": [51.0, 51.0, 51.22]},
                         index=["plant", "solar-c01", "wind-onshore-c02"])
    n = build_network(route, assumptions, cf, price_series=price, sites=sites, demand_site="plant",
                      origin_area="DEU", destination_area="DEU")
    areas = national_fees.areas_from_assumptions(assumptions, ["DEU"], n.snapshots)
    meters = [national_fees.Meter("grid_import", areas["DEU"], price, assumptions["finance"]["origin_wacc"])]
    rates = national_fees.consumption_rates(n, areas, "DEU", "DEU")

    def extra(n, snapshots):
        _tie_battery_inverter(n, snapshots)
        national_fees.add_consumption_charges(n, rates)

    def solve(n, extra_functionality):
        return n.optimize(solver_name="highs", solver_options=SOLVER, extra_functionality=extra_functionality)

    plants = connection.plants_of(n)
    n, combo, tried = national_fees.solve_cheapest(
        n, "test", meters, assumptions["network"], solve, extra,
        whole_units=connection.whole_units_adjustment(plants, assumptions))
    connection.fix_and_resolve(n, "test", assumptions, solve, national_fees.regime_extra(combo, meters, extra))
    n.meta["national_charges"] = national_fees.record(n, meters, combo, tried, assumptions["network"], areas,
                                                      "DEU", "DEU", rates)
    constants = national_fees._constant_eur_per_year(combo, meters, assumptions["network"])
    return n, assumptions, constants


def test_the_cheapest_regime_is_solved_again_with_whole_units_and_the_report_totals_it(tmp_path):
    n, assumptions, constants = _solve_european(tmp_path=tmp_path)
    meta = n.meta["connection"]
    plan = meta["plants_built"]["origin"]
    line = "line_wind-onshore-c02"
    assert plan["grid_lines"] >= 1 and plan["transformers_400_110"] >= 2 and line in plan["lines"]
    assert not n.links.loc[["grid_line", "transformer_400_110", line], "p_nom_extendable"].any()
    run = {"run": "DEU", "origin": "DEU", "destination": "DEU", "route": "h2-dri-eaf",
           "start_date": "20250301", "end_date": "20250302"}
    summary = extract_summary(n, "national", run, assumptions)
    # What pass 2 minimised, its constants, and the whole units it fixed.
    assert summary["total_annual_cost_meur"] * 1e6 == pytest.approx(
        meta["pass2_objective_eur_per_year"] + constants + meta["whole_units_eur_per_year"], rel=1e-9)
    assert summary["cost_transmission_meur"] * 1e6 == pytest.approx(plan["eur_per_year"]["res"])
    steel_t = summary["steel_produced_mt"] * 1e6
    assert summary["cost_grid_connection_capex_eur_per_t_steel"] * steel_t >= plan["eur_per_year"]["grid"]
    assert (summary["grid_lines"], summary["line_wind_onshore_c02_lines"]) == (plan["grid_lines"],
                                                                              plan["lines"][line]["lines"])
    assert summary["connection_pass2_objective_meur"] * 1e6 == pytest.approx(meta["pass2_objective_eur_per_year"])


def test_an_export_builds_its_furnace_s_connection_at_the_destination(tmp_path):
    """From AUS, a proxy, to DEU: the origin's line at the proxy rate, the
    furnace's connection from its parts, its losses abroad and its draw charged there."""
    index = pd.date_range("2025-03-01", periods=48, freq="h")
    price = pd.Series(np.where(index.hour < 12, 30.0, 120.0), index=index)
    assumptions = {**TEMPLATE, "electricity_charges": {"areas": {"DEU": _workbook_block(tmp_path)}}}
    n = build_network("moe-eaf-export", assumptions, pd.DataFrame(index=index), price_series=price,
                      transport_legs={"sea": 17_965}, destination_price=price * 1.1,
                      origin_area="AUS", destination_area="DEU")
    plants = {plant.side: plant for plant in connection.plants_of(n)}
    assert (plants["origin"].european, plants["destination"].european) == (False, True)
    assert n.generators.at["destination_supply", "bus"] == "electricity_destination_tso"
    assert {"grid_line_destination", "transformer_400_110_destination"} <= set(n.links.index)
    areas = national_fees.areas_from_assumptions(assumptions, ["AUS", "DEU"], n.snapshots)
    assert national_fees.consumption_rates(n, areas, "AUS", "DEU") == {
        "electricity": 0.0, "electricity_destination": areas["DEU"].consumption_eur_per_mwh}
